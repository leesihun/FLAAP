"""Inspect dynamic cards and export basic-frame, thin-surface geometry.

This is a fragment exporter, never a case-control interpreter. No structural or
flight unit conversion is implicit. Unsupported geometry blocks export.
"""
from __future__ import annotations

import argparse
from collections import Counter
import json
import math
from pathlib import Path

from .nastran import _f
from .nastran_fe import _deck_lines, _tokenize, classify_cards
from ..load_cases import digest


def factor_range(fields):
    """MSC FLFACT F1,THRU,FNF,NF[,FMID], rational spacing through the median."""
    if len(fields) not in (4,5) or fields[1].upper()!="THRU":
        raise ValueError("expected F1,THRU,FNF,NF[,FMID]")
    a,b,n = _f(fields[0]),_f(fields[2]),int(fields[3])
    mid = _f(fields[4]) if len(fields)>4 else .5*(a+b)
    if not (all(map(math.isfinite,(a,b,mid))) and 2<=n<=1000000 and min(a,b)<mid<max(a,b)):
        raise ValueError("invalid FLFACT count or midpoint")
    ratio = (mid-a)/(b-mid)
    return [a]+[a+(b-a)*ratio*i/(n-1-i+ratio*i) for i in range(1,n-1)]+[b]


def inspect_deck(path, length_scale=1.0):
    if not math.isfinite(length_scale) or length_scale<=0:
        raise ValueError("positive length scale required")
    missing=[]
    _, lines, _ = _deck_lines(str(path),missing)
    cards=_tokenize(lines)
    counts=Counter(c for c,d,h in cards)
    stats={k:{} for k in ("geometry","conditions","approximate","unused","error")}
    factors, flutter, grids, surfaces, properties = {}, [], [], [], {}
    errors=[f"missing INCLUDE {f}" for f in missing]
    ids=set()
    def number(x):
        n=_f(x)
        if not math.isfinite(n):
            raise ValueError("nonfinite field")
        return n
    tables = {}
    for c,d,_ in cards:
        if c=="AEFACT":
            try:
                index = int(d[0])
                if index in tables:
                    raise ValueError("duplicate table")
                tables[index] = [number(x) for x in d[1:] if x]
            except ValueError as exc:
                errors.append(f"AEFACT {d[0]}: {exc}")

    def divisions(key,count,zaero=False):
        a = tables.get(int(key),[])
        if (len(a)<2 or a[0]!=0 or a[-1] not in ((1,100) if zaero else (1,))
                or any(x>=y for x,y in zip(a,a[1:])) or (count and count!=len(a)-1)):
            raise ValueError(f"invalid/missing AEFACT {key} or inconsistent panel count")
        return [x/a[-1] for x in a]

    for c,d,_ in cards:
        kind="unused"
        try:
            if c in ("CAERO1","CAERO5","CAERO7"):
                sid=int(d[0])
                if sid<=0 or sid in ids:
                    raise ValueError("bad or repeated surface id")
                ids.add(sid)
                if int(d[2] or 0):
                    raise ValueError("transform CP or ACOORD into basic axes first")
                span=int(d[3] or 0)
                coord=d[8:16]
                props={}
                if c=="CAERO7":
                    coord=d[8:12]+d[16:20]
                    span-=1
                    chord=int(d[4] or 0)-1
                    if any(x not in ("","0","0.") for x in d[6:8]+d[13:16]+d[21:]):
                        raise ValueError("thickness or attachment")
                    for label,index,count in (("span",5,span),("chord",12,chord),("tip",20,chord)):
                        if int(d[index] or 0):
                            if count<1:
                                raise ValueError("CAERO7 requires explicit line counts")
                            props[label] = divisions(d[index],count,True)
                    if "tip" in props and "chord" not in props:
                        props["chord"] = [j/chord for j in range(chord+1)]
                elif c=="CAERO5":
                    chord=1
                    if any(int(x or 0) for x in (d[4],d[6])):
                        raise ValueError("span table or thickness integrals")
                    props=dict(pid=int(d[1]),nthry=int(d[5] or 0))
                else:
                    chord=int(d[4] or 0)
                    if int(d[5] or 0):
                        if span:
                            raise ValueError("both NSPAN and LSPAN")
                        props["span"]=divisions(d[5],0)
                        span=len(props["span"])-1
                    if int(d[6] or 0):
                        if chord:
                            raise ValueError("both NCHORD and LCHORD")
                        props["chord"]=divisions(d[6],0)
                        chord=len(props["chord"])-1
                xyz=[number(x)*length_scale for x in coord]
                if len(xyz)!=8 or min(chord,span)<1 or min(xyz[3],xyz[7])<=0 or xyz[1:3]==xyz[5:7]:
                    raise ValueError("invalid dimensions or missing continuation")
                kind="approximate" if c=="CAERO5" else "geometry"
                surfaces.append(dict(card=c,id=sid,coordinates=xyz,nchord=chord,nspan=span,**props))
            elif c.startswith("CAERO") or c in ("BODY7","PAFOIL7","SEGMESH"):
                raise ValueError("geometry outside export scope")
            elif c in ("AERO","AEROS","AEROZ") and int(d[0] or 0):
                raise ValueError("nonbasic aerodynamic coordinate system")
            elif c=="PAERO5":
                properties[int(d[0])]=d[1:]
                kind="approximate"
            elif c=="AEFACT":
                kind="conditions"
            elif c=="FLFACT":
                sid=int(d[0])
                if sid in factors:
                    raise ValueError("duplicate factor id")
                fields=[x for x in d[1:] if x]
                factors[sid]=(factor_range(fields) if any(x.upper()=="THRU" for x in fields)
                              else [number(x) for x in fields])
                if not factors[sid]:
                    raise ValueError("empty factor list")
                kind="conditions"
            elif c=="FLUTTER":
                flutter.append(dict(id=int(d[0]),method=d[1].upper(),density_id=int(d[2]),
                                    mach_id=int(d[3]),third_id=int(d[4])))
                kind="conditions"
            elif c in ("MKAERO1","MKAEROZ","MKAERO2"):
                if c=="MKAERO2":
                    entries=[number(x) for x in d if x]
                    if len(entries)%2:
                        raise ValueError("unpaired Mach and k")
                    grids.append(dict(card=c,pairs=list(zip(entries[::2],entries[1::2]))))
                else:
                    z=c=="MKAEROZ"
                    grids.append(dict(card=c,mach=[number(d[1])] if z else [number(x) for x in d[:8] if x],
                                      k_list=[number(x) for x in d[8:] if x],
                                      id=int(d[0]) if z else None,method=d[2] if z else None))
                kind="conditions"
        except (ValueError,IndexError) as exc:
            kind="error"
            errors.append(f"{c} {d[0]}: {exc}")
        stats[kind][c]=stats[kind].get(c,0)+1
    for f in flutter:
        try:
            den,m,third=[factors[f[key]] for key in ("density_id","mach_id","third_id")]
            if f["method"] in ("PKNL","PKNLS"):
                if len({len(den),len(m),len(third)})!=1:
                    raise ValueError("PKNL factors must have equal lengths")
                f["density_ratio_mach_speed"]=list(zip(den,m,third))
            elif f["method"] in ("K","KE","PK","PKS"):
                f.update(density_ratio=den,mach=m)
                f["k" if f["method"] in ("K","KE") else "speed"]=third
            else:
                raise ValueError("unknown method")
        except (KeyError,ValueError) as exc:
            errors.append(f"FLUTTER {f['id']}: check method or FLFACT {exc}")
    return dict(source=str(path),sha256=digest(path),length_scale=length_scale,errors=errors,
                inventory=stats,fe_classification=classify_cards(counts),surfaces=surfaces,
                grids=grids,flutter=flutter,factors=factors,paero5_raw=properties,
                scope="Geometry only. Review PAERO5, axes, sides, reference chord, units, k convention, splines and controls independently.")


def fragment(result):
    if result["errors"] or not result["surfaces"]:
        raise ValueError("no safe geometry export. See inspection errors and surface list")
    lines=["% "+result["scope"]]
    for i,s in enumerate(result["surfaces"],1):
        values=[*s["coordinates"],s["nchord"],s["nspan"]]
        lines.append(f"surface{i} wing{s['id']}, "+", ".join(map(str,values)))
        for label in ("span","chord"):
            if label in s:
                seq = s[label]+(["tip",*s["tip"]] if label=="chord" and "tip" in s else [])
                lines.append(f"{label}_spacing{i} wing{s['id']}, "+", ".join(map(str,seq)))
    return "\n".join(lines)+"\n"


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("deck",type=Path)
    ap.add_argument("--scale",type=float,default=1.)
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--surfaces",type=Path)
    a=ap.parse_args()
    paths=[p.resolve() for p in (a.deck,a.out,a.surfaces) if p is not None]
    if len(paths)!=len(set(paths)):
        ap.error("input and output paths must differ")
    result=inspect_deck(a.deck,a.scale)
    a.out.write_text(json.dumps(result,indent=2),encoding="utf8")
    if result["errors"]:
        ap.error(" | ".join(result["errors"]))
    if a.surfaces:
        a.surfaces.write_text(fragment(result),encoding="utf8")
