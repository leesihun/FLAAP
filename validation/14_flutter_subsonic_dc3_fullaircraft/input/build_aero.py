import re,sys,pathlib
R=pathlib.Path(r"c:/Users/Lee/Desktop/Huni/FLAAP/validation/input_reselection_2026-12-11/sources/dc3_loadskernel/doc/tutorials/DC3_model")
comps=["vt","left-ht","right-ht","left-wing","right-wing"]
setid={"vt":332,"left-ht":333,"right-ht":334,"left-wing":540,"right-wing":640}
out=["$ DC-3 aero deck assembled from the public Loads Kernel files (CAERO1/AELIST/AESURF) + SET1/SPLINE1 of its sets_for_splines.bdf",
"AEROS   0       0       3.508   29.0    91.7    0","PAERO1  1001"]
sp=[]
spid=9000
for c in comps:
    for ext in("CAERO1","AELIST","AESURF"):
        t=(R/"aero"/c/f"{c}.{ext}").read_text().splitlines()
        out+= [l for l in t if not l.startswith("$")]
    t=(R/"aero"/c/f"{c}.CAERO1").read_text().splitlines()
    t=[l for l in t if not l.startswith("$")]
    for i,l in enumerate(t):
        if l.startswith("CAERO1"):
            eid=int(l[8:16]);nsp=int(l[32:40]);nch=int(l[40:48]);n=nsp*nch
            spid+=1
            sp.append(f"SPLINE1 {spid:<8d}{eid:<8d}{eid:<8d}{eid+n-1:<8d}{setid[c]:<8d}0.0")
sets=[l for l in (R/"fem"/"sets_for_splines.bdf").read_text().splitlines() if not l.startswith("$")]
out+=sets+sp
pathlib.Path("dc3_aero.bdf").write_text("\n".join(out)+"\n")
print("\n".join(sp))
