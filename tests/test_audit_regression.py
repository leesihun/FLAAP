"""Scientific regression probes independent of external downloads."""
import json
from pathlib import Path

import numpy as np
import pytest

from flaap.aero.gaf import GAFTable
from flaap.aero.gaf_io import load_gaf, save_gaf, table_meta
from flaap.launcher import run_config


def _table():
    tab = GAFTable(np.array([0.,.2]),np.ones((2,2,2),complex),np.ones((2,2),complex),
                   .7,.5,["bend","twist"])
    return tab,table_meta(tab)


@pytest.mark.parametrize("block",["Q.1","Qg.1"])
@pytest.mark.parametrize("fault",["missing","repeat","zero","fraction","large","infinite"])
def test_dense_file(tmp_path,block,fault):
    path = save_gaf(tmp_path/"a.txt",[_table()])
    assert load_gaf(path)[0][0].Q.shape==(2,2,2)
    lines=path.read_text().splitlines()
    i=lines.index(f'table "{block}"')+2
    if fault=="missing":
        del lines[i]
    elif fault=="repeat":
        lines[i]=lines[i+1]
    else:
        row=lines[i].split()
        row[-1 if fault=="infinite" else 0] = dict(zero="0",large="3",fraction="1.5",infinite="inf")[fault]
        lines[i]=" ".join(row)
    path.write_text("\n".join(lines))
    with pytest.raises(ValueError):
        load_gaf(path)


@pytest.mark.parametrize("bad",["missing","shape","nan","grid"])
def test_binary_file(tmp_path,bad):
    p = save_gaf(tmp_path/"a.npz",[_table()])
    assert load_gaf(p)[0][0].Qg.shape==(2,2)
    with np.load(p) as f:
        d=dict(f)
    if bad=="missing":
        del d["set1_Qg"]
    elif bad=="grid":
        d["set1_k"][1]=0
    elif bad=="shape":
        d["set1_Q"]=d["set1_Q"][:1]
    else:
        d["set1_Qg"][1,0]=np.nan
    np.savez(p,**d)
    with pytest.raises(ValueError):
        load_gaf(p)


def test_monitor_cut_and_motion(tmp_path):
    from flaap.io.nastran_fe import build_nastran_fe
    from flaap.io.nastran_monitors import read_monitor_cards
    from flaap.io.structural_recovery import recover
    p=tmp_path/"test.bdf"
    p.write_text("""SOL 103
CEND
SPC = 1
BEGIN BULK
GRID,1,,0.,0.,0.
GRID,2,,1.,0.,0.
MAT1,1,1000.,,.3,1.
PBAR,1,1,2.,1.,1.,1.
CBAR,11,1,1,2,0.,1.,0.
SPC1,1,123456,1
SET1,5,1
SET1,6,11
SET1,7,2
AECOMP,END,SET1,7
MONPNT3 CUT     Element forces
        123456  5       6       0       0.      0.      0.      SMAD
MONDSP1 TIP     Motion
        123     END     0       1.      0.      0.
ENDDATA
""")
    fe=build_nastran_fe(str(p))
    U=np.zeros((12,1))
    U[6]=.01
    data=recover(fe,read_monitor_cards(p),U)
    assert data["CUT.Fx_N"][0]==pytest.approx(20.)
    assert data["TIP.ux_m"][0]==pytest.approx(.01)
    r=tmp_path/"modal.txt"
    r.write_text("model modal\nmode analysis\nstructure nastran\nstructure_file test.bdf\nnmodes 2\nplots false\noutput_dir run\n")
    result=run_config(r,verbose=False)
    assert result["status"]=="ok",result.get("error")
    assert (tmp_path/"run"/"structural_modes.csv").exists()


def test_prismatic_eccentric_beam():
    from flaap.io.nastran_fe import bar_element
    prop=dict(A=2.,I1=.1,I2=.1,I12=0.,J=.2,nsm=0.,neutral=(.1,0.))
    K,M,_=bar_element(np.zeros(3),np.array([1.,0.,0.]),[0,1,0],1000.,400.,prop,2.)
    assert K[6,11]==pytest.approx(-200.)
    assert M[6,11]==pytest.approx(-.2)
    # Rigid rotation around global z costs zero strain energy.
    u=np.zeros(12)
    u[[5,7,11]]=1.
    assert np.max(np.abs(K@u))<1e-10
    assert np.linalg.eigvalsh(M).min()>-1.e-10


def test_elastica_small_deflection_and_arc_length():
    from flaap.geometry import Surface,build_mesh
    from flaap.structures.elastica import bending_step,equilibrate
    n=80
    ds=np.ones(n)/n
    yz=np.c_[np.linspace(0,1,n+1),np.zeros(n+1)]
    angle,m=bending_step(ds,yz,np.c_[0*ds,ds],1.)
    assert m[0]==pytest.approx(.5)
    assert (ds@((angle[:-1]+angle[1:])/2))==pytest.approx(.125,rel=.001)
    mesh=build_mesh([Surface("w",(0,0,0),.25,(0,1,0),.25,3,8)],"symmetric")
    a=equilibrate(mesh,.1,5.,np.zeros(mesh.n),360.,18.)
    assert .15<a["tip"]<.3
    assert np.linalg.norm(np.diff(a["yz"],axis=0),axis=1).sum()==pytest.approx(1.)
    with pytest.raises(RuntimeError):
        equilibrate(mesh,.1,5.,np.zeros(mesh.n),360.,18.,max_iter=1)


def test_critical_vectors(tmp_path):
    from flaap.load_cases import envelope,digest
    dirs=[]
    for i in (1,2):
        d=tmp_path/str(i)
        d.mkdir()
        dirs.append(d)
        (d/"config_resolved.txt").write_text("test")
        rec=dict(station="root",axes="xyz",symmetry="half",net=True,basis="increment",method="fsm",
                 component="Fz",extreme="max",t=i,value=i,Fz=i,Mx=-i)
        data=dict(schema=1,config_sha256=digest(d/"config_resolved.txt"),records=[rec],conditions={},
                  convergence={},status="ok")
        (d/"case_manifest.json").write_text(json.dumps(data))
    rows=envelope(dirs)
    assert len(rows)==1 and rows[0]["Mx"]==-2 and rows[0]["t"]==2
    (dirs[0]/"config_resolved.txt").write_text("changed")
    with pytest.raises(ValueError):
        envelope(dirs)


def test_one_exposed_face():
    from flaap.aero.supersonic import piston_theory_table
    from flaap.aero.gaf import AeroModes
    from flaap.geometry import Surface, build_mesh
    mesh=build_mesh([Surface("w",(0,0,0),.25,(0,1,0),.25,3,8)],"symmetric")
    h=np.ones((mesh.n,1))
    args=(mesh,AeroModes(h,h,h),2.,.5,[.1,.5])
    one=piston_theory_table(*args,sides=1)
    both=piston_theory_table(*args)
    for key in ("Q","Qg","cp","cpg"):
        np.testing.assert_allclose(2*getattr(one,key),getattr(both,key))
    with pytest.raises(ValueError):
        piston_theory_table(*args,order=3,sides=1)


def test_tsd_cache_conditions_and_native_fields(tmp_path):
    src=tmp_path/"tsd.txt"
    base="""model tsd
mode gaf
structure agard445
symmetry symmetric
experimental_frequencies true
nmodes 2
mach 0.8
tsd_nx 12
tsd_ny 8
tsd_nz 12
k_list 0.0001, 0.1, 0.3, 0.6
plots false
verbose false
tsd_panel_loads true
aero_cache cache
"""
    def solve(name, angle, thickness="naca65a004", extra=""):
        src.write_text(base+f"tsd_thickness {thickness}\n{angle}\n{extra}\noutput_dir {name}\n")
        r=run_config(src,verbose=False)
        assert r["status"]=="ok"
        with np.load(tmp_path/name/"tsd_unsteady.npz") as z:
            u=z["cp_upper"]
            assert np.isfinite(u).all() and np.isfinite(z["cp_lower"]).all()
        return r["summary"]["aero_cache"]["hit"],u
    assert not solve("flat","alpha 0")[0]
    hit,a=solve("lifting","alpha 1")
    assert not hit
    hit,b=solve("alias","tsd_alpha 1")
    assert hit
    np.testing.assert_array_equal(a,b)
    assert not solve("pml","tsd_alpha 1",extra="tsd_pml false")[0]
    assert not solve("thick","tsd_alpha 1","naca0012")[0]


def test_deck_bridge(tmp_path):
    from flaap.io.deck_bridge import inspect_deck,fragment
    p=tmp_path/"test.bdf"
    p.write_text("""CAERO7,11,MAIN,0,5,3
+,0.,0.,0.,100.
+,0.,500.,0.,80.
MKAEROZ,6,.8,0
+,.01,.1
FLUTTER,5,PKNL,1,2,3
FLFACT,1,1.,.9
FLFACT,2,.7,.8
FLFACT,3,100.,120.
""")
    r=inspect_deck(p,.001)
    assert fragment(r).endswith("0.08, 2, 4\n")
    assert r["grids"][0]["k_list"]==[.01,.1]
    assert r["flutter"][0]["density_ratio_mach_speed"][1]==(.9,.8,120.)
    p.write_text(p.read_text().replace("100.,120.","100."))
    with pytest.raises(ValueError):
        fragment(inspect_deck(p))
    p.write_text("CAERO5,10,11,0,8,,1,0\n+,0.,0.,0.,1.,0.,1.,0.,1.\n")
    r=inspect_deck(p)
    assert r["inventory"]["approximate"]["CAERO5"]==1
    assert fragment(r).endswith("1.0, 1, 8\n")
