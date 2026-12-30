"""Integration checks for the load viewer and dynamic body pressure path."""
import csv
from io import StringIO
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.sparse import eye

from flaap import loads_net as net
from flaap.launcher import parse_text, resolve
from studio.load_view import Library


def test_body_deck_pressures_mask_and_transform():
    # One exposed and one buried box. The second body panel is fixed.
    bp=SimpleNamespace(n=2,area=np.array([2.,6.]),normal=np.array([[0.,0.,1.],[1.,0.,0.]]))
    wing=SimpleNamespace(n=2,area=np.array([2.,9.]))
    # First panel pressure acts at x=2 on a grid at the origin.
    transfer=np.zeros((6,6))
    transfer[:3,:3]=np.eye(3)
    transfer[4,2]=-2.
    G=np.zeros((6,2))
    G[2,:]=1.
    case=SimpleNamespace(mesh=wing,modal=SimpleNamespace(nodes=np.zeros((1,3))),extra={"zona6_model":SimpleNamespace(bodies=bp),
        "force_transfer":G,"body_force_transfer":(transfer,np.array([True,False]))})
    zb=dict(cp=np.ones((2,2,1))*3,cpg=np.ones((2,2))*4,interior=np.array([False,True]))
    tab=SimpleNamespace(cp=np.ones((2,2,1)),cpg=np.ones((2,2))*2,k=[0.,1.],zona6_bodies=zb)
    out=[]
    net.add_pressure_outputs(SimpleNamespace(add_aero_output=lambda *x:out.extend(x)),tab,case)
    lab,k,cp,cpg=out
    assert net._pressure_indices(case,list(reversed(lab)))==[3,2,1,0]
    assert not np.any(cp[:,1]) and not np.any(cpg[:,1])
    assert np.all(tab.cp[:,1]==1.) and np.all(tab.cpg[:,1]==2.)
    nm=net.NodalMass(np.zeros((1,3)),eye(6),eye(6),None,np.ones(6,bool),
                     np.ones((6,1)),np.array([4]),np.array([0]),"test",False)
    for row,expected in [(cp[0,:,0],[-4.,12.]),(cpg[0],[-4.,16.])]:
        total,aero,inertia=net._net_nodal(case,nm,row,np.array([1.]))
        np.testing.assert_allclose(aero,[[0,0,expected[0],0,expected[1],0]])
        np.testing.assert_allclose(total,aero+inertia)
    with pytest.raises(ValueError,match="body pressure"):
        net._net_nodal(case,nm,np.zeros(2),np.array([1.]))
    zb["cpg"]=None
    with pytest.raises(ValueError,match="gust pressures"):
        net.add_pressure_outputs(SimpleNamespace(),tab,case)


def test_maneuver_preflight_nodal_sets():
    from pathlib import Path
    text=(Path(__file__).resolve().parents[1]/"configs/maneuver/ex6/config_plate_aileron_net_loads.txt").read_text()
    pc=parse_text(text+"\ncritical_load_sets true\nloads_hull_sets true\nloads_all_sets true\n")
    values, rep=resolve(pc)
    assert not rep.has_errors() and values["loads_hull_sets"]
    _, rep=resolve(parse_text(text+"\nloads_hull_sets true\n"))
    assert rep.has_errors()


def test_studio_isolated_snapshot_and_paths(tmp_path):
    from test_load_database import _run
    lib=Library()
    root=_run(tmp_path/"run")
    (root/"results.txt").write_text("status ok")
    mf=root/"case_manifest.json"
    mf.write_bytes(mf.read_bytes()+b"\r\n")
    for names in [[],["../run"],["run","run"],[str(root)],["."],["missing"]]:
        with pytest.raises(ValueError):
            lib.query(tmp_path,dict(runs=names))
    r=lib.query(tmp_path,dict(runs=["run"]))
    assert r["samples"]==6 and len(r["groups"])==1
    assert len(r["groups"][0]["vertices"])==4
    snap=lib.lookup(r["token"])
    q=dict(series=1,sample=2)
    record=lib.query(tmp_path,dict(token=r["token"],action="sample",**q))
    assert record["t"]==2 and record["rows"][0]["Fz"]==2
    _,data=snap.download(dict(kind="sample",**q))
    assert next(csv.DictReader(StringIO(data.decode("utf-8-sig"))))["Mt"]=="0.8"
    assert snap.download(dict(kind="deck",**q))[1]==(root/"hull.inp").read_bytes()
    assert snap.download(dict(kind="archive"))[1].is_file()
    with pytest.raises(ValueError):
        snap.download(dict(kind="csv",x="..",y="Mb"))
    with pytest.raises(ValueError):
        snap.envelope(["Mb","Mb"])
    with pytest.raises(ValueError):
        snap.sample(1,19)
    with pytest.raises(ValueError):
        lib.lookup("wrong")
    mf.write_text("{}")
    assert not snap.current()


def test_full_history_combination(tmp_path):
    from test_load_database import _run
    from flaap.load_database import combinations
    db = tmp_path/"combo.sqlite"
    runs = [_run(tmp_path/"a"), _run(tmp_path/"b",90)]
    from flaap.load_database import build, hulls
    build(db,runs)
    f = next(hulls(db))["family"]
    terms = [("root", "Mb", 1.), ("root", "Mt", 1.), ("root", "Fz", 0.01)]
    maxima = combinations(db, f, terms)
    assert len(maxima) == 2
    assert all(m["sample"] == 2 and m["deck"] and m["value"] == pytest.approx(1.62) for m in maxima)
    # Component load Fz peaks at the last sample, which the Mb-Mt hull alone cannot select.
    assert combinations(db, f, [("root","Fz",1)])[0]["sample"] == 5
    assert combinations(db, f, terms, "min")[0]["sample"] == 0
    for bad in [[("root","Mb",float("nan"))],[("mid","Fz",1.)],[("root","Mb",0.)],
                [("root","Mb",1.),("root","Mb",-1.)],[("root","never",1.)]]:
        with pytest.raises(ValueError):
            combinations(db, f, bad)
