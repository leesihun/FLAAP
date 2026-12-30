import numpy as np
import pytest

from flaap.geometry import Surface,build_mesh
from flaap.io.grid_forces import balance,resultant,write_csv
from flaap.io.nastran_fe import build_nastran_fe
from flaap.structures.flexible import Cantilever,section_ratio


def test_basic_balance_with_coordinate_and_link(tmp_path):
    p = tmp_path/"beam.bdf"
    p.write_text("""CORD2R,11,,0.,0.,0.,0.,0.,1.
+,0.,1.,0.
GRID,1,,0.,0.,0.,11
GRID,2,,1.,0.,0.,11
GRID,3,,1.,1.,0.
MAT1,10,1.E7,,.3,1.
PBAR,20,10,1.,.1,.1,.2
CBAR,5,20,1,2,0.,0.,1.
RBE2,6,2,123456,3
SPC1,42,123456,1
FORCE,1,3,0,5.,0.,0.,1.
""")
    fe = build_nastran_fe(str(p),spc=42,recover_all=True)
    f = fe.load_vector(1)
    u = fe.static(f)
    terms = write_csv(tmp_path/"grid.csv",fe,u,applied=f)
    np.testing.assert_allclose(resultant(fe,terms["spc"]).ravel(),[0,0,-5,-5,5,0],atol=1e-10)
    np.testing.assert_allclose(resultant(fe,terms["mpc"]),0.,atol=1e-10)
    np.testing.assert_allclose(terms["residual"],0.,atol=1e-10)
    assert np.max(abs(terms["mpc"]))>=5
    a = -3j*u
    z = 2j*f
    terms = balance(fe,1j*u,acceleration=a,damping=z)
    np.testing.assert_allclose(terms["inertia"].ravel(),-fe.M@a.ravel())
    np.testing.assert_allclose(terms["damping"].ravel(),-z.ravel())
    assert np.linalg.norm(terms["residual"])>0
    with pytest.raises(ValueError):
        resultant(fe,terms["mpc"],grids=[123])


def beam(alpha=4,q=250,n=4):
    mesh=build_mesh([Surface("wing",(0,0,0),.25,(0,1,0),.25,2,n)],"symmetric")
    return Cantilever(mesh,.1,alpha,np.zeros(mesh.n),q,25.,18.,12.,.35)


def test_inertia_and_torsion():
    model = beam()
    n=model.n
    u=np.linspace(0,.3,2*n)
    v=np.linspace(-.1,.4,2*n)
    M,h=model.inertia(u,v,.8,.01)
    assert np.linalg.eigvalsh(M).min()>0
    # Energy identity v.h = 1/2 v.Mdot.v.
    eps = 1.e-5
    M1=model.inertia(u+eps*v,v,.8,.01)[0]
    M2=model.inertia(u-eps*v,v,.8,.01)[0]
    assert v@h==pytest.approx(.25*v@(M1-M2)@v/eps,abs=1.e-11)
    f=np.zeros_like(u)
    f[-1]=.12
    np.testing.assert_allclose(np.linalg.solve(model.K,f)[n:],.01*np.arange(1,n+1)/n)
    a=model.solve()
    np.testing.assert_allclose(np.linalg.norm(np.diff(a["yz"],axis=0),axis=1),model.ds)
    assert a["u"][-1]>0 and a["residual"]<1.e-8
    # Virtual work of a centre load under variations in bending.
    direction=v[:n]
    centres=lambda x:.5*(x[1:]+x[:-1])
    dyz=centres(model.geometry(a["u"]+eps*v)[0]-model.geometry(a["u"]-eps*v)[0])/(2*eps)
    assert direction@a["work"][:n]==pytest.approx(np.sum(dyz*a["force"]))


def test_lag_limits_and_rest():
    model=beam(alpha=0,n=3)
    out=model.transient(.8,.006,4.,0.,.01,2)
    np.testing.assert_allclose(out[:,2:],0.,atol=1.e-12)
    np.testing.assert_allclose(section_ratio(np.array([-.5,0,.5]),[-1,-.8,0,0,1,.8]),[.8,1,.8])
    with pytest.raises(ValueError):
        section_ratio(np.array([1.2]),[-1,-.8,0,0,1,.8])
    with pytest.raises(ValueError):
        model.transient(.8,.006,4.,.1,.01,2)


def test_bridge_variable_spacing(tmp_path):
    from flaap.io.deck_bridge import inspect_deck,fragment,factor_range
    assert factor_range(["5","THRU","1","5","2"])[2]==pytest.approx(2)
    p=tmp_path/"a.bdf"
    p.write_text("""CAERO1,12,1,0,0,0,23,24
+,0.,0.,0.,1.,0.,2.,0.,1.
AEFACT,23,0.,.2,1.
AEFACT,24,0.,.6,.8,1.
FLFACT,32,1.,THRU,5.,5,4.
""")
    r=inspect_deck(p)
    assert r["factors"][32][2]==pytest.approx(4)
    assert "span_spacing1 wing12, 0.0, 0.2, 1.0" in fragment(r)
    assert "chord_spacing1 wing12, 0.0, 0.6, 0.8, 1.0" in fragment(r)
    p.write_text(p.read_text().replace(".2,1.", "1.1,1."))
    with pytest.raises(ValueError):
        fragment(inspect_deck(p))


def test_tsdl_edge_work_exact_for_linear_jump():
    from flaap.aero.tsd import TSDSolver
    m=Surface("w",(0,0,0),1.,(0,2,0),1.)
    s=TSDSolver(m,.6,None,nchord=8,nspan=4,nz=8,edge_quadrature=True)
    def synthetic(kbar,w):
        phi=np.zeros((*s.shape,w.shape[1]),complex)
        phi[s.iw0:s.iw1+1,:s.nspan,0,0]=s.wing_x.T
        return phi.reshape(-1,w.shape[1])
    s.solve_normalwash=synthetic
    s.phi_te=lambda kbar,p: np.ones((s.nspan,1))
    Q,_,_,R=s.generalized_forces(0.,.5,[lambda x,y:(x,np.ones_like(x))],resultants=True)
    # jump = 4, span 2, chord 1
    np.testing.assert_allclose(Q,4.)
    np.testing.assert_allclose(R[:2,0],[8.,4.])


def test_zaero_import_checks(tmp_path):
    from pathlib import Path
    from flaap.io.zaero_case import convert
    base=Path(__file__).resolve().parents[1]/"validation/research/run_2026-12-13/zaero_cr3472/crop/inputs"
    if not (base/"crop.f06").exists():
        pytest.skip("external ZAERO demo not installed")
    def run(anchor):
        return convert(base/"crop.inp",tmp_path,fixed_grid=anchor,sound_ft_s=1116.4,rho_slug_ft3=.002376)
    with pytest.raises(ValueError,match="anchor"):
        run(999999)
    d=run(20000)
    assert sum("blocked" in p for p in d["points"])==3
    assert len(list(tmp_path.glob("case_*.txt")))==4
    assert "body_n_circ 8" in (tmp_path/"case_70.txt").read_text()
    assert "body_sections1 circle" in (tmp_path/"case_70.txt").read_text()

def test_modal_launcher_grid_forces(tmp_path):
    from pathlib import Path
    from flaap.launcher import run_config
    import csv
    src=Path(__file__).resolve().parents[1]/"validation/research/coupling_recovery_2026-12-15/beam.txt"
    if not src.exists() or not (src.parent.parent/"run_2026-12-14/bench_d6/inputs/cofe_beam/modes.dat").exists():
        pytest.skip("CoFE dataset absent")
    result=run_config(src,output_dir=tmp_path,verbose=False)
    assert result["status"]=="ok"
    with (tmp_path/"grid_forces.csv").open() as f:
        rows=list(csv.DictReader(f))
    assert {int(r["sample"]) for r in rows if r["source"]=="spc"}==set(range(1,11))
    assert any(r["source"]=="inertia" and r["element"] for r in rows)
