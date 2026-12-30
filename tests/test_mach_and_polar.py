import numpy as np
import pytest
from flaap.launcher.flutter_ext import _matched_mach
from flaap.geometry import Surface, build_mesh
from flaap.structures.flexible import Cantilever, polar_solution, angle_curve


def boundary(m,mode=1,kind="flutter"):
    return dict(mach=m,mode=mode,kind=kind,V_f=100*m+50*(.55**2-m**2),f_f=3+m)


def test_bracket_rebuilds_with_specified_sound():
    rows=[boundary(.3),boundary(.8)]
    q=_matched_mach(rows,0,0,sound=100,solve=boundary)
    assert q["mach"]==pytest.approx(.55)
    assert q["f_hz"]==pytest.approx(3.55)
    assert q["new_tables"]>1
    assert abs(q["speed_residual_m_s"])<1e-5
    assert _matched_mach(rows,0,0,sound=100)["mach"]!=pytest.approx(.55)


@pytest.mark.parametrize("row",[boundary(.8,2),boundary(.8,1,"divergence"),boundary(1.1)])
def test_mode_and_regime_changes_are_not_brackets(row):
    assert _matched_mach([boundary(.3),row],0,0,sound=100) is None


def test_missing_or_discontinuous_root():
    rows=[boundary(.3),boundary(.8)]
    for solve in (lambda m:None, lambda m:boundary(m,2),
                  lambda m:dict(boundary(m),V_f=100*m+(10 if m<.55 else -10))):
        assert _matched_mach(rows,0,0,sound=100,solve=solve) is None
    assert _matched_mach([dict(boundary(.6),V_f=60.)],0,0,sound=100)["mach"]==.6


def test_polar_linear_limit():
    m=build_mesh([Surface("s",(0,0,0),.25,(0,1,0),.25,2,5)],"symmetric")
    args=m,0.,4.,np.zeros(m.n),260.,20.,18.,10.,.35
    a=Cantilever(*args).solve()
    c=np.deg2rad(15)*2*np.pi
    p=Cantilever(*args,alpha_cl=[-15,-c,0,0,15,c]).solve()
    np.testing.assert_allclose(a["cp"],p["cp"],atol=1e-10)
    np.testing.assert_allclose(a["u"],p["u"],atol=1e-10)
    with pytest.raises(ValueError,match="either"):
        Cantilever(*args,polar=[-1,-1,0,0,1,1],alpha_cl=[-1,-1,0,0,1,1])


def test_polar_induced_coupling():
    aic=np.array([[-.25,-.03],[-.03,-.25]])
    flow=np.array([-.06,-.08])
    alpha_cl=angle_curve([-15,-1.,0,0,15,1.])
    cp,cl0,x,d=polar_solution(aic,flow,np.ones(2),np.arange(2),alpha_cl,2*np.pi)
    np.testing.assert_allclose(cp,x/15,atol=1e-10)
    np.testing.assert_allclose(aic@cp,flow-d,atol=1e-10)
    assert not np.allclose(cp,cl0)
    with pytest.raises(ValueError,match="outside"):
        polar_solution(aic,flow,np.ones(2),np.arange(2),angle_curve([-1,-.08,0,0,1,.08]),2*np.pi)
    with pytest.raises(ValueError,match="increasing"):
        angle_curve([-1,-.1,0,0,0,.1])


@pytest.mark.parametrize("kind", ["unstable-at-start", "weak-crossing", "none"])
def test_unresolved_or_weak_onsets_cannot_be_matched(kind):
    rows = [dict(boundary(m,kind=kind),V_f=55.) for m in (.3,.55,.8)]
    assert _matched_mach(rows,0,0,sound=100) is None
    assert _matched_mach([boundary(.3),rows[1],boundary(.8)],0,0,sound=100) is None


def test_refinement_requires_valid_endpoints_and_interior():
    rows = [boundary(.3),boundary(.8)]
    failed = dict(rows[0],newton=False)
    assert _matched_mach([failed,rows[1]],0,0,sound=100,solve=boundary) is None
    assert _matched_mach(rows,0,0,sound=100,solve=lambda m:dict(boundary(m),newton=False)) is None
    assert _matched_mach([dict(boundary(1.),V_f=100.)],0,0,sound=100) is None
