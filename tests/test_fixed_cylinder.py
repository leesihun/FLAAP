"""Physical and route checks for the stationary cylindrical wall."""
from pathlib import Path
import numpy as np
import pytest

from flaap.aero.fixed_cylinder import FixedCylinder,cylinder_parameters
from flaap.aero.supersonic_panel import panel_mesh,SupersonicPanel
from flaap.aero.gaf import rigid_aero_modes
from flaap.geometry import AeroMesh, Surface,build_mesh

ROW=[0.,0.,.3,1.,3,8]


def make(sym="symmetric",root=.3):
    wing=Surface("flat",(0.,root,0.),1.,(0.,root+1,0.),1.,3,3)
    w=panel_mesh(build_mesh([wing],sym),control="auto",mach=1.4)
    modes=rigid_aero_modes(w,.5)
    return FixedCylinder(w,modes,1.4,.5,ROW)


@pytest.mark.parametrize("sym,sgn",[("symmetric",1),("antisymmetric",-1)])
def test_joint_wall_matches_explicit_full_circumference(sym,sgn):
    s=make(sym)
    w,b=s.wing,s.body
    k=.27
    # Direct full-system solution with the mirror wing and explicit mirror wall.
    # Reflection swaps the local crossflow endpoints to preserve normal orientation.
    vertices=np.concatenate([w.corners,b.corners])
    mirror=vertices[:,[1,0,3,2]].copy()
    mirror[:,:,1]*=-1
    n=len(vertices)
    idx=np.arange(2*n)
    full=AeroMesh(np.concatenate([vertices,mirror]),idx,idx,idx,[],"none")
    pts=np.vstack([w.colloc,b.colloc])
    full.colloc=np.vstack([pts,pts*[1,-1,1]])
    D=SupersonicPanel(full,1.4).aic(k,.5)
    rhs=np.vstack([s.modes.hx_c+1j*(k/.5)*s.modes.h_c,np.zeros((b.n,2))])
    x=np.linalg.solve(D,np.vstack([rhs,sgn*rhs]))
    Q,cp,wall,check=s.solve(k)
    np.testing.assert_allclose(x[:n],np.vstack([cp,wall]),rtol=1e-9,atol=1e-9)
    np.testing.assert_allclose(Q,(w.area[:,None]*s.modes.h_f).T@x[:w.n],atol=1e-10)
    assert check["wall_residual"]<1.e-10
    assert np.max(abs(wall))>.01
    if sym=="symmetric":
        np.testing.assert_allclose(wall.reshape(4,3,2),-wall.reshape(4,3,2)[::-1],atol=1e-8)


def test_supersonic_domain_of_dependence():
    s=make(root=5.)
    D=s.matrix(.2)
    n=s.wing.n
    assert not np.any(D[:n,n:]) and not np.any(D[n:,:n])
    tab=s.table([0.,.2])
    assert tab.Qg is None and tab.cpg is None
    assert not np.any(s.jumps)
    np.testing.assert_allclose(tab.cp[1],np.linalg.solve(D[:n,:n],s.modes.hx_c+.4j*s.modes.h_c))
    assert np.max(abs(tab.Q[0].imag))<1.e-12


@pytest.mark.parametrize("row",[[0,0,.3,1,4,7],[0,0,.3,1,0,8],[0,0,np.nan,1,3,8],[0,0,.3,1,4.1,8]])
def test_bad_rows(row):
    with pytest.raises(ValueError):
        cylinder_parameters(row)


def test_wrong_geometry_and_cache_signature():
    from types import SimpleNamespace
    from flaap.launcher.aero_db import _section_hash
    with pytest.raises(ValueError,match="outside"):
        make(root=.2)
    with pytest.raises(ValueError,match="half"):
        make(sym="none")
    def signature(row):
        return _section_hash(SimpleNamespace(values=dict(aero_method="zona7",zona7_fixed_cylinder=row)))
    assert signature(ROW)!=signature([0,0,.3,1,6,8])


def test_cylinder_converter(tmp_path):
    from flaap.io.zaero_case import convert
    from flaap.launcher import parse_config,resolve
    root=Path(__file__).resolve().parents[1]
    deck=root/"validation/research/run_2026-12-13/zaero_cr3472/crop/inputs/crop.inp"
    if not deck.with_suffix(".f06").exists():
        pytest.skip("ZAERO data not installed")
    data=convert(deck,tmp_path,fixed_grid=20000,sound_ft_s=1116.4,rho_slug_ft3=.002376,
                 supersonic_cylinder=True)
    assert len(data["points"])==7 and not any("blocked" in p for p in data["points"])
    refined=tmp_path/"refined"
    convert(deck,refined,fixed_grid=20000,sound_ft_s=1116.4,rho_slug_ft3=.002376,
            supersonic_cylinder=True,subsonic_refinement=2)
    def body(p):
        vals,rep=resolve(parse_config(p/"case_95.txt"))
        assert not rep.has_errors()
        return np.array(vals["body_sections1"][1:],float).reshape(-1,2)
    np.testing.assert_allclose(body(refined)[::2],body(tmp_path))
    assert "body_n_circ 16" in (refined/"case_95.txt").read_text()
    assert "2.54, 5, 8" in (refined/"case_105.txt").read_text()
    cfg=tmp_path/"case_105.txt"
    vals,rep=resolve(parse_config(cfg))
    assert not rep.has_errors()
    from flaap.launcher.builder import build_case
    case=build_case(vals,tmp_path,log=lambda *_:None)
    assert len(case.mesh.spline_nodes[0])==16
    assert 20000 not in case.modal.node_ids[case.mesh.spline_nodes[0]]
    assert cylinder_parameters(vals["zona7_fixed_cylinder"])==pytest.approx([0,0,.762,2.54,5,8])
    cfg.write_text(cfg.read_text().replace("aero_method zona7","aero_method dlm"))
    assert resolve(parse_config(cfg))[1].has_errors()


@pytest.mark.parametrize("control", ["none", "hinge", "rigid"])
def test_explicit_zona7_mach_list_rebuilds_swept_wing(tmp_path,control):
    """Swept synthetic geometry exercises changing leading-edge regimes, unlike straight CROP."""
    from flaap.io.zaero_case import convert
    from flaap.launcher import parse_config, resolve
    from flaap.launcher.builder import build_case
    from flaap.launcher.aero_db import mach_case
    root=Path(__file__).resolve().parents[1]
    deck=root/"validation/research/run_2026-12-13/zaero_cr3472/crop/inputs/crop.inp"
    if not deck.with_suffix(".f06").exists():
        pytest.skip("ZAERO data not installed")
    convert(deck,tmp_path,fixed_grid=20000,sound_ft_s=1116.4,rho_slug_ft3=.002376,
            supersonic_cylinder=True)
    v,_=resolve(parse_config(tmp_path/"case_105.txt"))
    v["surface1"][5]=1.1
    v["zona7_fixed_cylinder"][3]=4.
    v["mach_list"]=[1.05,1.8]
    if control!="none":
        v["control1"]=["aileron", "wing_101", .8, .4, 1.]
    if control=="hinge":
        v.update(hinge_dof="aileron",hinge_frequency=6.,control_mass=3.7)
    def build(mach):
        return build_case(dict(v,mach=mach),tmp_path,with_controls=control=="rigid",log=lambda *_:None)
    case=build(1.05)
    direct=build(1.8)
    assert not np.allclose(case.mesh.panel_control,direct.mesh.panel_control)
    sweep=mach_case(None,case,1.8)
    assert sweep.modes.nm == (5 if control=="none" else 6)
    if control=="hinge":
        for a,b in zip(sweep.extra["hinge_MKC"],direct.extra["hinge_MKC"]):
            np.testing.assert_allclose(a,b)
    np.testing.assert_allclose(sweep.mesh.colloc,direct.mesh.colloc)
    np.testing.assert_allclose(sweep.modes.h_c,direct.modes.h_c)
    np.testing.assert_allclose(sweep.modes.hx_c,direct.modes.hx_c)
    np.testing.assert_allclose(mach_case(None,sweep,1.05).mesh.colloc,case.mesh.colloc)
    with pytest.raises(ValueError,match="supersonic"):
        mach_case(None,case,.9)
