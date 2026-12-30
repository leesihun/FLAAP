"""Checks for through-thickness shear recovery in layered shell sections."""
import numpy as np
import pytest

from flaap.io.nastran_fe import laminate_abd


def ply(t, E=12., g=3., theta=0.):
    return np.diag([E,.6*E,.2*E]), np.diag([g,2*g]), t, .3, theta


@pytest.mark.parametrize("method", ["mean","energy","parabolic"])
def test_homogeneous_and_split_stack(method):
    single = [ply(.08,theta=27.)]
    split = [ply(.025,theta=27.),ply(.055,theta=27.)]
    ref = laminate_abd(single)
    for data in [single,split]:
        for actual, expected in zip(laminate_abd(iter(data),laminate_shear=method),ref):
            np.testing.assert_allclose(actual,expected,atol=1.e-13)
    np.testing.assert_allclose(np.linalg.eigvalsh(ref[3]), [.2,.4])


@pytest.mark.parametrize("method", ["energy","parabolic"])
def test_layer_reversal_reference_offset_and_units(method):
    stack=[ply(.03,theta=35.),ply(.10,E=.045,g=.07),ply(.02,E=9.,theta=-15.)]
    def calc(layers,offset=None):
        return laminate_abd(layers,offset,laminate_shear=method)[3]
    S=calc(stack)
    assert np.linalg.eigvalsh(S).min()>0 and abs(S[0,1])>0
    np.testing.assert_allclose(S,calc(stack,1.4))
    np.testing.assert_allclose(S,calc(stack[::-1]))
    np.testing.assert_allclose(1.e3*S,calc([(q,g,t*1.e3,r,a) for q,g,t,r,a in stack]))
    assert S[0,0]<laminate_abd(stack)[3][0,0]


def test_sandwich_energy_matches_independent_quadrature():
    # Unit depth symmetric section, E_faces=12, E_core=0.1. Pure
    # normal stress under unit moment is E(z)*z / integral(E*z*z).
    from scipy.integrate import quad
    faces=ply(.1)
    data=[faces,ply(.8,E=.1,g=.01),faces]
    S=laminate_abd(data,laminate_shear="energy")[3]
    D=2*(12*(.5**3-.4**3)+.1*.4**3)/3
    def tau(z):
        if z>=.4:
            return 12*(.5**2-z*z)/(2*D)
        return (12*(.5**2-.4**2)+.1*(.4**2-z*z))/(2*D)
    F=2*(quad(lambda z:tau(z)**2/.01,0,.4)[0]+quad(lambda z:tau(z)**2/3,.4,.5)[0])
    np.testing.assert_allclose(S,np.diag([1/F,2/F]),rtol=1.e-10)
    assert abs(S[0,0]-laminate_abd(data,laminate_shear="parabolic")[3][0,0])>1.e-5


@pytest.mark.parametrize("method", ["energy","parabolic"])
def test_no_singular_transverse_ply(method):
    with pytest.raises(ValueError,match="positive definite"):
        laminate_abd([ply(.1,g=0)],laminate_shear=method)
    with pytest.raises(ValueError,match="laminate_shear"):
        laminate_abd([ply(.1)],laminate_shear="bad")


def test_preflight_rejects_stiffness_override_for_result_file(tmp_path):
    from flaap.launcher import parse_config, resolve
    f = tmp_path/"input.txt"
    f.write_text("model modal\nstructure nastran\nstructure_file input.f06\n"
                 "units in_lbf_s\nnastran_laminate_shear energy\n")
    _,rep=resolve(parse_config(f))
    assert any("imported modes are fixed" in x.message for x in rep.diagnostics)


def _msc_reference_guide_shear(plies):
    """Transverse shear stiffness T G of MSC Nastran Reference Guide ch. 4 (4-8) .. (4-13), written out directly
    for plies with a diagonal modulus (nu = 0) and theta = 0, one direction (x)."""
    T = sum(p[2] for p in plies)
    zs = np.concatenate(([-.5*T], -.5*T + np.cumsum([p[2] for p in plies])))
    t = np.diff(zs)
    E = np.array([p[0][0, 0] for p in plies])
    G = np.array([p[1][0, 0] for p in plies])
    zc = .5*(zs[1:] + zs[:-1])
    zbar = (E*t*zc).sum()/(E*t).sum()
    EI = (E*t*((zc - zbar)**2 + t**2/12)).sum()
    total, cum = 0., 0.
    for i in range(len(t)):
        z = np.linspace(zs[i], zs[i+1], 2001)
        g = cum + E[i]*(zbar*(z - zs[i]) - .5*(z**2 - zs[i]**2))     # EI tau / V in ply i
        total += np.trapezoid(g*g, z)/G[i]
        cum += E[i]*t[i]*(zbar - zc[i])
    return EI**2/total                  # T G_bar = EI^2 / int (EI tau / V)^2 / G dz


def test_energy_is_the_msc_reference_guide_formula_and_the_default_of_the_fe_builder():
    import inspect
    from flaap.io import nastran_fe as fe
    stack = [ply(.9), ply(1., E=.002, g=.5), ply(.15)]          # unsymmetric sandwich
    S = laminate_abd(stack, laminate_shear="energy")[3][0, 0]
    ref = _msc_reference_guide_shear(stack)
    np.testing.assert_allclose(S, ref, rtol=1.e-5)
    assert S < .5*laminate_abd(stack)[3][0, 0]           # the 5/6 sum G t of 'mean' is too stiff for a sandwich
    for fn in (fe.build_nastran_fe, fe.fe_modal_model):
        assert inspect.signature(fn).parameters["laminate_shear"].default == "energy"


@pytest.mark.parametrize("method", ["energy", "parabolic"])
def test_blank_mat8_transverse_shear_on_rotated_plies(method):
    """A MAT8 with blank G1Z / G2Z (stiffness 1e3 G12, ~6e12 Pa) on 30-degree plies: the rotated shear matrix is
    symmetric only to rounding (~1e-3 absolute); the symmetry check is relative (Hollowell [+30_2/0]s TELAC deck,
    validation/110: was 'positive definite transverse shear are required')."""
    from flaap.io.nastran_fe import _mat8
    _, m = _mat8(["2", "130e9", "10.5e9", "0.28", "6e9", "", "", "1560."])
    stack = [(m["G"], m["Gs"], .000133, 1560., th) for th in (30., 30., 0., 0., 30., 30.)]
    S = laminate_abd(stack, laminate_shear=method)[3]
    assert np.all(np.isfinite(S)) and np.linalg.eigvalsh(S).min() > 0
    np.testing.assert_allclose(S, S.T, rtol=1e-12)
    soft = [(q, g * 1e-3, t, r, a) for q, g, t, r, a in stack]           # G1Z = G2Z = G12: same shape, 1e3 x softer
    np.testing.assert_allclose(S, 1e3 * laminate_abd(soft, laminate_shear=method)[3], rtol=1e-9)
    with pytest.raises(ValueError, match="positive definite"):           # a really unsymmetric ply is still refused
        laminate_abd([(m["G"], np.array([[1., .5], [.1, 1.]]) * 6e12, .0008, 1560., 0.)], laminate_shear=method)
