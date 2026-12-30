"""Damper of a nonlinear element: the viscous constant ``c`` and the quadratic (hydraulic) one ``c2``."""
import numpy as np
import pytest
from scipy.integrate import solve_ivp

from flaap.harmonic_balance import Solver, harmonic_balance_lco
from flaap.launcher.nonlinear_spec import element_spec
from flaap.models.typical_section import section_system, vasconcellos2016
from flaap.nonlinear import Freeplay
from flaap.nonlinear_fe import Element, MultiNonlinearAeroelastic, add_dampers, make_law
from flaap.nonlinear_response import NonlinearResponse, element_plant
from test_nonlinear_transient import FREEPLAY, PULSE, WING, codes, run, series

D0 = np.radians(1.0)
GRID = "velocity 60\nt_end 0.5\ndt 1.0e-3\n"


@pytest.fixture(scope="module")
def section():
    sec = vasconcellos2016()
    return sec, section_system(sec)[0]


def _flap(section, law=None, **kw):
    sec, sysm = section
    b = np.zeros(sysm.ns)
    b[sysm.names.index("beta")] = 1.0
    return Element("flap", b, law or make_law("damper", sec.K_beta, scale=D0), K_nom=sec.K_beta, **kw)


@pytest.mark.parametrize("gap", [False, True])
def test_response_matches_an_adaptive_integration(section, gap):
    sec, sysm = section
    e = _flap(section, Freeplay(sec.K_beta, D0) if gap else None, c2=0.05)
    ss = element_plant(sysm, [e], 6.0, sec.rho, gust=False, forces=np.eye(sysm.ns)[:, :1])
    nl = NonlinearResponse(ss, [e])
    t = np.arange(0, 1.0, 1 / 1024)
    u = 5.0 * np.interp(t, [0.0, 0.05, 0.1], [0.0, 1.0, 0.0])[:, None]
    y, x = nl.simulate(t, u)
    c, d = nl.phases[0].c[0], nl.phases[0].v[0]

    def rhs(ti, z):
        dl, v = c @ z, d @ z
        p = -(float(e.law.moment(dl)) + e.c2 * v * abs(v) - e.K_nom * dl)
        return ss.A @ z + ss.B[:, 0] * np.interp(ti, t, u[:, 0]) + ss.B[:, -1] * p
    r = solve_ivp(rhs, (0, t[-1]), np.zeros(ss.A.shape[0]), t_eval=t, rtol=1e-9, atol=1e-12, max_step=2e-3)
    a, b = x @ c, r.y.T @ c
    assert np.abs(a - b).max() < 1e-3 * np.abs(b).max()
    v = x @ d
    law = np.array([float(e.law.moment(q)) for q in a])
    assert np.allclose(y[:, nl.index("nlm:flap")], law + e.c2 * v * np.abs(v), atol=1e-3 * np.abs(law).max())
    free, _ = NonlinearResponse(ss, [_flap(section, e.law)]).simulate(t, u)            # the damper does something
    assert np.abs(free[:, nl.index("nl:flap")] - a).max() > 0.02 * np.abs(a).max()


def test_viscous_part_is_the_damping_matrix(section):
    sysm = section[1]
    C = add_dampers(sysm.C, [_flap(section, c=0.3), _flap(section, c=0.2)])
    i = sysm.names.index("beta")
    D = C - sysm.C
    assert D[i, i] == pytest.approx(0.5) and np.count_nonzero(D) == 1


def test_harmonic_balance_jacobian(section):
    sec, sysm = section
    s = Solver(MultiNonlinearAeroelastic(sysm, [_flap(section, Freeplay(sec.K_beta, D0), c2=0.05)]), sec.rho, 3)
    pl, w = s.plant(6.0), 25.0
    q = np.array([[0.1, 3.0, 0.4, 0.2, -0.1, 0.3, 0.1]])
    _, J, _ = s.force(pl, q, w)
    for k in range(q.size):
        dq = np.zeros_like(q)
        dq[0, k] = 1e-5
        num = (s.force(pl, q + dq, w)[0] - s.force(pl, q - dq, w)[0]) / 2e-5
        assert np.allclose(J[0][:, k], num[0], atol=2e-3 * np.abs(J).max())
    num = (s.force(pl, q, w + 1e-4)[0] - s.force(pl, q, w - 1e-4)[0]) / 2e-4
    assert np.allclose(s._force_w(q, w), num, rtol=1e-5, atol=1e-9)


@pytest.mark.parametrize("gap", [True, False], ids=["freeplay", "spring"])
def test_limit_cycle_of_harmonic_balance_and_time_marching(section, gap):
    """Freeplay below the flutter speed; without a gap the quadratic damper alone bounds the flutter motion."""
    sec, sysm = section
    law = Freeplay(sec.K_beta, D0) if gap else None
    m = MultiNonlinearAeroelastic(sysm, [_flap(section, law, c2=0.05)])
    Vf = m.flutter_speed(sec.rho, np.array([sec.K_beta]), (2.0, 30.0), 80)[0]
    V = 6.0 if gap else 1.01 * Vf
    hb = harmonic_balance_lco(m, sec.rho, np.linspace(0.998, 1.002, 5) * V, 9)
    c = hb.at(V)[-1]
    li = m.simulate(V, sec.rho, 40.0, x0=1.2 * hb.start[c["nearest"]], dt=0.005).lco()
    assert li.kind == "lco"
    assert c["amplitude"][0] == pytest.approx(li.amplitude, rel=0.01)
    assert c["omega"] / 2 / np.pi == pytest.approx(li.frequency, rel=0.01)
    if gap:
        c0 = harmonic_balance_lco(MultiNonlinearAeroelastic(sysm, [_flap(section, law)]), sec.rho,
                                  np.linspace(0.97, 1.03, 5) * V, 9).at(V)[-1]
        assert c["amplitude"][0] < 0.98 * c0["amplitude"][0]
    else:                                                       # too much damping loses the flutter margin again
        big = hb.at(V, stable_only=False)[-1]
        assert big["amplitude"][0] > 5 * c["amplitude"][0] and not hb.stable[big["nearest"]]


def test_marching_stops_when_the_motion_is_unbounded(section):
    sec, sysm = section
    m = MultiNonlinearAeroelastic(sysm, [_flap(section, c2=0.05)])
    r = m.simulate(1.3 * 9.23, sec.rho, 40.0, x0=m.initial_amplitudes(12.0, sec.rho, [D0]), dt=0.005, integrator="LSODA")
    assert r.diverged and r.t[-1] < 40.0 and len(r.t) == len(r.x)


def test_route_viscous_damper_is_linear(tmp_path):
    s, out = run(tmp_path, "c", WING + PULSE + GRID + "nonlinear1 damper control=aileron c=2.0\n")
    _, a = series(out)
    for k in ("element:aileron", "element_load:aileron"):
        assert np.allclose(a[k], a[k + ":linear"], atol=2e-3 * np.abs(a[k]).max()), k
    _, o0 = run(tmp_path, "none", WING + PULSE + GRID)
    b = series(o0)[1]
    k = next(k for k in a if k.startswith("disp:") and not k.endswith(":linear"))
    assert np.abs(a[k] - b[k]).max() > 1e-4 * np.abs(b[k]).max()
    assert s["elements"][0]["damping"] == 2.0


def test_route_quadratic_damper_with_freeplay(tmp_path):
    s, out = run(tmp_path, "q", WING + PULSE + GRID + FREEPLAY.replace("gap=0.5", "gap=0.5 c2=5.0"))
    _, a = series(out)
    _, b = series(run(tmp_path, "f", WING + PULSE + GRID + FREEPLAY)[1])
    assert np.abs(a["element:aileron"]).max() < np.abs(b["element:aileron"]).max()
    assert s["elements"][0]["damping_quadratic"] == 5.0


@pytest.mark.parametrize("text, word", [
    ("damper control=a", "needs c="), ("freeplay control=a gap=1 c=-1", "c must be"),
    ("damper node=3 comp=3 c=1 steady=5", "steady"), ("damper node=3 comp=3 c=1 friction=5", "kstick"),
    ("damper control=a c=1 gap=1", "do not apply")])
def test_spec_errors(text, word):
    with pytest.raises(ValueError, match=word):
        element_spec(text)


def test_preflight_accepts_a_damper_without_a_spring():
    text = WING.replace("hinge_dof aileron", "").replace("hinge_frequency 10.0", "").replace("control_mass 3.7", "")
    assert not codes(text + PULSE + GRID + "nonlinear1 damper node=21 comp=3 c2=100\n")
