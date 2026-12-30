"""Response of a system with freeplay, friction and other nonlinear elements to loads, gusts and a control law
(flaap.nonlinear_response)."""
import numpy as np
import pytest
import scipy.linalg as sla
from scipy.integrate import solve_ivp

from flaap.models.typical_section import section_system, vasconcellos2016
from flaap.nonlinear import Cubic, Freeplay, PiecewiseLinear
from flaap.nonlinear_fe import Element, MultiNonlinearAeroelastic
from flaap.nonlinear_response import (NonlinearResponse, ResponseDiverged, element_plant, equilibrium_deflection)

D0 = np.radians(1.0)
V = 6.0


@pytest.fixture(scope="module")
def section():
    sec = vasconcellos2016()
    sysm, _ = section_system(sec)
    return sec, sysm


def _flap(sec, sysm, law=None, **kw):
    b = np.zeros(sysm.ns)
    b[sysm.names.index("beta")] = 1.0
    return Element("flap", b, law or Freeplay(sec.K_beta, D0), K_nom=sec.K_beta, **kw)


def _pulse(t, sysm, size):
    """A generalized force on the first coordinate: a triangle of 0.1 s."""
    return size * np.interp(t, [0.0, 0.05, 0.1], [0.0, 1.0, 0.0])[:, None]


def _run(sec, sysm, els, t, u, x0=None, **kw):
    F = np.eye(sysm.ns)[:, :1]
    ss = element_plant(sysm, els, V, sec.rho, gust=False, forces=F)
    nl = NonlinearResponse(ss, els, **kw)
    y, x = nl.simulate(t, u, x0)
    return ss, nl, y, x


def test_linear_element_gives_the_linear_response(section):
    sec, sysm = section
    e = _flap(sec, sysm, PiecewiseLinear([], [sec.K_beta], (0, 0), sec.K_beta))
    t = np.arange(0, 1.0, 1 / 512)
    u = _pulse(t, sysm, 5.0)
    ss, nl, y, x = _run(sec, sysm, [e], t, u)
    y0, x0 = ss.simulate(t, np.hstack([u, 0 * u]))
    assert np.allclose(x, x0, rtol=0, atol=1e-10 * np.abs(x0).max())
    assert np.allclose(y[:, :-1], y0, rtol=0, atol=1e-9 * np.abs(y0).max())
    assert np.allclose(y[:, -1], sec.K_beta * y[:, nl.index("nl:flap")], atol=1e-12)
    assert not sysm.groups                                          # the system is left as it was


def test_propagators_are_the_matrix_exponential(section):
    sec, sysm = section
    e = _flap(sec, sysm)
    ss = element_plant(sysm, [e], V, sec.rho, gust=False, forces=np.eye(sysm.ns)[:, :1])
    nl = NonlinearResponse(ss, [e])
    ph, h = nl.phases[0], 1 / 256
    pr = ph.props(((1,), (0,), (0.0,)), h)                          # inside the gap
    A = ss.A + e.K_nom * ss.B[:, [-1]] @ ph.c
    n, m = A.shape[0], ph.B.shape[1]
    for l in (30, 27, 5):
        s = h / 2 ** (30 - l)
        M = np.zeros((n + 2 * m,) * 2)
        M[:n, :n], M[:n, n:n + m], M[n:n + m, n + m:] = A, ph.B, np.eye(m)
        X = sla.expm(M * s)
        E, G1, G2 = pr[l]
        for a, b in ((E, X[:n, :n] - np.eye(n)), (G1, X[:n, n:n + m]), (G2, X[:n, n + m:])):
            assert np.allclose(a, b, rtol=1e-9, atol=1e-11 * np.abs(b).max() + 1e-15)


@pytest.mark.parametrize("friction", [0.0, 0.3])
def test_free_motion_is_that_of_the_freeplay_route(section, friction):
    sec, sysm = section
    e = _flap(sec, sysm, friction=friction * sec.K_beta * D0)
    t = np.arange(0, 2.0 + 1e-9, 1 / 256)
    m = MultiNonlinearAeroelastic(sysm, [e])
    x0 = m.initial_state(V, sec.rho, beta=2.5 * D0)
    r = m.simulate(V, sec.rho, 2.0, x0=x0, dt=1 / 256, method="exact")
    _, nl, y, x = _run(sec, sysm, [e], t, np.zeros((t.size, 1)), x0)
    assert nl.info["events"] >= 5
    assert np.allclose(x[:, :sysm.ns], r.eta, rtol=0, atol=1e-6 * np.abs(r.eta).max())


def test_forced_response_against_an_integrator_and_another_step(section):
    sec, sysm = section
    e = _flap(sec, sysm, friction=0.2 * sec.K_beta * D0)
    t = np.arange(0, 1.0 + 1e-9, 1 / 320)
    u = _pulse(t, sysm, 8.0)
    ss, nl, y, x = _run(sec, sysm, [e], t, u)
    assert nl.info["events"] > 4
    t2 = np.arange(0, 1.0 + 1e-9, 1 / 1280)
    _, _, y2, x2 = _run(sec, sysm, [e], t2, _pulse(t2, sysm, 8.0))
    assert np.allclose(x, x2[::4], rtol=0, atol=1e-6 * np.abs(x).max())
    c, v = nl.phases[0].c[0], nl.phases[0].v[0]
    lim = e.friction

    def rhs(s, z):                                                   # last state: friction force / its limit
        q, w = z[:-1], z[-1]
        d, r = c @ q, v @ q
        p = -(float(e.law.moment(d)) + lim * w - e.K_nom * d)
        dw = 0.0 if (w >= 1 and r > 0) or (w <= -1 and r < 0) else e.k_stick * r / lim
        return np.r_[ss.A @ q + ss.B[:, 0] * _pulse(np.array([s]), sysm, 8.0)[0, 0] + ss.B[:, 1] * p, dw]
    s = solve_ivp(rhs, (0, 1), np.zeros(ss.n + 1), rtol=1e-8, atol=1e-11, max_step=5e-4, t_eval=t)
    assert np.allclose(s.y[:-1].T[:, :sysm.ns], x[:, :sysm.ns], rtol=0, atol=2e-3 * np.abs(x[:, :sysm.ns]).max())


def test_steady_load_closes_the_gap(section):
    sec, sysm = section
    law = Freeplay(sec.K_beta, D0)
    M = 0.5 * sec.K_beta * D0
    assert equilibrium_deflection(law, M) == pytest.approx(1.5 * D0)
    assert equilibrium_deflection(law, 0.0) == 0.0
    d = equilibrium_deflection(Cubic(2.0, 50.0), -3.0)
    assert d < 0 and 2.0 * d + 50.0 * d ** 3 == pytest.approx(-3.0)
    e = _flap(sec, sysm)
    t = np.arange(0, 0.6, 1 / 512)
    ss, nl, y, x = _run(sec, sysm, [e], t, _pulse(t, sysm, 1e-3), steady=[M])     # the hinge stays loaded
    y0, x0 = ss.simulate(t, np.hstack([_pulse(t, sysm, 1e-3), np.zeros((t.size, 1))]))
    assert nl.info["events"] == 0
    assert np.allclose(x, x0, rtol=0, atol=1e-9 * np.abs(x0).max())
    assert y[0, nl.index("nl:flap")] == pytest.approx(1.5 * D0)
    assert y[0, -1] == pytest.approx(M)
    _, nl, _, _ = _run(sec, sysm, [e], t, _pulse(t, sysm, 20.0), steady=[M])      # and is unloaded by a large one
    assert nl.info["events"] > 0


def test_smooth_law_converges_with_the_square_of_the_step(section):
    sec, sysm = section
    e = _flap(sec, sysm, Cubic(sec.K_beta, 40.0 * sec.K_beta))

    def tip(dt):
        t = np.arange(0, 0.5 + 1e-9, dt)
        return _run(sec, sysm, [e], t, _pulse(t, sysm, 10.0))[3][-1, :sysm.ns]
    ref = tip(1 / 5120)
    a, b = (np.abs(tip(d) - ref).max() for d in (1 / 320, 1 / 640))
    assert b < 1e-3 * np.abs(ref).max()
    assert 3.0 < a / b < 5.5


def test_growing_motion_is_reported(section):
    sec, sysm = section
    e = _flap(sec, sysm, PiecewiseLinear([], [sec.K_beta], (0, 0), sec.K_beta))
    ss = element_plant(sysm, [e], 30.0, sec.rho, gust=False, forces=np.eye(sysm.ns)[:, :1])
    assert ss.eig().real.max() > 0
    t = np.arange(0, 40.0, 1 / 128)
    with pytest.raises(ResponseDiverged, match="diverges at t"):
        NonlinearResponse(ss, [e]).simulate(t, _pulse(t, sysm, 5.0))
