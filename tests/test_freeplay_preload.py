"""Steady angle of attack (aerodynamic preload) of the freeplay plant: flaap.nonlinear.PiecewiseLinear.shifted,
flaap.nonlinear_fe.MultiNonlinearAeroelastic.alpha_forcing / steady_state / preloaded_model / simulate_preloaded.

Plant: the Wang et al. (2021) plunge-pitch section of tests/test_freeplay_fixes.py with the Kussner gust column of its
Theodorsen RFA as the steady angle-of-attack load.  The reference of the marching tests is a brute-force integration
of the full equations x' = A_free x + b - bh M(c x) (solve_ivp, small steps), so the shifted-law transformation
is checked against the un-transformed equations, not against itself."""
from dataclasses import replace

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from flaap.models.typical_section import TypicalSection, theodorsen_rfa
from flaap.nonlinear import Freeplay, PiecewiseLinear
from flaap.nonlinear_fe import Element, MultiNonlinearAeroelastic
from flaap.timedomain import AeroelasticSystem

RHO = 1.225
D = np.radians(0.05)
_B, _A, _L = 0.100, -0.250, 0.400
_M, _S, _IA, _KH, _KA, _CH, _CA = 2.900, -0.029, 0.024, 2372.0, 35.50, 3.32, 0.04
KA = _KA / _L


def _system():
    dummy = TypicalSection(b=_B, a=_A, c=0.5, m_W=1, m_T=1, x_alpha=0, x_beta=0, r_alpha2=1, r_beta2=1,
                           omega_h=1, omega_alpha=1, omega_beta=1)
    r3 = theodorsen_rfa(dummy, gust=True)
    rfa = replace(r3, A=r3.A[:, :2, :2].copy(), names=["h", "alpha"], Ag=r3.Ag[:, :2].copy())
    return AeroelasticSystem(np.array([[_M, _S], [_S, _IA]]) / _L, np.diag([_KH, _KA]) / _L, rfa,
                             C=np.diag([_CH, _CA]) / _L)


@pytest.fixture(scope="module")
def plant():
    sysm = _system()
    el = Element("pitch", np.array([0.0, 1.0]), Freeplay(KA, D), KA, "rad", "node")
    return MultiNonlinearAeroelastic(sysm, [el])


def test_shifted_law_values():
    law = Freeplay(10.0, 0.01, 0.002)
    sh = law.shifted(0.03, -0.5)
    y = np.linspace(-0.05, 0.05, 41)
    assert np.allclose(sh.moment(y), law.moment(y + 0.03) - 0.5, atol=1e-12)
    assert np.allclose(sh.breaks, law.breaks - 0.03)
    assert sh.scale == pytest.approx(law.scale)
    lin = PiecewiseLinear([], [7.0], (0.0, 0.1), 7.0)           # no corner: a linear spring with an offset
    assert np.allclose(lin.shifted(0.2, 0.3).moment(y), lin.moment(y + 0.2) + 0.3)


def test_steady_state_balances_forcing(plant):
    V, a0 = 15.0, np.radians(2.0)
    L = plant.linear(V, RHO)
    xp = plant.steady_state(V, RHO, a0)
    assert np.allclose(L["ss"].A @ xp + plant.alpha_forcing(V, RHO, a0), 0.0, atol=1e-9 * np.abs(xp).max())
    assert np.all(xp[2:4] == pytest.approx(0.0, abs=1e-12))     # no rates at rest
    # linear in alpha0
    assert np.allclose(plant.steady_state(V, RHO, 2 * a0), 2 * xp)


def test_preloaded_model_shifts_laws(plant):
    V, a0 = 15.0, np.radians(2.0)
    view, xp = plant.preloaded_model(V, RHO, a0)
    dp = float(plant.elements[0].b @ xp[:2])
    e = view.elements[0]
    assert e.info["delta_static"] == pytest.approx(dp)
    y = np.linspace(-3 * D, 3 * D, 25)
    assert np.allclose(e.law.moment(y), plant.elements[0].law.moment(y + dp) - KA * dp, atol=1e-12)


def test_simulate_preloaded_matches_brute_force(plant):
    """The exact marching of the shifted model equals a direct integration of the un-shifted equations with the
    constant forcing (corner crossings handled by tight tolerances)."""
    V, a0, t_end, dt = 12.0, np.radians(1.0), 1.5, 0.002
    L = plant.linear(V, RHO)
    xp = plant.steady_state(V, RHO, a0)
    bias = plant.alpha_forcing(V, RHO, a0)
    c, bh, Af = L["Cs"][0], L["BHs"][0], L["A_free"]
    law = plant.elements[0].law
    x0 = xp.copy()
    x0[:2] += np.array([0.0, 1.0]) * 3 * D                      # pitch 3 half-gaps off the steady state

    def f(t, x):
        return Af @ x + bias - bh * float(law.moment(c @ x))
    ref = solve_ivp(f, (0.0, t_end), x0, t_eval=np.arange(0, t_end + 0.5 * dt, dt), method="DOP853", rtol=1e-11,
                    atol=1e-14)
    r = plant.simulate_preloaded(V, RHO, a0, t_end, dt, amps=[3 * D])
    assert r.status == "ok"
    assert np.max(np.abs(r.deltas[:, 0] - ref.y.T @ c)) < 2e-3 * 3 * D
    assert r.delta_static[0] == pytest.approx(float(c @ xp))


def test_preload_zero_equals_plain_marching(plant):
    V = 12.0
    r0 = plant.simulate_preloaded(V, RHO, 0.0, 1.0, 0.002, amps=[3 * D])
    r1 = plant.simulate(V, RHO, 1.0, x0=plant.initial_amplitudes(V, RHO, [3 * D]), dt=0.002)
    assert np.max(np.abs(r0.deltas - r1.deltas)) < 1e-9


def test_preload_needs_piecewise_linear_law(plant):
    from flaap.nonlinear import Cubic
    cub = MultiNonlinearAeroelastic(plant.system, [Element("c", np.array([0.0, 1.0]), Cubic(KA, 1e3, 0.01), KA,
                                                           "rad", "node")])
    with pytest.raises(ValueError, match="piecewise-linear"):
        cub.preloaded_model(12.0, RHO, 0.01)
