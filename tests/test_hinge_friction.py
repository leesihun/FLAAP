"""Dry friction (Jenkins element) at a concentrated nonlinear element: flaap.hinge_friction, Element.friction,
``nonlinearN ... friction= kstick=``.

Plant: the plunge-pitch section of tests/test_freeplay_preload.py.  References: closed-form loop area, quadrature of
the force history, and a brute-force integration of the full equations (solve_ivp, small steps)."""
import numpy as np
import pytest
from scipy.integrate import solve_ivp

from flaap.hinge_friction import cycle_state, describing_function_lco, jenkins_df, jenkins_force
from flaap.launcher.nonlinear_spec import decay_note, element_spec, friction_note
from flaap.nonlinear import Cubic, Freeplay, lco_from_history
from flaap.nonlinear import describing_function_lco as df_plain
from flaap.nonlinear_fe import Element, MultiNonlinearAeroelastic, make_law
from test_freeplay_preload import D, KA, RHO, _system

MF = 0.2 * KA * D


@pytest.fixture(scope="module")
def sysm():
    return _system()


def model(sysm, *els):
    return MultiNonlinearAeroelastic(sysm, list(els))


def pitch(mf, law=None, kt=None):
    return Element("pitch", np.array([0.0, 1.0]), law or Freeplay(KA, D), KA, "rad", "node", friction=mf, kt=kt)


def brute(m, V, t, x0):
    """x' = A_free x - sum b (f + T), T' = kt delta' clipped at +-Mf: independent of the event marching."""
    L, els = m.linear(V, RHO), m.elements
    n, ne = L["n"], len(els)
    mf, kt = np.array([e.friction for e in els]), np.array([e.k_stick for e in els])

    def rhs(_t, y):
        T, v = np.clip(y[n:], -mf, mf), L["CDs"] @ y[:n]
        dT = np.where((np.abs(y[n:]) >= mf) & (kt * v * y[n:] > 0), 0.0, kt * v)
        f = np.array([float(e.law.moment(L["Cs"][j] @ y[:n])) for j, e in enumerate(els)])
        return np.r_[L["A_free"] @ y[:n] - (f + T) @ L["BHs"], dT]
    s = solve_ivp(rhs, (0.0, t[-1]), np.r_[x0, np.zeros(ne)], t_eval=t, rtol=1e-8, atol=1e-12, max_step=2e-4)
    return s.y[:n].T @ L["Cs"].T, np.clip(s.y[n:].T, -mf, mf)


def test_loop_area_and_first_harmonic():
    Mf, kt, A = 2.0, 50.0, 0.1
    th = np.linspace(0, 4 * np.pi, 40001)
    d = A * np.sin(th)
    T = jenkins_force(d, Mf, kt)
    c = th >= 2 * np.pi                                          # second cycle: periodic
    area = np.trapezoid(T[c], d[c]) if hasattr(np, "trapezoid") else np.trapz(T[c], d[c])
    assert area == pytest.approx(4 * Mf * (A - Mf / kt), rel=1e-5)
    n1, n2 = (float(x[0]) for x in jenkins_df(A, Mf, kt))
    dth = th[1] - th[0]
    assert n1 == pytest.approx(np.sum(T[c][:-1] * np.sin(th[c][:-1])) * dth / np.pi / A, rel=1e-4)
    assert n2 == pytest.approx(np.sum(T[c][:-1] * np.cos(th[c][:-1])) * dth / np.pi / A, rel=1e-4)
    assert np.pi * n2 * A ** 2 == pytest.approx(area, rel=1e-5)  # energy per cycle
    s1, s2 = jenkins_df(0.5 * Mf / kt, Mf, kt)                   # stuck: a spring without dissipation
    assert s1[0] == pytest.approx(kt) and s2[0] == 0.0


def test_exact_march_equals_ode(sysm):
    m = model(sysm, pitch(MF))
    x0 = m.initial_amplitudes(12.0, RHO, [6 * D])
    r = m.simulate(12.0, RHO, 1.0, x0=x0, dt=1e-3)
    d, T = brute(m, 12.0, r.t, x0)
    assert r.nswitch > 5
    assert np.abs(r.deltas - d).max() < 1e-4 * D
    assert np.abs(r.friction - T).max() < 1e-3 * MF
    assert np.abs(r.friction).max() <= MF * (1 + 1e-9)


def test_two_elements_with_friction(sysm):
    plunge = Element("plunge", np.array([1.0, 0.0]), make_law("freeplay", 5930.0, gap=2e-4), 5930.0, "m", "node",
                     friction=0.3, kt=4000.0)
    m = model(sysm, pitch(MF), plunge)
    x0 = m.initial_amplitudes(12.0, RHO, [6 * D, 1e-3])
    r = m.simulate(12.0, RHO, 0.6, x0=x0, dt=1e-3)
    d, T = brute(m, 12.0, r.t, x0)
    assert np.all(np.abs(r.deltas - d).max(axis=0) < 1e-3 * np.array([D, 2e-4]))
    assert np.all(np.abs(r.friction - T).max(axis=0) < 5e-3 * np.array([MF, 0.3]))


def test_smooth_law_with_friction(sysm):
    m = model(sysm, pitch(MF, law=Cubic(KA, 50 * KA, 0.01)))
    x0 = m.initial_amplitudes(12.0, RHO, [0.02])
    r = m.simulate(12.0, RHO, 0.6, x0=x0, dt=1e-3)
    d, _ = brute(m, 12.0, r.t, x0)
    assert np.abs(r.deltas - d).max() < 1e-3 * 0.02


def test_vanishing_friction_is_the_plain_element(sysm):
    Vs = np.linspace(10, 24, 15)
    a = df_plain(model(sysm, pitch(0.0)), RHO, Vs)
    b = describing_function_lco(model(sysm, pitch(1e-9 * KA * D)), RHO, Vs)
    for V in (16.0, 20.0):
        assert b.amplitude(V).max() == pytest.approx(a.amplitude(V).max(), rel=1e-4)
    m0, m1 = model(sysm, pitch(0.0)), model(sysm, pitch(1e-9 * KA * D))
    x0 = m0.initial_amplitudes(16.0, RHO, [6 * D])
    p, q = (m.simulate(16.0, RHO, 1.0, x0=x0, dt=1e-3) for m in (m0, m1))
    assert np.abs(p.deltas - q.deltas).max() < 1e-4 * np.abs(p.deltas).max()


def test_describing_function_vs_marching(sysm):
    m = model(sysm, pitch(MF))
    df = describing_function_lco(m, RHO, np.array([16.0, 20.0]))
    assert df.amplitude(16.0).size == 0                          # the friction removes the cycle at 16 m/s
    A = df.amplitude(20.0).max()
    r = m.simulate(20.0, RHO, 8.0, x0=cycle_state(m, 20.0, RHO, 1.1 * A), dt=2e-3)
    li = lco_from_history(r.t, r.deltas[:, 0])
    assert li.kind == "lco"
    assert li.amplitude_h1 == pytest.approx(A, rel=0.02)
    assert 2 * np.pi * li.frequency == pytest.approx(df.frequency(20.0)[0], rel=0.01)
    r = m.simulate(16.0, RHO, 8.0, x0=m.initial_amplitudes(16.0, RHO, [6 * D]), dt=2e-3)
    assert lco_from_history(r.t, r.deltas[:, 0]).kind == "decay"


def test_steady_angle_with_friction(sysm):
    """The slider starts unloaded at the steady state, so the shifted laws reproduce the full equations."""
    m = model(sysm, pitch(MF))
    a0 = np.radians(1.0)
    r = m.simulate_preloaded(12.0, RHO, a0, 0.6, 1e-3, amps=[4 * D])
    assert np.all(np.isfinite(r.deltas)) and np.abs(r.friction).max() <= MF * (1 + 1e-9)
    e = m.elements[0]
    T = jenkins_force(r.deltas[:, 0], MF, e.k_stick)             # rate independent: the sequence decides
    assert np.abs(T - r.friction[:, 0]).max() < 0.02 * MF


def test_row_fields():
    d = element_spec("freeplay control=ail gap=0.5 friction=0.6 kstick=900".split())
    assert d["friction"] == 0.6 and d["kstick"] == 900.0
    assert element_spec("cubic control=ail k3=5".split())["friction"] == 0.0
    for bad, word in (("friction=-1", "friction"), ("friction=1 kstick=0", "kstick"), ("kstick=5", "friction=")):
        with pytest.raises(ValueError, match=word):
            element_spec(f"freeplay control=ail gap=0.5 {bad}".split())
    free = [{"V_from": 40.0, "V_to": 70.0}]
    assert "removes" in friction_note([], free, 30, 70)
    assert "48 to 65" in friction_note([{"V_from": 48.0, "V_to": 65.0}], free, 30, 70)


def test_decay_note():
    s = decay_note(60.0, 0.6034, 0.351, "deg")
    assert "0.603 deg" in s and "at 60 m/s" in s and "0.351 deg" in s
    assert "exceed" not in decay_note(60.0, 0.6034, None, "deg")


def test_route_goland_aileron(tmp_path):
    from pathlib import Path
    from flaap.io.results_txt import read_result
    from flaap.launcher import run_config
    src = Path(__file__).parents[1] / "configs/freeplay/ex9/config_goland_aileron_friction.txt"
    text = "\n".join(x for x in src.read_text(encoding="utf-8").splitlines() if not x.startswith(
        ("output_dir", "velocities", "tm_velocities", "nonlinear_scan")))
    cfg = tmp_path / "c.txt"
    cfg.write_text(text + f"\nvelocities 45, 60, 4\ntm_velocities 60\nnonlinear_scan none\nplots false\n"
                   f"output_dir {(tmp_path / 'out').as_posix()}\n", encoding="utf-8")
    run_config(str(cfg))
    sm = read_result(tmp_path / "out" / "results.txt")["summary"]
    assert sm["V_f_stuck"] == pytest.approx(sm["V_f_nominal"], rel=1e-6)     # gap + kstick = nominal stiffness
    row = sm["time_marching"][0]
    assert row["kind"] == "lco" and row["A_tm_deg"] == pytest.approx(row["A_df_deg"], rel=0.02)
    assert "with the friction" in sm["friction_note"]
