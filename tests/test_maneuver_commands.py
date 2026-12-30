"""Route maneuver / mode command with several commands (rows commandN) and the lateral states of a free airplane."""
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from flaap.aero.gaf import GAFTable
from flaap.aero.rfa import fit_roger
from flaap.io.results_txt import read_result
from flaap.launcher import resolve, run_config
from flaap.launcher.parser import parse_text
from flaap.launcher.result_names import describe
from flaap.maneuver import DirectManeuver, command_input, flight_states, simulate_controls
from flaap.timedomain import AeroelasticSystem

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "configs/maneuver/ex8/config_fsw_aileron_rudder.txt"
G, B, V, RHO = 9.80665, 0.5, 20.0, 1.0
NAMES = ["lateral", "roll", "ail", "rud"]
M = np.array([[2.0, 0.1], [0.1, 0.5]])
A0 = np.array([[0.0, 0.05, 0.02, 0.3], [0.0, 0.0, 0.10, 0.02], [0] * 4, [0] * 4])
A1 = np.array([[-0.5, 0.0, 0.0, 0.0], [0.1, -0.8, 0.0, 0.0], [0] * 4, [0] * 4])


def free_system():
    k = np.r_[0.0, np.geomspace(0.01, 4.0, 40)]
    tab = GAFTable(k, np.array([A0 + 1j * x * A1 for x in k]), None, 0.0, B, NAMES)
    sy = AeroelasticSystem(M, np.zeros((2, 2)), fit_roger(tab, nlag=2), n_ctrl=2, names=NAMES)
    sy.bank_gravity = G
    return sy, tab


PULSES = {"ail": [(0.0, 0.0), (0.1, 0.05), (0.4, 0.05), (0.5, 0.0)], "rud": [(0.2, 0.0), (0.4, -0.03), (0.6, 0.0)]}


def test_banked_aircraft_is_pulled_sideways_by_its_weight():
    """Against the equations written out by hand: M [y'' + g phi, phi''] = q (A0 x + A1 (b/V) x')."""
    sy, tab = free_system()
    q = 0.5 * RHO * V * V
    t = np.arange(0.0, 1.5 + 1e-9, 0.0025)
    r = simulate_controls(sy, V, RHO, {n: command_input(t, p) for n, p in PULSES.items()}, t)

    def f(tt, x):
        d = [np.interp(tt, *np.array(PULSES[n]).T) for n in ("ail", "rud")]
        acc = np.linalg.solve(M, q * (A0[:2] @ np.r_[x[:2], d] + A1[:2, :2] @ x[2:] * B / V))
        return np.r_[x[2:], acc[0] - G * x[1], acc[1]]

    e = solve_ivp(f, (0, 1.5), np.zeros(4), t_eval=t, rtol=1e-9, atol=1e-12, max_step=0.01).y
    for i, n in enumerate(NAMES[:2]):
        assert np.max(np.abs(r.series(f"eta:{n}") - e[i])) < 2e-3 * np.max(np.abs(e[i]))
    ay = np.gradient(e[2], t) + G * e[1]                             # what an accelerometer on board feels
    assert np.max(np.abs(r.series("etadd:lateral") - ay)[5:-5]) < 0.02 * np.max(np.abs(ay))
    fs = flight_states(r, V)
    np.testing.assert_allclose(fs["n_y"], r.series("etadd:lateral") / G)
    np.testing.assert_allclose(fs["beta"], r.series("etad:lateral") / V, atol=1e-12)    # no yaw: beta = y' / V


def test_direct_and_state_space_agree_with_two_controls():
    sy, tab = free_system()
    t = np.arange(0.0, 1.5 + 1e-9, 0.0025)
    m = {n: (lambda tt, p=p: command_input(tt, p)) for n, p in PULSES.items()}
    r = simulate_controls(sy, V, RHO, {n: f(t) for n, f in m.items()}, t)
    d = DirectManeuver(sy, V, RHO, tab, ["ail", "rud"], 1.5, dt=0.0025).run(m)
    for s in ("eta:lateral", "eta:roll", "etad:roll", "etadd:lateral"):
        assert np.max(np.abs(d.series(s) - r.series(s))) < 0.01 * np.max(np.abs(r.series(s))), s


def run(tmp, name, **over):
    d = tmp / name
    run_config(EX, output_dir=d, verbose=False, overrides=dict({"plots": False}, **over))
    return read_result(d / "timehist_maneuver.txt"), read_result(d / "results.txt")["summary"]


AIL = ["control=aileron", "shape=ramp", "amp=1.5", "dur=0.1"]
RUD = ["control=rudder", "shape=ramp", "amp=-0.6", "dur=0.1"]


def test_two_commands_are_the_sum_of_the_two(tmp_path):
    o = {"t_end": 0.6}
    off = lambda c: [x if not x.startswith("amp") else "amp=1e-9" for x in c]
    both, s = run(tmp_path, "both", command1=AIL, command2=RUD, **o)
    a, _ = run(tmp_path, "a", command1=AIL, command2=off(RUD), **o)
    r, _ = run(tmp_path, "r", command1=off(AIL), command2=RUD, **o)
    for n in ("phi [deg]", "p [deg/s]", "r [deg/s]", "beta [deg]", "n_y", "root.Mx.fsm", "fin_root.Mx.fsm"):
        x = np.asarray(both["series"][n])
        np.testing.assert_allclose(np.asarray(a["series"][n]) + np.asarray(r["series"][n]), x, atol=1e-5 * np.abs(x).max())
    assert s["peak_controls_deg"]["aileron"] == pytest.approx(1.5)
    assert s["peak_controls_deg"]["rudder"] == pytest.approx(-0.6)


@pytest.mark.parametrize("method", ("rfa", "direct"))
def test_steady_roll_rate_is_the_one_of_the_trim(tmp_path, method):
    """Both controls held: the roll rate settles on the static antisymmetric trim (another solver, no time in it)."""
    o = {"rigid_body_axes": ["roll"], "loads_output": False}
    run_config(ROOT / "configs/trim/ex22/config_fsw_antisymmetric.txt", output_dir=tmp_path / "trim", verbose=False,
               overrides=dict(o, plots=False, trim_free=["roll_rate"], trim_fixed=["aileron", 1.5, "rudder", -0.6]))
    p = read_result(tmp_path / "trim/results.txt")["summary"]["roll_rate_deg_s"]        # right wing down
    _, s = run(tmp_path, "m", command1=AIL, command2=RUD, t_end=2.0, maneuver_method=method, **o)
    assert s["final"]["roll_rate_deg_s"] == pytest.approx(-p, rel=1e-3)                 # right wing up
    assert any("bank angle reaches" in w for w in s["warnings"])


def codes(**over):
    lines = dict(model="maneuver", mode="command", structure="goland", mach=0.3, velocity=100, density=1.225,
                 rigid_modes="true", rigid_body_axes="plunge, pitch", surface1="name=wing root=0,0,0 tip=0,6,0 cr=1.8 ct=1.8",
                 control1="flap, wing, 0.7, 0.5, 0.9", t_end=2.0, dt=0.005)
    lines.update(over)
    rep = resolve(parse_text("\n".join(f"{k} {v}" for k, v in lines.items() if v is not None)))[1]
    return {d.code for d in rep.diagnostics if d.code.startswith("CFG-MAN") or "command_table" in str(d.field)}


def test_messages():
    assert codes(command1="control=flap shape=ramp amp=2 dur=0.2") == set()             # no command_table needed
    assert codes() != set()                                                             # nothing commanded at all
    assert "CFG-MAN-001" in codes(command1="control=flap shape=ramp")
    assert "CFG-MAN-001" in codes(command1="shape=ramp amp=2 dur=0.2")
    assert "CFG-MAN-002" in codes(command1="control=nose shape=ramp amp=2 dur=0.2")
    assert "CFG-MAN-003" in codes(command1="control=flap shape=step amp=2")
    assert "CFG-MAN-003" not in codes(command1="control=flap shape=step amp=2", actuator="20")
    assert "CFG-MAN-004" in codes(command1="control=flap shape=ramp amp=2 t0=3 dur=0.2")


@pytest.mark.parametrize("path", ("peak_controls_deg.rudder", "final.beta_deg", "peak_roll_rate_deg_s", "peak_ny"))
def test_results_have_names(path):
    words = describe(path)[0]
    assert words and "_" not in words
