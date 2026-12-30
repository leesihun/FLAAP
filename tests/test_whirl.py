"""Whirl route: momentum inflow branch, collective trim and windmilling (zero shaft torque) trim.

The propeller is the 4-blade rotor of Bohnisch et al. 2024 (validation/research/run_2026-12-14/whirl_cause): at
60 m/s and T = 750 N the old solver trimmed to a state with v_i = -59.9 m/s (no through-flow, momentum residual
-496 N) because the inflow Newton accepted the branch v_i <= -V/2 and the collective scan warm-started it.
"""
import math

import numpy as np
import pytest
from scipy.optimize import brentq

from flaap import whirl as W
from flaap import whirl_fe as WF

RHO = 1.225
E_S = np.array([-1.0, 0.0, 0.0])
E_1 = np.array([0.0, 1.0, 0.0])
Z3 = np.zeros(3)


def _rotor(**kw):
    d = dict(blades=4, radius=0.9, chord=0.2196, root_cutout=0.125, twist_deg=-34.0, rpm=2500.0,
             polar_inertia=2.38, mass=8.8, n_radial=12, n_azimuth=24)
    d.update(kw)
    return W.Rotor(**d)


def _model(**kw):
    return W.WhirlModel(_rotor(**kw), W.Pylon(), RHO)


def _residual(model, col, V, v):
    """A2 v |V + v| - T(v) for the forward rotor (through-flow V along -e_s)."""
    T = W.hub_loads(model.rotor, col, RHO, E_S, E_1, np.array([V, 0, 0]) - v * E_S)[0] @ E_S
    return 2 * RHO * model.rotor.disk_area * v * abs(V + v) - T


def _hub_rotor(thrust=None, torque=None, collective=None):
    ar = WF.AttachedRotor("prop", _rotor(), 0, E_S, np.array([-0.7, 0, 0]), pivot=np.array([-0.3, 0, 0]),
                          in_model=False, mount=(4e4, 4e4), mount_inertia=(2.25, 2.25, 0), nacelle_mass=25.0,
                          thrust=thrust, collective_deg=collective, torque=torque)
    return WF.HubRotor(ar, RHO)


# ------------------------------------------------------------------ inflow
def test_momentum_lower_bound():
    assert W.momentum_lower_bound(10.0, 0.0) == pytest.approx(-5.0)
    assert W.momentum_lower_bound(0.0, 5.0) is None            # hover / edgewise: no bound
    assert W.momentum_lower_bound(10.0, 4.0) is None            # vt^2 > vn^2 / 8: v hypot(vn + v, vt) monotone
    lo = W.momentum_lower_bound(10.0, 1.0)                      # local minimum of v hypot(vn + v, vt)
    g = lambda v: v * math.hypot(10.0 + v, 1.0)                 # noqa: E731
    assert g(lo - 1e-4) > g(lo) < g(lo + 1e-4)


def test_inflow_physical_branch_from_bad_start():
    """A warm start on the windmill-brake side (v_i = -V) still gives the physical root v_i > -V/2."""
    m = _model()
    V, col = 60.0, math.radians(21.0)
    for v0 in (None, -59.9, -45.0, 5.0):
        sol = m._inflow(col, V, E_S, E_1, Z3, Z3, v0=v0)
        assert sol.status == "ok"
        assert sol.v > -0.5 * V
        assert sol.through_flow == pytest.approx(V + sol.v)
        assert abs(_residual(m, col, V, sol.v)) < 1e-6
    ref = brentq(lambda v: _residual(m, col, V, v), -0.5 * V + 1e-9, 50.0, xtol=1e-13)
    assert m._solve_inflow(col, V, E_S, E_1, Z3, Z3, v0=-59.9) == pytest.approx(ref, abs=1e-8)


def test_inflow_below_momentum_limit_is_clamped_and_flagged():
    """T < -rho A V^2 / 2 (collective -30 deg at 60 m/s, c_l clipped): no momentum solution -> held at -V/2."""
    m = _model()
    V = 60.0
    for cdeg in (-30.0, 0.641):        # 0.641 deg: the old T = 750 N "trim" (v_i = -59.9 m/s, residual -496 N)
        sol = m._inflow(math.radians(cdeg), V, E_S, E_1, Z3, Z3, v0=-59.9)
        assert sol.status == "clamped"
        assert sol.v == pytest.approx(-0.5 * V)
        assert sol.residual > 0


def test_inflow_unchanged_where_newton_was_physical():
    """Points on the physical branch keep the Newton value bit for bit (TN D-1807 / shipped configs unchanged)."""
    m = _model()
    V, col = 133.0, math.radians(39.7)
    v_new = m._solve_inflow(col, V, E_S, E_1, Z3, Z3)
    assert v_new > -0.5 * V
    assert abs(_residual(m, col, V, v_new)) < 1e-6


# ------------------------------------------------------------------ trim
def test_thrust_trim_from_bad_starting_speed():
    """T = 750 N at 60 m/s (the sweep start that used to land on v_i = -V): physical branch, residual ~ 0."""
    m = _model()
    op = m.operating_point(60.0, thrust=750.0)
    assert op.thrust == pytest.approx(750.0, abs=1e-4)
    assert op.induced > -30.0
    assert op.inflow_status == "ok"
    assert abs(op.momentum_residual) < 1e-4
    assert op.through_flow == pytest.approx(60.0 + op.induced)
    assert 15.0 < op.collective_deg < 30.0                      # the physical bracket (20 .. 22.5 deg)
    hr = _hub_rotor(thrust=750.0)                               # airframe path, cold and from a bad guess
    bad = W.OperatingPoint(60.0, RHO, math.radians(0.641), 750.0, 0.0, -59.89, np.array([59.89, 0, 0]),
                           np.zeros(3), np.zeros(3))
    for g in (None, bad):
        o = hr.operating_point(60.0, guess=g)
        assert o.collective_deg == pytest.approx(op.collective_deg, abs=1e-6)
        assert o.inflow_status == "ok"


def test_sweep_from_60_matches_cold_trim():
    """A thrust sweep started at 60 m/s stays on the physical branch: at 133 m/s it equals the cold trim."""
    m = _model()
    res = W.whirl_sweep(m, [60.0, 100.0, 133.0], thrust=750.0)
    cold = m.operating_point(133.0, thrust=750.0)
    op = res.ops[-1]
    assert op.collective_deg == pytest.approx(cold.collective_deg, abs=1e-6)
    assert op.collective_deg > 30.0                             # 39.7 deg, not 1.18 deg (non-physical)
    assert all(o.inflow_status == "ok" for o in res.ops)


def test_zero_thrust_is_not_the_vi_equals_minus_V_state():
    """rotor_thrust 0 used to land on collective 0.13 deg with v_i = -V (no through-flow)."""
    m = _model()
    op = m.operating_point(133.0, thrust=0.0)
    assert abs(op.thrust) < 1e-3
    assert abs(op.induced) < 1.0
    assert op.collective_deg > 30.0
    assert op.torque < -10.0                                    # zero thrust still absorbs shaft power


def test_zero_torque_trim_is_windmilling():
    """rotor_torque 0: shaft torque 0 (windmilling), small negative thrust; equals a collective root search."""
    m = _model()
    V = 133.0
    op = m.operating_point(V, torque=0.0)
    assert abs(op.torque) < 1e-4
    assert op.thrust < 0.0
    assert op.inflow_status == "ok"
    c = brentq(lambda d: m.operating_point(V, d).torque, 30.0, 45.0, xtol=1e-10)
    assert op.collective_deg == pytest.approx(c, abs=1e-6)
    hr = _hub_rotor(torque=0.0)
    assert hr.ar.thrust is None
    o = hr.operating_point(V)
    assert o.collective_deg == pytest.approx(c, abs=1e-6)
    res = W.whirl_sweep(m, [100.0, 133.0], torque=0.0)
    assert res.ops[-1].collective_deg == pytest.approx(c, abs=1e-6)


def test_trim_skips_jumps_of_the_target_function():
    """TN D-1807 point 4 propeller (validation/80_*, beta 58 deg) at the measured V_f, rpm: torque(collective) jumps
    near -29 deg (reversed-flow wrap of alpha); the trim must not return that jump as the zero-torque root."""
    rot = W.Rotor(blades=4, radius=0.25719, chord=0.055565, root_cutout=0.25, twist_deg=-45.0, rpm=1164.0,
                  n_radial=16, n_azimuth=36)
    m = W.WhirlModel(rot, W.Pylon(), 1.0823)
    op = m.operating_point(42.3672, torque=0.0)
    assert abs(op.torque) < 1e-6
    assert op.collective_deg == pytest.approx(60.8367, abs=1e-3)   # run_tnd1807.zero_torque_collective: 60.836710


# ------------------------------------------------------------------ config level
def test_rotor_torque_keys():
    from flaap.launcher.whirl_spec import rotor_spec
    s = rotor_spec("node=1 torque=0")
    assert s["torque"] == 0.0 and s["thrust"] is None and s["collective_deg"] is None
    s = rotor_spec("node=1", vals={"rotor_torque": 0.0})
    assert s["torque"] == 0.0 and s["thrust"] is None
    s = rotor_spec("node=1")
    assert s["thrust"] == 0.0 and s["torque"] is None           # default unchanged: zero thrust
    with pytest.raises(ValueError):
        rotor_spec("node=1 thrust=10 torque=0")


def test_forward_route_torque_trim_and_trim_outputs(tmp_path):
    from flaap.io.results_txt import read_result
    from flaap.launcher import run_config
    cfg = tmp_path / "config_w.txt"
    cfg.write_text("model whirl\nmode forward\nrotor_torque 0\nrotor_n_radial 8\nrotor_n_azimuth 12\n"
                   "velocities 40, 120, 5\nplots true\n", encoding="utf-8")
    run_config(str(cfg), output_dir=str(tmp_path / "out"), verbose=False)
    res = read_result(tmp_path / "out" / "results.txt")
    assert res["status"] == "ok"
    rotor = res["summary"]["rotor"]
    assert abs(rotor["torque"]) < 1e-3
    assert rotor["inflow_status"] == "ok"
    cur = read_result(tmp_path / "out" / "curves_whirl_trim.txt")
    cols = cur["curves"]
    assert "momentum residual [N]" in cols and "through-flow V_n + v_i [m/s]" in cols and "torque [N m]" in cols
    assert np.allclose(np.asarray(cols["torque [N m]"], float), 0.0, atol=1e-3)
    assert np.max(np.abs(np.asarray(cols["momentum residual [N]"], float))) < 1e-3


def test_torque_and_thrust_together_is_an_error(tmp_path):
    from flaap.launcher.main import preflight
    p = tmp_path / "config_w.txt"
    p.write_text("model whirl\nmode forward\nrotor_torque 0\nrotor_thrust 10\n", encoding="utf-8")
    _, vals, rep = preflight(p)
    assert vals["rotor_torque"] == 0.0
    assert "CFG-WHIRL-021" in [d.code for d in rep.sorted()]
