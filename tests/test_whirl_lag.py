"""Coupled proprotor model (flaap.whirl_coupled): blade lag, rotor-speed DOF, wing-mode mount, twist table.

Consistency checks (code-internal, not validation): the numeric Lagrangian reproduces the analytic flap matrices of
flaap.whirl and the rigid-rotor gyroscopic matrix, the vacuum lag frequencies are the textbook nu_zeta (rotating) and
|1 -+ nu_zeta| Omega (fixed frame), the wing-mount mass matrix is the hand sum, and the route runs the example.
Validation against NASA TN D-7677: validation/82_whirl_tiltrotor_wing_tnd7677.
"""
from pathlib import Path

import math

import numpy as np
import pytest

from flaap import whirl as W
from flaap import whirl_coupled as WC

ROOT = Path(__file__).resolve().parents[1]
RHO = 1.23


def _rotor(**kw):
    d = dict(blades=3, radius=0.744, chord=0.0902, root_cutout=0.16, tip_end=0.94, lift_slope=5.73, cd0=0.0,
             twist_deg=-23.0, rpm=13.3 * 60.0, polar_inertia=0.0, cl_max=50.0, n_radial=12, n_azimuth=36,
             flap="hinged", flap_offset=0.05, blade_mass=0.533, blade_static_moment=0.111, blade_inertia=0.0439,
             delta3_deg=20.0, flap_spring=3.0, flap_damping=0.02)
    d.update(kw)
    return W.Rotor(**d)


def _pylon(**kw):
    d = dict(pivot_distance=0.320, pivot_distance_2=0.277, stiffness=(600.0, 520.0), inertia=(0.2011, 0.1464),
             damping=0.012, damping_2=0.0255)
    d.update(kw)
    return W.Pylon(**d)


def _rel(a, b):
    return float(np.max(np.abs(a - b)) / max(np.max(np.abs(a)), 1e-300))


# ------------------------------------------------------------------ numeric Lagrangian = analytic flap matrices
@pytest.mark.parametrize("kw", [{}, {"flap": "gimballed", "flap_offset": 0.0}, {"polar_inertia": 0.05, "mass": 1.2}])
def test_numeric_lagrangian_reproduces_the_flap_matrices(kw):
    rot, py = _rotor(**kw), _pylon()
    old = W.WhirlModel(rot, py, RHO, inflow="none")
    new = WC.CoupledWhirlModel(rot, py, RHO, inflow="none")
    assert new.dof_labels == old.dof_labels
    for a, b in zip(old.flap_structural(), new.structural()):
        assert _rel(a, b) < 1e-6
    assert np.max(np.abs(new.inertial_matrices()[3])) < 1e-6        # no steady inertia force at x = 0


def test_aero_generalised_forces_match_the_flap_model_at_windmill():
    """Virtual work of the blade-element loads = the hub / flap loads of flaap.whirl (torque 0: no follower term)."""
    rot, py = _rotor(), _pylon()
    old = W.WhirlModel(rot, py, RHO, inflow="none")
    new = WC.CoupledWhirlModel(rot, py, RHO, inflow="none")
    op = old.operating_point(30.0, torque=0.0)
    Ka, Ca, _ = old.derivatives(op)
    Kb, Cb, _ = new.derivatives(op)
    assert _rel(Ka, Kb) < 1e-5 and _rel(Ca, Cb) < 1e-5


def test_rigid_rotor_gyroscopic_matrix():
    rot = W.Rotor(blades=4, radius=0.9, chord=0.2, rpm=2500.0, polar_inertia=2.38, mass=8.8)
    py = W.Pylon()
    M, Cs, G, K = py.structural(rot)
    Mn, Cn, Kn = WC.CoupledWhirlModel(rot, py, 1.225).structural()
    assert _rel(M, Mn) < 1e-8 and _rel(Cs + G, Cn) < 1e-8 and np.max(np.abs(K - Kn)) < 1e-3 * np.max(K)


def test_twist_table_equal_to_the_linear_twist_gives_the_same_loads():
    lin = _rotor(twist_deg=-23.0)
    tab = _rotor(twist_deg=0.0, twist_table=((0.0, 17.25), (1.0, -5.75)))       # -23 (r/R - 0.75)
    r = np.linspace(0.1, 0.7, 5)
    assert np.allclose(lin.twist(r), tab.twist(r), atol=1e-14)
    a = W.WhirlModel(lin, _pylon(), RHO, inflow="none").operating_point(30.0, torque=0.0)
    b = W.WhirlModel(tab, _pylon(), RHO, inflow="none").operating_point(30.0, torque=0.0)
    assert abs(a.collective_deg - b.collective_deg) < 1e-9


# ------------------------------------------------------------------ lag
@pytest.mark.parametrize("nu", [0.7, 1.4])
def test_lag_vacuum_frequencies(nu):
    """Blades stiff in flap on a rigid support: rotating nu_zeta, fixed frame |1 - nu| and 1 + nu per rev."""
    rot = _rotor(flap_spring=1e6, delta3_deg=0.0, flap_damping=0.0)
    lag = WC.LagBlade(mode="hinged", offset=0.10, frequency=nu)
    py = W.Pylon(pivot_distance=0.32, stiffness=(1e9, 1e9), inertia=(0.2, 0.15), damping=0.0)
    m = WC.CoupledWhirlModel(rot, py, RHO, inflow="none", lag=lag)
    assert m.rotating_lag_frequency() == pytest.approx(nu, rel=1e-12)
    lam, _ = m.eigen(*m.structural())
    f = np.abs(lam.imag) / rot.omega
    for target in (abs(1.0 - nu), nu, 1.0 + nu):
        assert np.min(np.abs(f - target)) < 2e-3 * max(target, 1.0), (target, np.sort(f))


def test_lag_frequency_table_is_interpolated_in_the_inflow_ratio():
    rot = _rotor(flap_spring=1e6, delta3_deg=0.0)
    lag = WC.LagBlade(mode="hinged", offset=0.10, frequency_table=((0.2, 1.6), (1.0, 1.2)))
    m = WC.CoupledWhirlModel(rot, _pylon(), RHO, inflow="none", lag=lag)
    vt = rot.tip_speed
    assert m.rotating_lag_frequency(0.6 * vt) == pytest.approx(1.4, rel=1e-12)
    assert m.rotating_lag_frequency(2.0 * vt) == pytest.approx(1.2, rel=1e-12)


def test_lag_needs_flapping_blades_and_an_outboard_hinge():
    with pytest.raises(ValueError):
        WC.CoupledWhirlModel(_rotor(flap="rigid"), _pylon(), RHO, lag=WC.LagBlade(mode="hinged"))
    with pytest.raises(ValueError):
        WC.CoupledWhirlModel(_rotor(flap_offset=0.1), _pylon(), RHO, lag=WC.LagBlade(mode="hinged", offset=0.05))


# ------------------------------------------------------------------ rotor speed
def test_drive_train_frequency_of_a_rigid_rotor():
    rot = W.Rotor(blades=3, radius=0.9, chord=0.2, rpm=2500.0, polar_inertia=2.0, mass=8.0)
    py = W.Pylon(stiffness=(1e9, 1e9))
    k = 5.0e4
    m = WC.CoupledWhirlModel(rot, py, 1.225, speed=WC.RotorSpeed("drivetrain", stiffness=k))
    lam, vec = m.eigen(*m.structural())
    i = m.index("rotor_speed")
    j = int(np.argmax(np.abs(vec[i]) / np.max(np.abs(vec), axis=0)))
    assert abs(lam[j].imag) == pytest.approx(math.sqrt(k / 2.0), rel=1e-6)


def test_free_rotor_speed_of_a_windmilling_rotor_is_a_damped_real_root():
    """Free-wheeling hub: the rotor azimuth has no stiffness; in the air the speed perturbation decays (real root)."""
    rot = _rotor(polar_inertia=0.01)
    m = WC.CoupledWhirlModel(rot, _pylon(), RHO, inflow="none", speed=WC.RotorSpeed("free"))
    assert m.cyclic_dofs == [m.index("rotor_speed")]
    M, C, K = m.structural()
    assert np.all(K[:, m.index("rotor_speed")] == 0.0)
    op = m.operating_point(30.0, torque=0.0)
    lam, vec = m.eigen(*m.matrices(op)[:3])
    i = m.index("rotor_speed")
    j = int(np.argmax(np.abs(vec[i]) / np.max(np.abs(vec), axis=0)))
    assert abs(lam[j].imag) < 1e-6 * abs(lam[j].real) and lam[j].real < 0


# ------------------------------------------------------------------ wing mount
def test_wing_mount_mass_matrix_is_the_hand_sum():
    rot = W.Rotor(blades=3, radius=1.5, chord=0.2, rpm=600.0, polar_inertia=40.0, mass=60.0)
    L = 1.2
    py = W.Pylon(orientation="forward", pivot_distance=L)
    modes = [WC.WingMode("q1", 500.0, 4e6, translation=(0.0, 0.0, 4.0), rotation=(1.5, 0.0, 0.0)),
             WC.WingMode("q2", 600.0, 9e6, translation=(4.0, 0.0, 0.0), rotation=(0.0, 0.0, -1.5)),
             WC.WingMode("p", 3.0, 1e6, rotation=(0.0, 1.0, 0.0))]
    cg, Ipy, mP = np.array([-0.2, 0.0, 0.05]), np.diag([10.0, 120.0, 110.0]), 300.0
    wing = WC.WingMount(modes, pylon_mass=mP, pylon_cg=tuple(cg), pylon_inertia=tuple(np.diag(Ipy)))
    m = WC.CoupledWhirlModel(rot, py, 1.225, wing=wing)
    M = m.structural()[0]
    e_s = py.e_s
    Irot = rot.polar_inertia * np.outer(e_s, e_s) + 0.5 * rot.polar_inertia * (np.eye(3) - np.outer(e_s, e_s))
    H = np.zeros((3, 3))
    for j, a in enumerate(modes):
        for k, b in enumerate(modes):
            ua, ub, ta, tb = (np.asarray(x, float) for x in (a.translation, b.translation, a.rotation, b.rotation))
            ha, hb = ua + np.cross(ta, L * e_s), ub + np.cross(tb, L * e_s)
            H[j, k] = (a.mass if j == k else 0.0) + mP * (ua @ ub + ua @ np.cross(tb, cg) + ub @ np.cross(ta, cg)) \
                + ta @ Ipy @ tb + rot.mass * ha @ hb + ta @ Irot @ tb
    assert _rel(H, M) < 1e-6


def test_wing_strip_lift_on_a_heave_mode():
    """Quasi-steady strip theory: the heave rate h' of a mode gives the lift damping rho V c C_La / 2 int f^2 dy."""
    rot = W.Rotor(blades=3, radius=1.5, chord=0.2, rpm=600.0, polar_inertia=40.0, mass=60.0)
    py = W.Pylon(orientation="forward", pivot_distance=1.0)
    span, chord, cla = 5.0, 1.5, 4.8
    wing = WC.WingMount([WC.WingMode("q1", 500.0, 4e6, translation=(0.0, 0.0, 1.0))], span=span, chord=chord,
                        lift_slope=cla, n_span=16)
    m = WC.CoupledWhirlModel(rot, py, 1.225, wing=wing)
    V, h = 60.0, 1e-4
    c = -(m.wing_loads(V, [0.0], [h]) - m.wing_loads(V, [0.0], [-h]))[0] / (2 * h)
    assert c == pytest.approx(0.5 * 1.225 * V * chord * cla * span / 5.0, rel=1e-6)          # int (y/s)^4 dy = s / 5


# ------------------------------------------------------------------ launcher
def _diags(text):
    from flaap.launcher import parse_text, resolve
    _, rep = resolve(parse_text(text))
    return [(d.code, d.severity.name, d.field) for d in rep.diagnostics]


BASE = ("model whirl\nmode forward\nrotor_polar_inertia 0\nrotor_flap gimballed\nrotor_blade_mass 60\n"
        "rotor_blade_static_moment 65\nrotor_blade_inertia 142\nrotor_flap_spring 17000\n")


def test_rules_of_the_coupled_keys():
    d = _diags("model whirl\nmode forward\nrotor_lag hinged\n")
    assert ("CFG-WHIRL-043", "ERROR", "rotor_lag") in d
    d = _diags(BASE + "support wing_modes\n")
    assert ("CFG-WHIRL-049", "ERROR", "wing_mode1") in d
    d = _diags(BASE + "support wing_modes\nwing_mode1 name=q1 mass=800 translation=0,0,5\n")
    assert any(c == "CFG-WHIRL-049" and f == "wing_mode1" for c, _, f in d)              # no stiffness
    d = _diags(BASE + "rotor_speed_dof drivetrain\n")
    assert ("CFG-WHIRL-047", "ERROR", "rotor_drive_stiffness") in d
    d = _diags(BASE + "rotor_lag_frequency 1.4\n")
    assert ("CFG-WHIRL-042", "WARNING", "rotor_lag_frequency") in d
    d = _diags("model whirl\nmode upward\nsupport wing_modes\n")
    assert any(c in ("CFG-WHIRL-048", "CFG-KEY-003") and f == "support" for c, _, f in d)
    ok = _diags(BASE + "rotor_lag hinged\nrotor_lag_frequency 1.4\nrotor_speed_dof free\nrotor_torque 0\n")
    assert not [x for x in ok if x[1] == "ERROR"]


def test_route_runs_the_wing_mount_example(tmp_path):
    from flaap.io.results_txt import read_result
    from flaap.launcher import run_config
    cfg = ROOT / "configs/whirl/ex7/config_whirl_wing_proprotor.txt"
    text = cfg.read_text(encoding="utf-8")
    text = "\n".join(x for x in text.splitlines() if not x.startswith(("output_dir", "velocities")))
    p = tmp_path / "config_ex7.txt"
    p.write_text(text + "\nvelocities 20, 100, 5\nplots false\n", encoding="utf-8")
    run_config(p, output_dir=tmp_path / "o", verbose=False)
    s = read_result(tmp_path / "o" / "results.txt")["summary"]
    assert s["coupled"]["dof"] == ["wing_beamwise", "wing_chordwise", "wing_torsion", "flap_a", "flap_b", "lag_a", "lag_b", "lag_0", "rotor_speed"]
    assert s["coupled"]["lag_frequency_per_rev"][0] == pytest.approx(1.4)
    assert (tmp_path / "o" / "flutter_whirl.txt").exists()
