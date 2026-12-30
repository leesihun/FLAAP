"""Whirl route with flapping blades (rotor_flap hinged / gimballed): equations of motion, limits and symmetries.

The blade is the NASA TP-1047 model proprotor (Table I, e/R 0.05): 3 blades, R 0.744 m, blade mass 0.533 kg, static
moment 0.111 kg m and inertia 0.0439 kg m^2 about the flap hinge, hub 0.320 m / 0.277 m ahead of the pitch / yaw axes.
"""
import math

import numpy as np
import pytest

from flaap import whirl as W

RHO = 1.23
E_S = np.array([-1.0, 0.0, 0.0])
E_1 = np.array([0.0, 1.0, 0.0])


def _rotor(**kw):
    d = dict(blades=3, radius=0.744, chord=0.0902, root_cutout=0.16, tip_end=0.94, lift_slope=5.73, cd0=0.0,
             twist_deg=-23.0, rpm=13.3 * 60.0, polar_inertia=0.0, cl_max=50.0, n_radial=12, n_azimuth=36,
             flap="hinged", flap_offset=0.05, blade_mass=0.533, blade_static_moment=0.111, blade_inertia=0.0439,
             delta3_deg=20.0)
    d.update(kw)
    return W.Rotor(**d)


def _pylon(**kw):
    d = dict(pivot_distance=0.320, pivot_distance_2=0.277, stiffness=(600.0, 520.0), inertia=(0.2011, 0.1464),
             damping=0.012, damping_2=0.0255)
    d.update(kw)
    return W.Pylon(**d)


def _model(rotor=None, pylon=None, inflow="none"):
    return W.WhirlModel(rotor or _rotor(), pylon or _pylon(), RHO, inflow=inflow)


def _eig(M, C, K):
    n = M.shape[0]
    A = np.block([[np.zeros((n, n)), np.eye(n)], [-np.linalg.solve(M, K), -np.linalg.solve(M, C)]])
    return np.linalg.eigvals(A)


# ------------------------------------------------------------------ default is the old model
def test_rigid_default_is_two_dof_and_unchanged():
    rot = W.Rotor(blades=4, radius=0.9, chord=0.2, rpm=2500.0, polar_inertia=2.38, mass=8.8)
    m = W.WhirlModel(rot, W.Pylon(), RHO)
    assert m.ndof == 2 and m.dof_labels == ("pitch", "yaw") and not rot.flapping
    assert rot.spin_inertia == rot.polar_inertia and rot.tip_end == 1.0
    M, C, G, K = m.pylon.structural(rot)
    assert M.shape == (2, 2) and np.allclose(G, -G.T)
    res = W.whirl_sweep(m, [20.0, 30.0], thrust=0.0)
    assert res.roots.shape == (2, 2) and res.K_aero.shape == (2, 2, 2)


def test_flap_loads_at_zero_flap_equal_rigid_hub_loads():
    """A flat disc: the flapping-blade element model gives the rigid-blade hub loads (offset hinge, tip end)."""
    rot = _rotor(lift_slope=6.0, cd0=0.01)
    air = np.array([40.0, 0.0, 0.0])
    om = np.array([0.0, 0.3, 0.1])
    vh = np.array([0.0, 0.05, 0.02])
    F0, M0 = W.hub_loads(rot, 0.3, RHO, E_S, E_1, air, vh, om)
    F1, M1, (Qa, Qb, Q0) = W.hub_loads_flap(rot, 0.3, RHO, E_S, E_1, air, vh, om)
    assert np.allclose(F0, F1, rtol=1e-12, atol=1e-12) and np.allclose(M0, M1, rtol=1e-12, atol=1e-12)
    assert Q0 != 0.0                                                # flap moment of the thrust (coning)
    # axisymmetric axial flow: no cyclic flap moment
    _, _, (Qa, Qb, Q0) = W.hub_loads_flap(rot, 0.3, RHO, E_S, E_1, air, np.zeros(3), np.zeros(3))
    assert abs(Qa) < 1e-9 and abs(Qb) < 1e-9 and Q0 != 0.0


# ------------------------------------------------------------------ (a) stiff hinge = rigid rotor
def test_huge_hinge_spring_reproduces_rigid_blades():
    """k -> infinity: the pylon block of the aerodynamic matrices is that of the rigid rotor, and the pylon roots
    converge to those of the rigid model with the same total inertia and spin inertia."""
    flap = _model(_rotor(flap_spring=1.0e7), _pylon())
    rigid_rot = W.Rotor(blades=3, radius=0.744, chord=0.0902, root_cutout=0.16, tip_end=0.94, lift_slope=5.73,
                        cd0=0.0, twist_deg=-23.0, rpm=13.3 * 60.0, cl_max=50.0, n_radial=12, n_azimuth=36,
                        polar_inertia=flap.rotor.spin_inertia)
    Itot = flap.pylon.total_inertia(flap.rotor)
    rigid = W.WhirlModel(rigid_rot, _pylon(inertia=tuple(Itot)), RHO, inflow="none")
    V = 30.0
    opf = flap.operating_point(V, torque=0.0)
    opr = rigid.operating_point(V, torque=0.0)
    assert opf.collective == pytest.approx(opr.collective, rel=1e-12)
    Kf, Cf, _ = flap.derivatives(opf)
    Kr, Cr, _ = rigid.derivatives(opr)
    assert np.allclose(Kf[:2, :2], Kr, rtol=1e-9, atol=1e-9) and np.allclose(Cf[:2, :2], Cr, rtol=1e-9, atol=1e-9)
    Mf, Cf_, Kf_, _ = flap.matrices(opf)
    Mr, Cr_, Kr_, _ = rigid.matrices(opr)
    lf = _eig(Mf, Cf_, Kf_)
    lr = _eig(Mr, Cr_, Kr_)
    lf = lf[np.abs(lf) < 1000.0]                                # the pylon roots (the stiff flap roots are > 1e3 rad/s)
    assert lf.size == lr.size == 4
    for r in lr:
        assert np.min(np.abs(lf - r)) < 2e-4 * abs(r)


# ------------------------------------------------------------------ (b) in-vacuum flap frequency
@pytest.mark.parametrize("e_over_r", [0.0, 0.05, 0.13])
def test_rotating_flap_frequency_in_vacuum(e_over_r):
    """Locked pylon, no aerodynamics: collective flap at nu Omega and the cyclic modes at (nu -+ 1) Omega with
    nu = sqrt(1 + e S_b / I_b) (+ k / (I_b Omega^2) with a hinge spring)."""
    for k in (0.0, 3.0):
        rot = _rotor(flap_offset=e_over_r, flap_spring=k, root_cutout=0.2)
        m = _model(rot, _pylon(stiffness=(1e10, 1e10), damping=0.0, damping_2=0.0))
        M, C, K = m.flap_structural()
        lam = _eig(M, C, K)
        f = np.sort(np.abs(lam.imag[lam.imag > 0])) / rot.omega
        e = e_over_r * 0.744
        nu = math.sqrt(1.0 + e * 0.111 / 0.0439 + k / (0.0439 * rot.omega ** 2))
        assert nu == pytest.approx(rot.rotating_flap_frequency / rot.omega, rel=1e-12)
        expect = sorted(x for x in (abs(nu - 1.0), nu, nu + 1.0) if x > 1e-6)   # nu = 1: the (nu-1) mode is a rigid zero
        assert len(f) >= len(expect)
        for fi, xi in zip(f[:len(expect)], expect):
            assert fi == pytest.approx(xi, rel=1e-6)
        assert np.max(np.abs(lam.real)) < 1e-6 * np.max(np.abs(lam))     # undamped: purely imaginary


def test_cyclic_and_collective_flap_frequencies_of_a_gimbal():
    """Gimballed disc (e = 0) with a hub spring K_H: cyclic frequencies (nu -+ 1) Omega, nu^2 = 1 + 2 K_H/(N I_b Omega^2)."""
    rot = _rotor(flap="gimballed", flap_offset=0.0, flap_spring=40.0, root_cutout=0.16)
    m = _model(rot, _pylon(stiffness=(1e10, 1e10), damping=0.0, damping_2=0.0))
    assert m.ndof == 4
    M, C, K = m.flap_structural()
    lam = _eig(M, C, K)
    f = np.sort(np.abs(lam.imag[lam.imag > 0])) / rot.omega
    nu = math.sqrt(1.0 + 2 * 40.0 / (3 * 0.0439 * rot.omega ** 2))
    assert f[0] == pytest.approx(nu - 1.0, rel=1e-6) and f[1] == pytest.approx(nu + 1.0, rel=1e-6)


# ------------------------------------------------------------------ (c) energy and symmetry
def test_vacuum_matrices_are_conservative():
    """M symmetric positive definite, C skew (gyroscopic / Coriolis), K symmetric: the energy
    T + V = (q'.M q' + q.K q) / 2 is conserved; eigenvalues are on the imaginary axis."""
    m = _model(_rotor(flap_spring=2.0), _pylon(damping=0.0, damping_2=0.0))
    M, C, K = m.flap_structural()
    assert np.allclose(M, M.T) and np.all(np.linalg.eigvalsh(M) > 0)
    assert np.allclose(C, -C.T, atol=1e-12) and np.allclose(K, K.T)
    lam = _eig(M, C, K)
    assert np.max(np.abs(lam.real)) < 1e-8 * np.max(np.abs(lam))


def test_structural_matrices_match_the_published_hinged_blade_equations():
    """NASA TP-1047 Appendix B (eq. B2, B4, B6, B7) in vacuum, built independently from I1, I2, I3, M, e S, Ip, Iy:
    the matrices of the model agree entry by entry (damping-free)."""
    rot, py = _rotor(), _pylon(damping=0.0, damping_2=0.0)
    m = _model(rot, py)
    N, e, Om = 3, rot.hinge_offset, rot.omega
    Ib, Sb, mb = 0.0439, 0.111, 0.533
    I1 = 0.5 * N * (Ib + 2 * e * Sb + e * e * mb)            # N/2 int m r^2
    I2 = 0.5 * N * (Ib + e * Sb)                             # N/2 int m r (r - e)
    I3 = 0.5 * N * Ib
    eS = 0.5 * N * e * Sb
    Mb = N * mb
    h1, h2 = 0.320, 0.277
    A = np.array([[I1 + Mb * h1 ** 2 + 0.2011, 0, I2, 0], [0, I1 + Mb * h2 ** 2 + 0.1464, 0, I2],
                  [I2, 0, I3, 0], [0, I2, 0, I3]])
    D = np.array([[0, -2 * I1, 0, -2 * I2], [2 * I1, 0, 2 * I2, 0], [0, -2 * I2, 0, -2 * I3], [2 * I2, 0, 2 * I3, 0]])
    Ebar = np.diag([0, 0, eS, eS])
    M, C, K = m.flap_structural()
    n = 4
    assert np.allclose(M[:n, :n], A, rtol=1e-12)
    assert np.allclose(C[:n, :n], Om * D, rtol=1e-12, atol=1e-12)
    K_exp = np.diag([600.0, 520.0, 0, 0]) + Om ** 2 * Ebar
    assert np.allclose(K[:n, :n], K_exp, rtol=1e-12)


def _rot2(alpha):
    c, s = math.cos(alpha), math.sin(alpha)
    r = np.array([[c, s], [-s, c]])
    return r


@pytest.mark.parametrize("inflow", ["none", "momentum"])
def test_isotropic_rotor_is_invariant_under_rotation_about_the_shaft(inflow):
    """Axial flow, equal pylon axes: tilting the shaft / the disc about a rotated axis gives the rotated loads, so
    every matrix of the (q1, q2, flap_a, flap_b) block commutes with the rotation of both tilt pairs."""
    py = _pylon(pivot_distance_2=None, stiffness=(550.0, 550.0), inertia=(0.2, 0.2), damping_2=None)
    m = _model(_rotor(delta3_deg=25.0, cd0=0.01 if inflow == "momentum" else 0.0), py, inflow=inflow)
    op = m.operating_point(35.0, torque=0.0)
    M, C, K, (Ka, Ca, _) = m.matrices(op)
    n = 4
    for alpha in (math.pi / 2, 0.7):
        R = np.zeros((n, n))
        R[:2, :2] = _rot2(alpha)
        R[2:, 2:] = _rot2(alpha)
        for X in (M[:n, :n], C[:n, :n], K[:n, :n], Ka[:n, :n], Ca[:n, :n]):
            scale = np.max(np.abs(X)) + 1e-30
            assert np.max(np.abs(R @ X - X @ R)) < 1e-6 * scale
    # the collective flap mode does not couple to the tilt DOFs in axial flow
    assert np.max(np.abs(Ka[4, :4])) < 1e-6 * np.max(np.abs(Ka)) and np.max(np.abs(Ka[:4, 4])) < 1e-6 * np.max(np.abs(Ka))


def test_whirl_sense_of_isotropic_modes_is_circular():
    py = _pylon(pivot_distance_2=None, stiffness=(550.0, 550.0), inertia=(0.2, 0.2), damping_2=None)
    m = _model(_rotor(), py)
    res = W.whirl_sweep(m, np.linspace(5.0, 30.0, 6), torque=0.0)
    assert res.whirl.shape == (6, 5)
    big = np.abs(res.whirl[:, :4])
    assert np.all((np.abs(big - 1.0) < 1e-6) | (big < 1e-6))      # circular forward / backward (or no tilt)
    assert np.any(res.whirl[:, :4] > 0.99) and np.any(res.whirl[:, :4] < -0.99)


def test_rotor_sense_reversal_mirrors_the_whirl():
    """rpm -> -rpm swaps forward and backward whirl and leaves the eigenvalue set unchanged for an isotropic rotor."""
    py = _pylon(pivot_distance_2=None, stiffness=(550.0, 550.0), inertia=(0.2, 0.2), damping_2=None)
    lam = []
    for sgn in (1.0, -1.0):
        m = _model(_rotor(rpm=sgn * 13.3 * 60.0), py)
        op = m.operating_point(35.0, torque=0.0)
        M, C, K, _ = m.matrices(op)
        lam.append(np.sort_complex(np.round(_eig(M, C, K), 6)))
    assert np.allclose(lam[0], lam[1], atol=1e-4)


# ------------------------------------------------------------------ the published test (TP-1047)
def test_tp1047_run40_point26_flutter_speed_and_whirl():
    """Run 40 point 26 (e/R 0.05, delta3 20 deg, n 13.3 Hz): test V_F / (Omega R) 0.78, omega_F / Omega 0.42, forward
    whirl; the report's theories give 0.76 / 0.44 and 0.75 / 0.45.  FLAAP (flapping blades, strip theory of the
    report's inputs, windmilling trim) must be in the same range."""
    rot = _rotor(rpm=13.3 * 60.0)
    py = _pylon(stiffness=(1.0, 1.0))
    m = _model(rot, py)
    Mt = m.pylon.total_inertia(rot)
    m.pylon.stiffness = ((0.444 * rot.omega) ** 2 * Mt[0], (0.462 * rot.omega) ** 2 * Mt[1])
    OR = rot.tip_speed
    V = np.linspace(0.4 * OR, 1.0 * OR, 61)
    res = W.whirl_sweep(m, V, torque=0.0)
    pts = [p for p in res.flutter.points if p.kind == "flutter" and np.isfinite(p.velocity)]
    assert pts
    p = min(pts, key=lambda p: p.velocity)
    assert abs(p.velocity / OR / 0.78 - 1.0) < 0.12
    assert abs(p.freq_hz / 13.3 / 0.42 - 1.0) < 0.2
    assert res.direction(p.branch, p.velocity) == "forward"


# ------------------------------------------------------------------ route / spec
def test_flap_config_checks(tmp_path):
    from flaap.launcher.main import preflight
    base = "model whirl\nmode forward\nrotor_torque 0\n"
    p = tmp_path / "config_a.txt"
    p.write_text(base + "rotor_flap hinged\n", encoding="utf-8")
    _, vals, rep = preflight(p)
    codes = [d.code for d in rep.sorted()]
    assert "CFG-WHIRL-032" in codes and "CFG-WHIRL-038" in codes          # no blade data, default polar inertia
    p.write_text(base + "rotor_flap hinged\nrotor_blade_mass 0.5\nrotor_blade_inertia 0.04\n"
                 "rotor_blade_static_moment 0.5\nrotor_polar_inertia 0\n", encoding="utf-8")
    _, vals, rep = preflight(p)
    assert "CFG-WHIRL-033" in [d.code for d in rep.sorted()]              # S^2 > m I
    p.write_text(base + "rotor_flap hinged\nrotor_blade_mass 0.5\nrotor_blade_inertia 0.04\n"
                 "rotor_blade_static_moment 0.1\nrotor_polar_inertia 0\nrotor_flap_offset 0.3\n", encoding="utf-8")
    _, vals, rep = preflight(p)
    assert "CFG-WHIRL-034" in [d.code for d in rep.sorted()]              # hinge outboard of the lifting blade start


def test_flap_route_runs_and_writes_five_branches(tmp_path):
    from flaap.io.results_txt import read_result
    from flaap.launcher import run_config
    cfg = tmp_path / "config_flap.txt"
    cfg.write_text("""model whirl
mode forward
rotor_blades 3
rotor_radius 0.744
rotor_chord 0.0902
rotor_root_cutout 0.16
rotor_tip_end 0.94
rotor_lift_slope 5.73
rotor_cd0 0
rotor_cl_max 50
rotor_twist_deg -23
rotor_rpm 798
rotor_polar_inertia 0
rotor_inflow none
rotor_torque 0
rotor_flap hinged
rotor_flap_offset 0.05
rotor_blade_mass 0.533
rotor_blade_static_moment 0.111
rotor_blade_inertia 0.0439
rotor_delta3_deg 20
pivot_distance 0.320
pivot_distance_yaw 0.277
pylon_pitch_stiffness 600
pylon_yaw_stiffness 520
pylon_pitch_inertia 0.2011
pylon_yaw_inertia 0.1464
pylon_damping 0.012
pylon_yaw_damping 0.0255
density 1.23
velocities 20, 70, 11
plots false
output_dir out
""", encoding="utf-8")
    run_config(cfg)
    res = read_result(tmp_path / "out" / "results.txt")
    assert res["status"] == "ok"
    assert res["summary"]["flap"]["dof"] == ["pitch", "yaw", "flap_a", "flap_b", "flap_0"]
    fl = read_result(tmp_path / "out" / "flutter_whirl.txt")
    assert len(fl["names"]) == 5 if "names" in fl else True
