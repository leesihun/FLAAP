"""Whirl rotor-speed sweep (rpm_range in modes upward / forward), in_vacuo, the lag damping basis and the branch names.

Ground resonance in vacuo of the NASA CP-10007 tantalum-rod rotor on a pitch / roll gimbal (validation/84): the sweep
over |rpm| must give the roots and the onset of the same model solved rpm by rpm (consistency checks, code-internal;
the comparison with the test is validation case 84).
"""
import math

import numpy as np
import pytest

from flaap.io.results_txt import read_result
from flaap.launcher import parse_text, resolve, run_config
from flaap.launcher.whirl_routes import build_model

CASE = """model whirl
mode upward
rotor_blades 3
rotor_radius 0.3801
rotor_chord 0.0126
rotor_polar_inertia 0
rotor_flap hinged
rotor_flap_offset 0.22386
rotor_blade_mass 0.71214
rotor_blade_static_moment 0.094855
rotor_blade_inertia 0.017520
rotor_flap_spring 6.2666
rotor_lag hinged
rotor_lag_offset 0.22386
rotor_lag_spring 28.243
rotor_lag_damping 0.00185
rotor_lag_damping_basis nonrotating
pivot_distance 0.241
pylon_pitch_stiffness 167.218
pylon_roll_stiffness 95.924
pylon_pitch_inertia 0.50041
pylon_roll_inertia 0.17646
pylon_damping 0.03
in_vacuo true
"""


def _diags(text):
    _, rep = resolve(parse_text(text))
    return [(d.code, d.severity.name, d.field) for d in rep.diagnostics]


def _vals(extra="", rpm=875.0):
    vals, rep = resolve(parse_text(CASE + extra))
    assert not rep.has_errors()
    return dict(vals, rotor_rpm=rpm)


def _roots(rpm):
    m = build_model(_vals(rpm=rpm))[0]
    lam, _ = m.eigen(*m.matrices(None, False)[:3])
    return lam


@pytest.fixture(scope="module")
def sweep(tmp_path_factory):
    d = tmp_path_factory.mktemp("rpm")
    p = d / "config_rpm.txt"
    p.write_text(CASE + "rpm_range 850, 950, 6\n", encoding="utf-8")
    run_config(p, output_dir=d / "o", verbose=False)
    return d / "o"


def test_rpm_sweep_files_and_summary(sweep):
    s = read_result(sweep / "results.txt")["summary"]
    w = s["whirl_rpm"]
    assert w["kind"] == "flutter" and w["velocity"] == 0.0 and w["in_vacuo"] is True
    assert w["name"] == "regressing lag"                       # the mode at the onset, named by its DOF shares
    for f in ("curves_whirl_rpm.txt", "curves_whirl_rpm_freq.txt", "curves_whirl_rpm_g.txt",
              "figures/flutter_whirl_rpm.png"):
        assert (sweep / f).exists(), f
    assert not (sweep / "flutter_whirl.txt").exists()          # its V column would be a speed in m/s
    assert "flutter_whirl" not in s and "rotor" not in s       # in vacuo: no rotor state


def test_rpm_sweep_roots_equal_the_single_point_solution(sweep):
    d = read_result(sweep / "curves_whirl_rpm_freq.txt")
    sg = read_result(sweep / "curves_whirl_rpm.txt")
    x = np.array(d["x"])
    assert x[0] == 850 and x[-1] == 950 and len(x) == 6
    for i, rpm in enumerate(x):
        lam = _roots(rpm)
        for name in d["curves"]:
            f, sig = d["curves"][name][i], sg["curves"][name][i]
            assert np.min(np.abs(lam - complex(sig, 2 * math.pi * f))) < 1e-5 * max(1.0, abs(lam).max()), (name, rpm)


def test_onset_rpm_equals_bisection_of_the_largest_decay_rate(sweep):
    w = read_result(sweep / "results.txt")["summary"]["whirl_rpm"]
    lo, hi = 850.0, 1000.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        lo, hi = (lo, mid) if _roots(mid).real.max() > 1e-6 else (mid, hi)
    assert w["rpm"] == pytest.approx(0.5 * (lo + hi), abs=1e-3)
    assert 899.0 < w["rpm"] < 902.0
    assert abs(w["rpm_grid"] - w["rpm"]) < 5.0                  # the g = 0 crossing interpolated on a 20 rpm grid


def test_branch_names_follow_the_dominant_dof(sweep):
    names = read_result(sweep / "results.txt")["summary"]["whirl_rpm"]["names"]
    assert {"regressing lag", "body pitch", "advancing flap", "advancing lag", "flap collective",
            "lag collective"} <= set(names)
    assert not any("(" in n or n in ("roll", "pitch", "flap_a", "lag_a") for n in names)
    # the sense of rotation does not change a name (a mirror image)
    vals = _vals(rpm=-875.0)
    m = build_model(vals)[0]
    M, C, K, _ = m.matrices(None, False)
    lam, vec = m.eigen(M, C, K)
    neg = sorted(m.mode_name(M, vec[:, i], lam[i]) for i in range(len(lam)) if lam[i].imag < 6 * 2 * math.pi)
    m2 = build_model(_vals(rpm=875.0))[0]
    M, C, K, _ = m2.matrices(None, False)
    lam, vec = m2.eigen(M, C, K)
    pos = sorted(m2.mode_name(M, vec[:, i], lam[i]) for i in range(len(lam)) if lam[i].imag < 6 * 2 * math.pi)
    assert neg == pos and "regressing lag" in pos


def test_in_vacuo_equals_a_vanishing_density(tmp_path):
    """in_vacuo true = the old workaround (density 1e-9, rotor_lift_slope 1e-6) to round-off, without CFG-FLIGHT-001."""
    old = CASE.replace("in_vacuo true\n", "density 1e-9\nrotor_lift_slope 1e-6\nrotor_root_cutout 0.3624\n"
                       "rotor_inflow none\ncollective_deg 0\nvelocities 0, 0.01, 2\n")
    new = CASE + "velocities 0, 0.01, 2\n"
    assert any(c == "CFG-FLIGHT-001" for c, _, _ in _diags(old))
    assert not [d for d in _diags(new) if d[1] in ("WARNING", "ERROR")]
    res = []
    for k, text in enumerate((old, new)):
        p = tmp_path / f"config_{k}.txt"
        p.write_text(text + "plots false\n", encoding="utf-8")
        run_config(p, output_dir=tmp_path / f"o{k}", verbose=False)
        res.append(read_result(tmp_path / f"o{k}" / "flutter_whirl.txt"))
    a, b = res
    assert a["names"] == b["names"]
    assert np.max(np.abs(np.array(a["freq"], float) - np.array(b["freq"], float))) < 1e-6
    assert np.max(np.abs(np.array(a["g"], float) - np.array(b["g"], float))) < 1e-9


def test_aero_keys_are_not_read_in_vacuo():
    d = _diags(CASE + "rotor_lift_slope 5\ndensity 1.2\n")
    assert [x for x in d if x[0] == "CFG-KEY-003" and x[2] in ("rotor_lift_slope", "density")]
    from flaap.launcher import words_spec
    assert words_spec.shown_when("rotor_lift_slope", "whirl") == {"in_vacuo": [False]}


def test_nonrotating_lag_damping_is_a_constant_damper():
    from flaap import whirl_coupled as WC
    cs = {}
    for basis in ("rotating", "nonrotating"):
        for rpm in (400.0, 800.0):
            v = dict(_vals(rpm=rpm), rotor_lag_damping_basis=basis)
            m = build_model(v)[0]
            _, C, _ = m.structural()
            cs[basis, rpm] = C[m.index("lag_0"), m.index("lag_0")]
    assert cs["nonrotating", 400.0] == pytest.approx(cs["nonrotating", 800.0], rel=1e-9)
    assert cs["rotating", 400.0] != pytest.approx(cs["rotating", 800.0], rel=1e-3)
    m = build_model(_vals(rpm=400.0))[0]
    e, S, I = m.lag_section()
    assert cs["nonrotating", 400.0] > 0


@pytest.mark.parametrize("rr", ["250, 100", "0, 900, 5", "250, 900", "250, 900, 1", "250, 900, 3.5"])
def test_rpm_range_is_checked(rr):
    assert ("CFG-WHIRL-014", "ERROR", "rpm_range") in _diags(CASE + f"rpm_range {rr}\n") or \
        any(c == "CFG-WHIRL-014" for c, _, _ in _diags(CASE + f"rpm_range {rr}\n"))


def test_rpm_range_forward_rigid_pylon(tmp_path):
    """rpm_range on the non-coupled rigid-blade model (modes forward): runs, tracks two branches."""
    p = tmp_path / "config_fw.txt"
    p.write_text("model whirl\nmode forward\nrotor_rpm 1000\nrotor_polar_inertia 5\nvelocity 60\nrpm_range 300, 1500, 7\n"
                 "plots false\n", encoding="utf-8")
    run_config(p, output_dir=tmp_path / "o", verbose=False)
    r = read_result(tmp_path / "o" / "curves_whirl_rpm_freq.txt")
    assert len(r["x"]) == 7 and r["meta"]["velocity"] == 60.0
    s = read_result(tmp_path / "o" / "results.txt")["summary"]["whirl_rpm"]
    assert s["velocity"] == 60.0 and s["kind"] in ("stable", "flutter", "unstable-at-start", "weak-crossing")
