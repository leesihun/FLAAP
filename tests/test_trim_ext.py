"""Trim extensions: applied forces, control schedules, constraints, hinge moments, rate derivatives, load survey."""
import math

import numpy as np
import pytest

from flaap import launcher
from flaap.io.results_txt import read_result
from flaap.vn_diagram import RHO0, derived_gust, gust_alleviation, limit_load_factor, vn_diagram

DEMO = {"model": "trim", "mode": "static", "structure": "demo_aircraft", "velocity": 60.0, "altitude": 0.0, "mach": 0.2,
        "plots": False, "span_stations": 0}


def run(tmp_path, name="r", **kv):
    v = {**DEMO, **kv}
    v = {k: x for k, x in v.items() if x is not None}
    cfg = tmp_path / f"{name}.txt"
    txt = lambda x: ", ".join(map(str, x)) if isinstance(x, (list, tuple)) else str(x).lower() if isinstance(x, bool) else str(x)
    cfg.write_text("\n".join(f"{k} {txt(x)}" for k, x in v.items()) + f"\noutput_dir {tmp_path / name}\n", encoding="utf-8")
    r = launcher.run_config(cfg, verbose=False)
    assert r["status"] == "ok", r["error"]
    return r["summary"]


def test_applied_force_enters_the_vertical_balance(tmp_path):
    """lift + F = n W, and the station outboard of which the force acts sees it."""
    a = run(tmp_path, "a", trim_free="alpha, elevator")
    b = run(tmp_path, "b", trim_free="alpha, elevator", applied_force1="name=jack at=0,5,0 dof=fz amp=800")
    q = a["q"]
    lift = lambda s: s["CL_trim"] * q * s["s_ref"]                               # noqa: E731
    assert lift(a) == pytest.approx(a["weight_N"], rel=1e-6)
    assert lift(b) + 800.0 == pytest.approx(b["weight_N"], rel=1e-6)
    assert b["applied_forces"]["jack"] == pytest.approx(800.0)
    # station "root" of the demo aircraft cuts off everything but the fuselage mass: its shear is the fuselage weight in
    # both trims, the bending moment is not
    assert b["loads"]["root.Fz"] == pytest.approx(a["loads"]["root.Fz"], rel=1e-6)
    assert b["loads"]["root.Mx"] > 1.1 * a["loads"]["root.Mx"]


def test_applied_force_magnitude_as_a_trim_variable(tmp_path):
    """The force that replaces the elevator: putting the solved magnitude back as a given force gives the same trim."""
    a = run(tmp_path, "a", trim_free="alpha, tail", applied_force1="name=tail at=6.5,0,0 dof=fz")
    F = a["applied_forces"]["tail"]
    b = run(tmp_path, "b", trim_free="alpha, elevator", applied_force1=f"name=tail at=6.5,0,0 dof=fz amp={F!r}")
    assert b["alpha_deg"] == pytest.approx(a["alpha_deg"], rel=1e-6)
    assert b["elevator_deg"] == pytest.approx(0.0, abs=1e-6)


def test_alpha_schedule_is_consistent(tmp_path):
    s = run(tmp_path, "a", trim_free="alpha, tail", applied_force1="name=tail at=6.5,0,0 dof=fz",
            control_schedule1="elevator, alpha, 0, 0, 2, -1, 10, -9")
    c = s["control_schedules"]["elevator"]
    assert c["deg"] == pytest.approx(np.interp(s["alpha_deg"], [0, 2, 10], [0, -1, -9]), abs=1e-5)
    assert s["controls_deg"]["elevator"] == pytest.approx(c["deg"], abs=1e-5)
    m = run(tmp_path, "b", trim_free="alpha, tail", applied_force1="name=tail at=6.5,0,0 dof=fz",
            control_schedule1="elevator, mach, 0.1, 2, 0.3, 4")
    assert m["controls_deg"]["elevator"] == pytest.approx(3.0)


def test_constraint_is_respected_and_refused_when_impossible(tmp_path):
    free = dict(trim_free="alpha, elevator, tail", applied_force1="name=tail at=6.5,0,0 dof=fz")
    a = run(tmp_path, "a", **free)
    H = a["hinge_moments_Nm"]["elevator"]
    W = run(tmp_path, "w", trim_free="alpha, elevator")["hinge_moments_Nm"]["elevator"]
    lim = 0.5 * (H + W)
    lo, hi = (lim, 1e9) if H < W else (-1e9, lim)
    b = run(tmp_path, "b", **free, trim_constraints=f"elevator.hinge, {lo!r}, {hi!r}")
    assert b["hinge_moments_Nm"]["elevator"] == pytest.approx(lim, rel=1e-5)
    assert "elevator.hinge" in b["active_limits"]
    with pytest.raises(AssertionError, match="hinge"):
        run(tmp_path, "c", trim_free="alpha, elevator", trim_constraints="elevator.hinge, 1e6, 2e6")


def test_hinge_moment_equals_the_box_integral(tmp_path):
    """sum of box force x arm behind the hinge line of the plain elevator."""
    from flaap.launcher.builder import build_case
    from flaap.launcher.trim_ext import hinge_operators
    case = build_case({**DEMO, "nmodes": 4, "k_list": [0.0]}, tmp_path, with_controls=True)
    op = hinge_operators(case)["elevator.hinge"]
    h = case.modes.h_f[:, list(case.modes.names).index("elevator")]
    on = np.abs(h) > 0
    assert on.any() and np.all(h[on] < 0)                  # trailing edge down = boxes behind the hinge go down
    for _, idx in case.mesh.strips():                      # the arm grows with x along a strip (hinge nearly normal to x)
        i = np.asarray(idx)[on[idx]]
        if i.size > 1:
            assert np.allclose(-np.diff(h[i]), np.diff(case.mesh.force_point[i, 0]), rtol=0.02)
    cp = np.random.default_rng(0).normal(size=case.mesh.n)
    assert op @ cp == pytest.approx(float((cp[on] * case.mesh.area[on] * h[on]).sum()))


def test_rate_derivatives_approach_the_quasi_steady_pitch_rate(tmp_path):
    s = run(tmp_path, "a", mode="derivatives", dynamic_derivatives=True, dynamic_k=0.005)
    d, r = s["derivatives_dynamic"], s["derivatives_rigid"]
    assert d["CL_q"] == pytest.approx(r["CL_pitch_rate"], rel=0.02)
    assert d["Cm_q"] == pytest.approx(r["Cm_pitch_rate"], rel=0.02)
    assert d["Cm_q_plus_alphadot"] < 0


@pytest.mark.parametrize("columns", ["all", "elastic"])
def test_rate_derivatives_take_the_aic_correction(tmp_path, columns):
    """The factors of the static derivatives act on the unsteady ones; on columns left out they do nothing."""
    f = tmp_path / "target.txt"
    f.write_text("kind aic_correction_target\ntable strips\nmach surface eta cl_alpha x_cp\n"
                 + "".join(f"0.2 {s} {e} 3.0 0.3\n" for s in (0, 1) for e in (0.0, 1.0)) + "end\n")
    kw = dict(mode="derivatives", dynamic_derivatives=True, dynamic_k=0.005)
    a = run(tmp_path, "a", **kw)
    b = run(tmp_path, "b", aic_correction="pressure", aic_correction_file=f.as_posix(), aic_correction_modes=columns, **kw)
    d, r, d0 = b["derivatives_dynamic"], b["derivatives_rigid"], a["derivatives_dynamic"]
    if columns == "elastic":
        assert d["CL_q"] == pytest.approx(d0["CL_q"], rel=1e-9)
        return
    assert abs(d["Cm_q"] / d0["Cm_q"] - 1) > 0.05
    assert d["CL_q"] == pytest.approx(r["CL_pitch_rate"], rel=0.02)
    assert d["Cm_q"] == pytest.approx(r["Cm_pitch_rate"], rel=0.02)


# ------------------------------------------------------------------------------------------------- V-n diagram
def test_limit_load_factor_and_gust_law():
    lb = 0.45359237
    assert limit_load_factor(50000 * lb) == pytest.approx(2.5)
    assert limit_load_factor(20000 * lb) == pytest.approx(2.1 + 24000 / 30000)
    assert limit_load_factor(1000 * lb) == pytest.approx(3.8)
    assert derived_gust(0.0) == pytest.approx(15.24) and derived_gust(0.0, True) == pytest.approx(7.62)
    assert derived_gust(50000 * 0.3048) == pytest.approx(7.62)


def test_vn_diagram_corner_points_and_pratt_formula():
    m, S, c, a = 2000.0, 16.0, 1.5, 5.0
    d = vn_diagram(m, S, c, 1.5, 70.0, 95.0, slope=a)
    W = m * 9.80665
    n1 = 2.1 + 24000 / (m / 0.45359237 + 10000)
    va = math.sqrt(2 * n1 * W / (RHO0 * S * 1.5))
    assert d.speeds["VA"] == pytest.approx(va)
    P = {p.name: p for p in d.points}
    assert P["pos_VD"].nz == pytest.approx(n1) and P["E_VD"].nz == 0.0 and P["neg_VC"].nz == -1.0
    # NACA TR 1206 in customary units: n = 1 + K_g U_de V_e a / (498 W/S), V in knots, U in ft/s, W/S in lb/ft^2
    kg = gust_alleviation(W / S, d.density, c, a)
    ws = W / S / 47.880259
    n = 1 + kg * 50.0 * (70.0 / 0.514444) * a / (498.0 * ws)
    assert P["gust_up_VC"].nz == pytest.approx(n, rel=1e-3)


def test_survey_equals_single_trims_and_gives_the_envelope(tmp_path):
    kv = dict(mode="survey", velocity=None, mach=None, span_stations=4, vn_cl_max=1.4, vn_vc=60, survey_source="both",
              flight_case1="name=push velocity=70 nz=0.2 altitude=1000 pitch_rate=-5", survey_mach_step=0.1)
    s = run(tmp_path, "s", **kv)
    assert s["n_cases"] == s["n_trimmed"] == 12
    t = read_result(tmp_path / "s" / "survey_cases.txt", "survey_cases")["cases"]
    r = next(x for x in t if x["case"] == "push")
    one = run(tmp_path, "one", velocity=70.0, altitude=1000.0, mach=r["mach"], nz=0.2, trim_fixed="pitch_rate, -5",
              trim_free="alpha, elevator")
    assert r["alpha_deg"] == pytest.approx(one["alpha_deg"], rel=1e-6)
    e = read_result(tmp_path / "s" / "survey_loads.txt", "survey_loads")["envelope"]
    cases = {x["case"]: read_result(tmp_path / "s" / "cases" / x["case"] / "results.txt", "results")["summary"] for x in t}
    for row in e:
        if row["load"].endswith(".hinge"):
            continue
        val = {n: c["loads"][row["load"]] for n, c in cases.items()}
        assert row["max_case"] == max(val, key=val.get) and row["max"] == pytest.approx(max(val.values()))
        assert row["min"] == pytest.approx(min(val.values()))


def test_survey_keeps_going_when_a_case_has_no_trim(tmp_path):
    s = run(tmp_path, "s", mode="survey", velocity=None, mach=None, control_limits="elevator, -5, 5",
            trim_free="alpha, elevator", flight_case1="name=ok velocity=70 nz=1", flight_case2="name=hard velocity=40 nz=3 pitch_rate=20")
    assert s["n_trimmed"] == 1 and "hard" in s["cases_failed"]


@pytest.mark.parametrize("kv, code", [
    ({"applied_force1": "name=t node=1 dof=fx"}, "CFG-TRIM-010"),
    ({"control_schedule1": "elevator, speed, 0, 0, 1, 1"}, "CFG-TRIM-011"),
    ({"mode": "survey", "flight_case1": "name=a nz=2"}, "CFG-TRIM-012"),
    ({"mode": "survey"}, "CFG-REQ-002"),
])
def test_input_errors_are_found_before_the_run(tmp_path, kv, code):
    v = {**DEMO, **kv}
    p = tmp_path / "c.txt"
    p.write_text("\n".join(f"{k} {x}" for k, x in v.items()), encoding="utf-8")
    from flaap.launcher.main import preflight
    rep = preflight(p)
    rep = rep[-1] if isinstance(rep, tuple) else rep
    assert code in [d.code for d in rep.diagnostics]


def test_classic_trim_reports_the_same_hinge_moment(tmp_path):
    a = run(tmp_path, "a", control="elevator")                         # incidence + one control: classic solver
    b = run(tmp_path, "b", trim_free="alpha, elevator")                # general solver
    assert a["hinge_moments_Nm"]["elevator"] == pytest.approx(b["hinge_moments_Nm"]["elevator"], rel=1e-5)
