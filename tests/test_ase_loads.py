"""Loads with the control law in the loop: ase / mode force and ase / mode matched_filter."""
import numpy as np
import pytest

from flaap.io.results_txt import read_result
from flaap.launcher import ase_loads, run_config
from flaap.launcher import transient_routes as R
from flaap.launcher.parser import parse_text
from flaap.launcher.specs import resolve

WING = """
structure goland
symmetry symmetric
nmodes 4
damping 0.02
nchord 4
nspan 6
kmax 2.0
nk 12
density 1.225
velocity 100
station1 root, 0.0, 0.01, 0.0, 0.0, 1.0, 0.0
"""
CONTROL = """
control1 flap, goland, 0.75, 0.5, 0.8333
hinge_static_moment 0.6689
hinge_inertia 0.2548
actuator1 flap, 2, 20.0, 0.7
sensor1 root_bending, load, station=root, comp=mx, method=mdm
sensor2 tip_acc, acc, at=0.6035, 5.79, 0.0, dir=0, 0, 1
velocities 60, 220, 9
"""
GAIN = "feedback_gains -2.0e-6, 0.0\n"
STORE = """
store_node 11
store_mass 250.0
store_cg 0.10, 0.0, -0.30
store_inertia 4.0, 60.0, 60.0
store_in_model false
release_time 0.05
load1 node=11 dof=fz shape=table t0=0.05 points=0,0,0.005,30000,0.035,30000,0.05,0 name=ejector
"""
TIMES = "t_end 0.6\ndt 5.0e-4\n"


def run(tmp_path, name, text):
    cfg = tmp_path / f"{name}.txt"
    cfg.write_text(f"{text}\noutput_dir out_{name}\n", encoding="utf-8")
    run_config(str(cfg))
    out = tmp_path / f"out_{name}"
    s = read_result(out / "results.txt")
    assert s["status"] == "ok", s["error"]
    return s["summary"], out


def series(path):
    d = read_result(path)
    return np.asarray(d["t"]), {k: np.asarray(x) for k, x in d["series"].items()}


def codes(text):
    _, rep = resolve(parse_text(text))
    return {d.code for d in rep.diagnostics if d.severity.name == "ERROR"}


def test_fixed_controls_are_the_transient_route(tmp_path):
    """The run with fixed controls of an ejection is the run of transient / eject."""
    _, a = run(tmp_path, "ase", "model ase\nmode force\n" + WING + CONTROL + GAIN + STORE + TIMES)
    _, b = run(tmp_path, "tr", "model transient\nmode eject\n" + WING + STORE + TIMES)
    ta, sa = series(a / "timehist_force.txt")
    tb, sb = series(next(b.glob("timehist_*.txt")))
    labels = [l for l in sb if f"{l}:open loop" in sa]
    assert {"root.Mx.fsm", "root.Mx.mdm", "root.Fz.fsm"} <= set(labels)
    for l in labels:
        x = np.interp(tb, ta, sa[f"{l}:open loop"])
        assert np.max(np.abs(x - sb[l])) < 1e-3 * np.max(np.abs(sb[l])), l


def test_zero_gain_changes_nothing(tmp_path):
    s, _ = run(tmp_path, "zero", "model ase\nmode force\n" + WING + CONTROL + "feedback_gains 0.0, 0.0\n" + STORE + TIMES)
    for l, d in s["force"]["outputs"].items():
        assert d["closed"] == pytest.approx(d["open"], rel=1e-6), l
    assert s["actuator_use"]["flap"]["deflection_peak_deg"] < 1e-9


def test_loop_of_the_time_response_is_the_ase_closed_loop(tmp_path, monkeypatch):
    """Roots of the time-response model with the loop closed = roots of the closed-loop state space the other ase
    modes use; with a constant force held to the end the flap settles at gain x sensor."""
    seen = {}
    build = R.build_analysis

    def keep(*a, **k):
        seen["an"] = build(*a, **k)
        return seen["an"]
    monkeypatch.setattr(R, "build_analysis", keep)
    head = WING + CONTROL + GAIN
    s, out = run(tmp_path, "step", "model ase\nmode force\n" + head
                 + "load1 node=21 dof=fz shape=step amp=2000 t0=0.0\nt_end 6.0\ndt 1.0e-3\n")
    _, ss = run(tmp_path, "ss", "model ase\nmode statespace\n" + head)
    A = np.load(tmp_path / "out_ss" / "ase_statespace.npz")
    key = next(k for k in A.files if k.startswith("closed") and k.endswith(".A"))
    want = np.linalg.eigvals(A[key])
    got = np.linalg.eigvals(seen["an"].state_space(0.0).A)
    for z in got[np.abs(got.imag) > 1.0]:                       # oscillatory roots: elastic modes and actuator
        assert np.min(np.abs(want - z)) < 1e-6 * abs(z)
    assert np.sum(np.abs(got.imag) > 1.0) == np.sum(np.abs(want.imag) > 1.0)
    _, r = series(out / "timehist_force.txt")
    flap, bend = r["flap:closed loop"][-1], r["root_bending:closed loop"][-1]
    assert abs(bend) > 0 and flap == pytest.approx(-2.0e-6 * bend, rel=2e-3)
    assert abs(bend) < abs(r["root_bending:open loop"][-1])


def test_wide_actuator_limits_change_nothing(tmp_path):
    """Limits that are never reached give the linear closed loop, through the ejector pulse and the release too."""
    s, out = run(tmp_path, "wide", "model ase\nmode force\n" + WING + CONTROL + GAIN + STORE + TIMES
                 + "actuator_limit 80\nactuator_rate_limit 1.0e5\n")
    _, r = series(out / "timehist_force.txt")
    for l in ("root.Mx.fsm", "root_bending", "tip_acc", "flap"):
        a, b = r[f"{l}:closed loop"], r[f"{l}:closed loop, limited"]
        assert np.max(np.abs(a - b)) < 2e-3 * np.max(np.abs(a)), l
    lim = s["actuator_limits"]
    assert lim["flap"]["limited_time_share"] == 0 and "linear closed loop" in lim["note"]
    assert lim["flap"]["demand_peak_deg"] > 0


def test_limited_actuator_keeps_its_limits(tmp_path, monkeypatch):
    """The command stays within the deflection and rate limits, part of the load alleviation is lost, and the run is
    the one of the general limited simulation (ase.simulate_limited) on the same state space."""
    from flaap.ase import simulate_limited
    from flaap.transient import TransientAnalysis
    seen = []
    go = TransientAnalysis.run

    def keep(self, *a, **k):
        seen.append((self, go(self, *a, **k)))
        return seen[-1][1]
    monkeypatch.setattr(TransientAnalysis, "run", keep)
    s, out = run(tmp_path, "lim", "model ase\nmode force\n" + WING + CONTROL + GAIN
                 + "load1 node=21 dof=fz shape=step amp=2000 t0=0.0\nt_end 1.0\ndt 1.0e-3\n"
                 "actuator_limit 0.5\nactuator_rate_limit 20\n")
    an, r = next(x for x in seen if x[0].control.limited)
    use = r.info["limits"]
    cmd = np.degrees(use["command"][:, 0])
    assert np.max(np.abs(cmd)) <= 0.5 * (1 + 1e-9)
    assert np.max(np.abs(np.diff(cmd) / np.diff(r.t))) <= 20 * (1 + 1e-6)
    assert 0 < use["time_share"][0] <= 1 and s["actuator_limits"]["flap"]["limited_time_share"] > 0
    f = s["force"]["outputs"]["root.Mx.fsm"]
    assert f["closed"] < f["limited"] < f["open"]
    S = an.state_space(0.0)
    c = S.inputs[-1][:-len("__in")]
    q = simulate_limited(S, r.t, r.u, [c], *np.radians([0.5, 20.0]))
    for l in ("root.Mx.fsm", "flap"):
        a = q["y"][:, q["outputs"].index(l)]
        assert np.max(np.abs(a - r.series(l))) < 1e-9 * np.max(np.abs(a)), l


def test_worst_gust_with_actuator_limits(tmp_path):
    head = "model ase\nmode matched_filter\n" + WING + CONTROL + GAIN + "matched_loads root.Mx\n"
    a, _ = run(tmp_path, "mwide", head + "actuator_limit 80\n")
    d = a["matched_filter"]["root.Mx.fsm"]
    assert d["peak_limited"] == pytest.approx(d["peak"], rel=5e-3)
    b, out = run(tmp_path, "mlim", head + "actuator_limit 0.2\nactuator_rate_limit 10\n")
    e = b["matched_filter"]["root.Mx.fsm"]
    assert e["peak"] == pytest.approx(d["peak"], rel=1e-9) and e["peak_limited"] > 1.01 * e["peak"]
    assert b["actuator_limits"]["flap"]["limited_time_share"] > 0
    t, r = series(next(out.glob("timehist_matched_*.txt")))
    assert np.max(np.abs(r["root.Mx.fsm:limited"])) == pytest.approx(e["peak_limited"], rel=1e-2)


def test_worst_gust_of_the_closed_loop(tmp_path):
    """Peak = U_sigma A_bar of the closed loop = the design load of ase / turbulence; integrating the closed loop in
    time through that gust gives the same peak; fixed controls = the open-loop design load."""
    head = WING + CONTROL + GAIN
    m, out = run(tmp_path, "mf", "model ase\nmode matched_filter\n" + head + "matched_loads root.Mx, root.My\n")
    t, _ = run(tmp_path, "tu", "model ase\nmode turbulence\n" + head)
    assert set(m["matched_filter"]) == {"root.Mx.fsm", "root.My.fsm"}
    for l, d in m["matched_filter"].items():
        ref = t["turbulence"]["outputs"][l]
        assert d["peak"] == pytest.approx(ref["design_closed"], rel=1e-3), l
        assert d["peak_open"] == pytest.approx(ref["design_open"], rel=1e-3), l
        assert d["time_integration_peak"] == pytest.approx(d["peak"], rel=5e-3), l
        assert d["reduction"] == pytest.approx(1 - d["peak"] / d["peak_open"], rel=1e-4)
    use = m["actuator_use"]["root.Mx.fsm"]
    assert use["flap_deflection_peak_deg"] > 0 and use["flap_rate_peak_deg_s"] > 0


def test_checks_before_the_run():
    ok = "model ase\nmode force\n" + WING + CONTROL + GAIN + STORE + TIMES
    assert not codes(ok)
    assert not codes("model ase\nmode matched_filter\n" + WING + CONTROL + GAIN)
    assert "CFG-ASE-016" in codes(ok.replace(GAIN, ""))
    assert "CFG-ASE-016" in codes("model ase\nmode matched_filter\n" + WING + CONTROL)
    assert "CFG-TRANS-003" in codes(ok.replace(STORE, ""))
    assert "CFG-ASE-017" in codes(ok + "rfa minstate\n")
    assert "CFG-ASE-015" in codes("model ase\nmode force\nstructure goland_flap\nload1 node=5 dof=fz shape=step amp=10\n")
    assert "CFG-NODE-001" in codes(ok.replace("store_node 11", "store_node 999"))


def test_force_needs_the_roger_fit_and_a_law():
    from types import SimpleNamespace as N
    P = {"case": object(), "sysm": N(rfa=object())}
    with pytest.raises(ValueError, match="control law"):
        ase_loads.m_force(None, {}, None, None, None, P, None)
    with pytest.raises(ValueError, match="Roger"):
        ase_loads.m_force(None, {}, None, object(), None, P, None)


FREE = """
structure demo_aircraft
velocity 100
density 1.225
nlag 8
kmax 1.0
damping 0.02
station1 wing, 2.0, 0.6, 0, 0, 1, 0
actuator1 elevator, 2, 8.0, 0.7
sensor1 q, rot_rate, at=2.5,0,0, axis=0,1,0
feedback_gains 0.15
"""


def test_free_aircraft_with_a_slow_rigid_root(tmp_path):
    """A free aircraft has a rigid-body root that grows over minutes: the worst gust is computed, with a note, and
    its fixed-control peak is the design load of the gust route."""
    m, _ = run(tmp_path, "mf", "model ase\nmode matched_filter\nmatched_loads wing.Mx.fsm\n" + FREE)
    assert "time to double" in m["slow_root_closed"]
    d = m["matched_filter"]["wing.Mx.fsm"]
    assert d["time_integration_peak"] == pytest.approx(d["peak"], rel=5e-3)
    plant = "\n".join(l for l in FREE.splitlines() if not l.startswith(("actuator", "sensor", "feedback")))
    g, _ = run(tmp_path, "g", "model gust\nmode continuous\nturbulence_method rfa\n" + plant)
    assert d["peak_open"] == pytest.approx(g["design_increment"]["wing.Mx"], rel=1e-3)


def test_slow_root_is_not_an_instability():
    from types import SimpleNamespace as N

    from flaap.launcher.ase_routes import turbulence_stability
    ss = lambda *lam: N(eig=lambda: np.array(lam, complex))
    assert turbulence_stability(ss(-1.0, 1e-12), 100.0, 762.0) == (True, "")
    ok, note = turbulence_stability(ss(-1.0, 0.004), 100.0, 762.0)
    assert ok and "time to double" in note
    assert not turbulence_stability(ss(-1.0, 0.004 + 20j, 0.004 - 20j), 100.0, 762.0)[0]      # flutter just begun
    assert not turbulence_stability(ss(-1.0, 0.5), 100.0, 762.0)[0]                          # divergence
