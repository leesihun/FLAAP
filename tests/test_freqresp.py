"""Frequency response (transient / frequency): analytic checks of the solver, preflight rules, the results format,
the control path against a time-domain sinusoid, and the aero_deck key of the transient route."""
import math
import shutil
from pathlib import Path

import numpy as np
import pytest

from flaap import freqresp as FR
from flaap.io.results_txt import read_result, write_result
from flaap.launcher import run_config
from flaap.launcher.freq_routes import row_amplitude, table_value
from flaap.launcher.parser import parse_text
from flaap.launcher.specs import resolve

ROOT = Path(__file__).resolve().parents[1]


# ------------------------------------------------------------------------------------------ solver, analytic
def test_one_dof_viscous_and_hysteretic():
    m, k, c, g = 2.0, 5000.0, 7.0, 0.05
    f = np.array([1.0, 5.0, 7.9, 12.0])
    w = 2 * np.pi * f
    r = FR.solve([[m]], [[k]], [[c]], w, g=g, P=np.ones((f.size, 1)))
    ex = 1.0 / (-w * w * m + 1j * w * c + k * (1 + 1j * g))
    assert np.allclose(r.eta[:, 0], ex, rtol=1e-12)
    assert not r.singular.any() and r.info["vacuum"]
    assert np.allclose(FR.phase_deg(np.array([1j, -1.0, 1.0 - 1e-12j])), [90.0, 180.0, 360.0], atol=1e-6)


def test_two_dof_modal_superposition():
    """Force on mass 2 of a spring chain; the modal solve equals the physical solve (undamped, g)."""
    M = np.diag([1.0, 3.0])
    K = np.array([[900.0, -300.0], [-300.0, 300.0]])
    # mass-normalised modes by the generalised problem
    from scipy.linalg import eigh
    lam, phi = eigh(K, M)
    Mm, Km = phi.T @ M @ phi, phi.T @ K @ phi
    f = np.array([0.7, 2.0, 4.5])
    w = 2 * np.pi * f
    F = np.array([0.0, 1.0])
    r = FR.solve(Mm, Km, None, w, g=0.02, P=np.tile(phi.T @ F, (f.size, 1)))
    x = phi @ r.eta.T
    for i, wi in enumerate(w):
        ref = np.linalg.solve(-wi * wi * M + (1 + 0.02j) * K, F)
        assert np.allclose(x[:, i], ref, rtol=1e-10)


def test_enforced_motion_lagrange():
    """Ground-excited chain ground-m0 | k1 | m1 | k2 | m2: the prescribed ground motion X gives the analytic response
    of the two free masses and the force -lam on the structure balances row 0."""
    m0, m1, m2, k1, k2 = 1.0, 2.0, 1.5, 4000.0, 2500.0
    M = np.diag([m0, m1, m2])
    K = np.array([[k1, -k1, 0], [-k1, k1 + k2, -k2], [0, -k2, k2]])
    f = np.array([1.0, 3.3, 6.0])
    w = 2 * np.pi * f
    X = np.full((f.size, 1), 0.01, complex)
    r = FR.solve(M, K, None, w, B=[[1.0, 0.0, 0.0]], X=X)
    assert np.allclose(r.eta[:, 0], 0.01)
    for i, wi in enumerate(w):
        A = -wi * wi * M[1:, 1:] + K[1:, 1:]
        x12 = np.linalg.solve(A, np.array([k1 * 0.01, 0.0]))
        assert np.allclose(r.eta[i, 1:], x12, rtol=1e-10)
        # row 0:  (-w^2 m0 + k1) x0 - k1 x1 + lam = 0  (lam multiplies B^T on the left side)
        assert (-wi * wi * m0 + k1) * 0.01 - k1 * x12[0] + r.lam[i, 0] == pytest.approx(0.0, abs=1e-9)


def test_free_body_at_zero_frequency_is_singular_not_an_error():
    r = FR.solve([[1.0, 0.0], [0.0, 1.0]], [[0.0, 0.0], [0.0, 4.0]], None, [0.0, 1.0], P=np.ones((2, 2)))
    assert r.singular.tolist() == [True, False]
    assert np.isnan(r.eta[0]).all() and np.isfinite(r.eta[1]).all()


def test_table_jump_rule_and_row_amplitude():
    tb = np.array([[0.0, 1.0], [5.0, 1.0], [5.0, 0.0], [10.0, 0.0]])
    f = np.array([0.0, 4.9, 5.0, 5.1, 9.0])
    assert table_value(tb, f).tolist() == [1.0, 1.0, 0.5, 0.0, 0.0]
    a = row_amplitude({"amp": -1.0, "phase": 0.0, "t0": 0.2}, tb, np.array([1.0]))
    assert a[0] == pytest.approx(-1.0 * np.exp(-1j * 2 * np.pi * 0.2))
    a = row_amplitude({"amp": 2.0, "phase": 90.0, "t0": 0.0}, None, np.array([3.0]))
    assert a[0] == pytest.approx(2j)


# ------------------------------------------------------------------------------------------ results format
def test_freqresp_round_trip(tmp_path):
    f = np.linspace(0, 5, 6)
    d = {"f": f, "series_names": ["a", "b.c"], "abs": {"a": f + 1, "b.c": 2 * f},
         "phase_deg": {"a": 10 * f, "b.c": 350 - f}, "meta": {"title": "x"}, "units": {"a": "N"}}
    p = tmp_path / "freqresp.txt"
    write_result(p, "freqresp", d)
    b = read_result(p)
    assert b["series_names"] == ["a", "b.c"]
    assert np.allclose(b["abs"]["b.c"], d["abs"]["b.c"]) and np.allclose(b["phase_deg"]["a"], d["phase_deg"]["a"])
    assert np.allclose(b["f"], f)


# ------------------------------------------------------------------------------------------ preflight
BASE = "model transient\nmode frequency\nstructure goland\nvelocity 100\nmach 0\nfrequency_range 1, 10, 1\n"


def _codes(text):
    pc = parse_text(text)
    _, rep = resolve(pc)
    return {d.code for d in rep.diagnostics}, rep


def test_preflight_rules():
    ok, rep = _codes(BASE + "load1 node=21 dof=fz amp=100\n")
    assert not rep.has_errors(), [d.message for d in rep.diagnostics]
    assert "CFG-TRANS-003" in _codes(BASE)[0]                                       # no excitation
    assert "CFG-FREQ-001" in _codes(BASE.replace("1, 10, 1", "10, 1, 1") + "load1 node=21 dof=fz amp=1\n")[0]
    assert "CFG-FREQ-002" in _codes(BASE + "load1 node=21 dof=fz amp=1 shape=half_sine dur=0.1\n")[0]
    assert "CFG-FREQ-003" in _codes(BASE + "in_vacuo true\nload1 control=flap amp=1\n")[0]
    assert "CFG-FREQ-004" in _codes(BASE + "load1 node=21 dof=fz amp=1\nstructural_damping_g -1\n")[0]
    assert "CFG-FREQ-005" in _codes(BASE + "load1 node=21 dof=fz amp=1\ngaf_interp spline\n")[0]
    assert "CFG-FREQ-006" in _codes(BASE + "load1 node=21 dof=fz amp=1\nreaction_dofs 11, fz\n")[0]
    # the frequency keys belong to this mode only; phase / control / motion are not time-history fields
    assert "CFG-KEY-003" in _codes("model transient\nmode force\nstructure goland\nvelocity 100\nmach 0\n"
                                   "frequency_range 1, 10, 1\nload1 node=21 dof=fz shape=step amp=1\n")[0]
    assert "CFG-TRANS-010" in _codes("model transient\nmode force\nstructure goland\nvelocity 100\nmach 0\n"
                                     "load1 node=21 dof=fz shape=step amp=1 phase=30\n")[0]


def test_frequency_task_is_listed():
    from flaap.launcher.specs import TASKS
    assert any(m == ("transient", "frequency") or tuple(m[:2]) == ("transient", "frequency")
               for m in (t for t in _methods(TASKS["frequency"])))


def _methods(task):
    ms = task["methods"] if isinstance(task, dict) else getattr(task, "methods")
    return [tuple(m[:2]) if not isinstance(m, dict) else (m.get("model"), m.get("mode")) for m in ms]


# ------------------------------------------------------------------------------------------ route runs
def _run(tmp_path, cfg, name):
    dst = tmp_path / name
    shutil.copy(cfg, dst.with_suffix(".txt"))
    txt = dst.with_suffix(".txt")
    lines = [ln for ln in txt.read_text(encoding="utf-8").splitlines() if not ln.startswith("output_dir")]
    txt.write_text("\n".join(lines) + f"\noutput_dir {dst}\nplots false\n", encoding="utf-8")
    r = run_config(txt, verbose=False)
    assert r["status"] == "ok", r["error"]
    return r["summary"], read_result(dst / "freqresp.txt")


def test_goland_route_matches_time_domain_sinusoid(tmp_path):
    """The control path of the frequency response (flap rotation: aerodynamic control column + control inertia)
    against the steady amplitude of the time-domain response to a sinusoidal flap angle (same GAFs, RFA in time)."""
    from flaap.launcher import parse_config
    from flaap.launcher.builder import build_case, density
    from flaap.launcher.ase_routes import control_inertia
    from flaap.launcher.runner import Output, _stations, _system, gaf_table
    from flaap.loads import station_output_group
    from flaap.maneuver import simulate_control

    cfg = ROOT / "configs/transient/ex6/config_goland_flap_frequency.txt"
    summ, res = _run(tmp_path, cfg, "flap")
    pc = parse_config(cfg)
    v, _ = resolve(pc)
    out = Output(tmp_path / "td", verbose=False)
    case = build_case(v, pc.base_dir, with_controls=True)
    tab = gaf_table(out, case)
    sysm = _system(case, tab, n_ctrl=len(case.controls), out=out)
    sysm.M_ctrl = control_inertia(case, ["flap"], v, out.log)
    station_output_group(sysm, tab, case.mesh, case.modal, _stations(v), "both")
    V, rho = float(v["velocity"]), density(v)
    f_hz = np.array(res["f"])
    amp = np.array(res["abs"]["root.Mx.fsm"])
    for f in (3.0, 12.0):
        w = 2 * np.pi * f
        t = np.arange(0, 5.0, 0.002)
        A = np.radians(1.0)
        r = simulate_control(sysm, V, rho, "flap", A * np.sin(w * t), A * w * np.cos(w * t), -A * w * w * np.sin(w * t), t)
        y = r.y[:, r.labels.index("root.Mx.fsm")][t > 3.5]
        ref = 0.5 * (y.max() - y.min())
        assert amp[int(np.argmin(abs(f_hz - f)))] == pytest.approx(ref, rel=0.01)
    assert "peak" in summ and "natural_frequencies_hz" in summ


def test_station_loads_include_the_force_at_the_node(tmp_path):
    """Summation of forces holds the applied force outboard of the cut: a slow tip force gives root shear = force and
    bending = force x arm; the same motion prescribed instead of the force gives the same station loads."""
    src = (ROOT / "configs/transient/ex5/config_goland_tip_force_frequency.txt").read_text(encoding="utf-8")
    src = "\n".join(l for l in src.splitlines() if l.split()[:1] and l.split()[0] not in (
        "frequency_range", "load1", "velocity", "response_nodes", "output_dir", "nk")) + "\nnk 8\nresponse_nodes 21\n"
    keys = ("root.Fz.fsm", "root.Mx.fsm", "root.My.fsm")

    def run(name, extra):
        cfg = tmp_path / f"{name}_in.txt"
        cfg.write_text(src + extra, encoding="utf-8")
        return _run(tmp_path, cfg, name)[1]

    # slow flight and low frequency: hardly any air load or inertia
    slow = run("slow", "velocity 5\nfrequency_range 0.2, 0.4, 0.2\nload1 node=21 dof=fz amp=1000\n")
    assert slow["abs"]["root.Fz.fsm"][0] == pytest.approx(1000.0, rel=5e-3)
    assert slow["abs"]["root.Mx.fsm"][0] == pytest.approx(1000.0 * (6.096 - 0.05), rel=5e-3)
    force = run("force", "velocity 100\nfrequency_range 6, 7, 1\nload1 node=21 dof=fz amp=1000\n")
    u, ph = force["abs"]["disp:n21.uz"][0], force["phase_deg"]["disp:n21.uz"][0]
    moved = run("moved", f"velocity 100\nfrequency_range 6, 7, 1\nload1 node=21 motion=uz amp={u} phase={ph}\n")
    assert moved["abs"]["force:n21.uz"][0] == pytest.approx(1000.0, rel=1e-3)
    for k in keys:
        assert moved["abs"][k][0] == pytest.approx(force["abs"][k][0], rel=1e-3)
        assert moved["phase_deg"][k][0] == pytest.approx(force["phase_deg"][k][0], abs=0.1)


def test_transient_route_accepts_aero_deck_key():
    """The transient route reads the CAERO1 panels of an aero_deck (it used to report CFG-KEY-001)."""
    src = ROOT / "validation/32_transient_tip_impulse_ha146e/input"
    cfgs = sorted(src.glob("config_ha146e_*.txt"))
    if not cfgs:
        pytest.skip("validation 32 input not present")
    from flaap.launcher import parse_config
    pc = parse_config(cfgs[0])
    _, rep = resolve(pc)
    assert not [d for d in rep.diagnostics if d.code == "CFG-KEY-001" and "aero_deck" in d.message + (d.field or "")]


def test_shipped_examples_pass_preflight():
    from flaap.launcher import parse_config
    for f in sorted((ROOT / "configs/transient").glob("ex[56]/config_*frequency*.txt")):
        pc = parse_config(f)
        _, rep = resolve(pc)
        assert not rep.has_errors(), (f, [d.message for d in rep.diagnostics])
