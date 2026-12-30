"""Nonlinear elements of a control law (limit, deadband, table, scale, product) in the time marching of the ase modes."""
import numpy as np
import pytest
from scipy.integrate import solve_ivp

from flaap import ase as A
from flaap.io.results_txt import read_result
from flaap.launcher import run_config
from flaap.launcher.parser import parse_text
from flaap.launcher.specs import resolve
from flaap.law_nonlinear import Held, LawElement

DEG = np.pi / 180


# ---------------------------------------------------------------- the relations
def test_values_and_linear_gains():
    lim = LawElement("l", "limit", ["a"], "b", {"lo": -1.0, "hi": 2.0})
    assert [lim.value([x])[0] for x in (-3, 0.5, 5)] == [-1.0, 0.5, 2.0] and lim.gains == [1.0]
    dead = LawElement("d", "deadband", ["a"], "b", {"width": 0.5})
    assert [dead.value([x])[0] for x in (-2, 0.4, 2)] == [-1.5, 0.0, 1.5] and dead.gains == [1.0]
    tab = LawElement("t", "table", ["a"], "b", {"x": [-1, 0, 1, 2], "y": [-1, 0, 3, 4]})
    assert [tab.value([x])[0] for x in (-5, 0.5, 1.5, 9)] == [-1.0, 1.5, 3.5, 4.0]
    assert tab.gains == [pytest.approx(2.0)]              # a kink at zero: the mean of 1 and 3
    on = LawElement("t", "table", ["a"], "b", {"x": [-1, 0, 1, 2], "y": [-1, 0, 3, 4], "extend": True})
    assert on.value([9])[0] == pytest.approx(11.0) and on.value([-5])[0] == pytest.approx(-5.0)
    sc = LawElement("s", "scale", ["a", "z"], "b", {"x": [0, 10], "y": [2.0, 1.0]})
    assert sc.value([3.0, 5.0])[0] == pytest.approx(4.5) and sc.gains == [2.0, 0.0]
    pr = LawElement("p", "product", ["a", "z"], "b", {"k": 2.0})
    assert pr.value([3.0, 5.0])[0] == 30.0 and pr.gains == [0.0, 0.0]
    assert LawElement("d", "deadband", ["a"], "b", {"width": 0.5}, slope=0.0).gains == [0.0]


def test_derivatives_are_those_of_the_values():
    es = [LawElement("s", "scale", ["a", "z"], "b", {"x": [-9, 0, 9], "y": [2.0, 1.0, 5.0]}),
          LawElement("p", "product", ["a", "z"], "b", {"k": 2.0}),
          LawElement("t", "table", ["a"], "b", {"x": [-9, 0, 9], "y": [2.0, 0.0, 5.0]})]
    for e in es:
        d = np.array([1.3, 2.1])[:len(e.inputs)]
        for i, g in enumerate(e.value(d)[1]):
            h = np.zeros(d.size)
            h[i] = 1e-6
            assert (e.value(d + h)[0] - e.value(d - h)[0]) / 2e-6 == pytest.approx(g, rel=1e-6)


@pytest.mark.parametrize("kind,ins,p,word", [
    ("limit", ["a"], {"lo": 1.0, "hi": 2.0}, "must contain 0"),
    ("deadband", ["a"], {"width": 0.0}, "above 0"),
    ("table", ["a"], {"x": [0, 1], "y": [1, 2]}, "must be 0 there"),
    ("table", ["a"], {"x": [1, 0], "y": [0, 2]}, "must increase"),
    ("scale", ["a"], {"x": [0, 1], "y": [1, 2]}, "2 input"),
    ("gain", ["a"], {}, "one of")])
def test_wrong_elements_are_refused(kind, ins, p, word):
    with pytest.raises(ValueError, match=word):
        LawElement("e", kind, ins, "b", p)


def test_solve_with_feedthrough_is_the_root_of_the_relations():
    """Two commands with bounds and four elements, all coupled by a small direct feed-through."""
    rng = np.random.default_rng(3)
    law = [LawElement("l", "limit", ["a"], "b", {"lo": -0.5, "hi": 0.3}),
           LawElement("d", "deadband", ["a"], "b", {"width": 0.2}),
           LawElement("s", "scale", ["a", "z"], "b", {"x": [-1, 0, 1], "y": [2.0, 1.0, 0.0]}),
           LawElement("p", "product", ["a", "z"], "b", {"k": 0.7})]
    h = Held(["c1", "c2"], [0.6, np.inf], None, law)
    assert h.n == 6 and len(h.outputs) == 8
    seen = np.zeros(6, bool)
    for _ in range(200):
        c, D = rng.normal(size=8), 0.05 * rng.normal(size=(8, 6))
        lo, hi = -h.limit, h.limit
        w, d, held = h.solve(c, D, lo, hi)
        x = c + D @ w
        f = [np.clip(x[0], -0.6, 0.6), x[1], np.clip(x[2], -0.5, 0.3), np.sign(x[3]) * max(abs(x[3]) - 0.2, 0),
             np.interp(x[5], [-1, 0, 1], [2, 1, 0]) * x[4], 0.7 * x[6] * x[7]]
        assert np.allclose(w, f, atol=1e-10)
        assert np.allclose(d, x[[0, 1, 2, 3, 4, 6]], atol=1e-10)
        assert list(held) == [abs(x[0]) > 0.6, False, not -0.5 <= x[2] <= 0.3, abs(x[3]) <= 0.2, False, False]
        seen |= held
    assert seen[[0, 2, 3]].all()


# ---------------------------------------------------------------- a loop against an adaptive ODE solution
def loop(law, commands=(), **kv):
    """Unstable plant x' = x + 2 d, first-order actuator, demand c = f(-3 x + r) through the elements of ``law``."""
    plant = A.ss([[1.0]], [[2.0]], [[1.0]], [[0.0]], ["d"], ["x"], prefix="p")
    act = A.tf([1.0], [0.02, 1.0], "c__in" if commands else "c_cmd", "d", prefix="a.")
    e = A.gain(np.array([[-3.0, 1.0]]), ["x", "r"], ["e"])
    K = A.ControlLaw({"sum": e}, nonlinear=law, inputs=["x", "r"], outputs=["c_cmd"]).cut(1.0, 1.0)
    cut_in, cut_out = [q.cut_in for q in law], [o for q in law for o in q.cut_out]
    blocks = [plant, act, K]
    if commands:
        blocks.append(A.gain(1.0, "c_cmd", "c__out"))
    sys = A.connect(blocks, ["r"] + (["c__in"] if commands else []) + cut_in,
                    ["x", "d"] + (["c__out"] if commands else []) + cut_out)
    t = np.linspace(0, 4, 16001)
    return t, A.simulate_limited(sys, t, np.where(t < 0.3, 2.0 * t, 0.6), list(commands), law=law, **kv)


def ode(f, t):
    def g(s, z):
        ref = 2.0 * s if s < 0.3 else 0.6
        return [z[0] + 2 * z[1], (f(-3 * z[0] + ref, z[0]) - z[1]) / 0.02]
    return solve_ivp(g, (0, 4), [0, 0], t_eval=t[::80], rtol=1e-9, atol=1e-11, max_step=1e-3).y[0]


CASES = {
    "limit": (["e"], {"lo": -0.14, "hi": 0.05}, lambda e, x: np.clip(e, -0.14, 0.05)),
    "deadband": (["e"], {"width": 0.05}, lambda e, x: np.sign(e) * max(abs(e) - 0.05, 0)),
    "table": (["e"], {"x": [-1, -0.1, 0, 0.1, 1], "y": [-1.4, -0.2, 0, 0.2, 1.4]},
              lambda e, x: np.interp(e, [-1, -0.1, 0, 0.1, 1], [-1.4, -0.2, 0, 0.2, 1.4])),
    "scale": (["e", "x"], {"x": [0, 0.5], "y": [1.0, 2.0]}, lambda e, x: np.interp(x, [0, 0.5], [1, 2]) * e),
}


@pytest.mark.parametrize("kind", list(CASES))
def test_loop_equals_a_fine_ode_solution(kind):
    ins, p, f = CASES[kind]
    t, r = loop([LawElement("n", kind, ins, "c_cmd", dict(p))])
    x = ode(f, t)
    assert np.max(np.abs(x)) > 0.05
    assert np.allclose(r["y"][::80, 0], x, atol=2e-4 * max(1, np.max(np.abs(x))))
    if kind in ("limit", "deadband"):
        assert 0 < np.mean(r["saturated"]) < 1


def test_product_in_the_loop():
    """demand = e + k e x: a product in parallel with the direct path."""
    law = [LawElement("n", "product", ["e", "x"], "q", {"k": 1.5}),
           LawElement("s", "table", ["m"], "c_cmd", {"x": [-9, 9], "y": [-9, 9]})]
    plant = A.ss([[1.0]], [[2.0]], [[1.0]], [[0.0]], ["d"], ["x"], prefix="p")
    act = A.tf([1.0], [0.02, 1.0], "c_cmd", "d", prefix="a.")
    K = A.ControlLaw({"sum": A.gain(np.array([[-3.0, 1.0]]), ["x", "r"], ["e"]),
                      "add": A.gain(np.array([[1.0, 1.0]]), ["e", "q"], ["m"])}, nonlinear=law, inputs=["x", "r"],
                     outputs=["c_cmd"]).cut(1.0, 1.0)
    sys = A.connect([plant, act, K], ["r"] + [q.cut_in for q in law], ["x"] + [o for q in law for o in q.cut_out])
    t = np.linspace(0, 4, 16001)
    r = A.simulate_limited(sys, t, np.where(t < 0.3, 2.0 * t, 0.6), [], law=law)
    assert np.allclose(r["y"][::80, 0], ode(lambda e, x: e + 1.5 * e * x, t), atol=2e-4)


def test_limit_element_on_the_command_is_the_actuator_limit():
    one = [LawElement("n", "limit", ["e"], "c_cmd", {"lo": -0.14, "hi": 0.14, "rate": 1.0})]
    both = [LawElement("n", "table", ["e"], "c_cmd", {"x": [-1, 1], "y": [-1, 1], "extend": True})]
    t, a = loop(one)
    _, b = loop(both, ["c"], limit=0.14, rate=1.0)
    assert a["saturated"].any()
    assert np.allclose(a["y"][:, 0], b["y"][:, 0], atol=1e-9)
    assert np.max(np.abs(np.diff(a["command"][:, 0]))) <= 1.0 * (t[1] - t[0]) * (1 + 1e-9)


# ---------------------------------------------------------------- the ase modes
PLANT = """
model ase
structure goland
symmetry symmetric
nmodes 4
damping 0.02
nchord 4
nspan 6
kmax 2.0
nk 12
density 1.225
control1 flap, goland, 0.75, 0.5, 0.8333
hinge_static_moment 0.6689
hinge_inertia 0.2548
station1 root, 0.0, 0.01, 0.0, 0.0, 1.0, 0.0
actuator1 flap, 2, 20.0, 0.7
sensor1 root_bending, load, station=root, comp=mx, method=mdm
velocity 100
velocities 40, 250, 6
plots false
animation false
"""
GAIN = "element1 k, gain, k=-2.0e-6, in=root_bending, out=u\n"
GLA = "mode gla\ngust_amplitude 5.0\ngust_gradients 5, 30, 2\nt_end 0.8\ndt 1.0e-3\n"
PULSE = "mode response\nresponse_input table\nresponse_table 0, 0, 0.01, 0.02, 0.11, 0.02, 0.12, 0\nt_end 0.8\ndt 1.0e-3\n"
FORCE = "mode force\nload1 node=21 dof=fz shape=step amp=2000 t0=0.0\nt_end 0.6\ndt 1.0e-3\n"
WORST = "mode matched_filter\nmatched_loads root.Mx\n"
ONE = "element2 n, limit, max=%s, in=u, out=flap_cmd\n"
DIRECT = "element1 k, gain, k=-2.0e-6, in=root_bending, out=flap_cmd\n"
KEY = "root.Mx.fsm"


def run(tmp_path, name, text):
    cfg = tmp_path / f"{name}.txt"
    cfg.write_text(f"{text}\noutput_dir out_{name}\n", encoding="utf-8")
    run_config(str(cfg), verbose=False)
    out = tmp_path / f"out_{name}"
    s = read_result(out / "results.txt")
    assert s["status"] == "ok", s["error"]
    return s["summary"], out


def series(path):
    d = read_result(path)
    return {k: np.asarray(x) for k, x in d["series"].items()}


def law_row(s, name="n"):
    return s["law_nonlinear"][name]


def test_gust_with_a_limit_in_the_law(tmp_path):
    rad = f"{1.0 * DEG:.12g}"
    a, _ = run(tmp_path, "act", PLANT + GLA + DIRECT + "actuator_limit 1.0\n")
    b, _ = run(tmp_path, "law", PLANT + GLA + GAIN + ONE % rad)
    w, _ = run(tmp_path, "wide", PLANT + GLA + GAIN + ONE % 100)
    assert a["limited_by"] == "actuator limits" and b["limited_by"] == "nonlinear control elements"
    assert "actuator_limits" not in b and "law_nonlinear" not in a
    for p, q, r in zip(a["gla"]["rows"], b["gla"]["rows"], w["gla"]["rows"]):
        assert q[f"{KEY}:limited"] == pytest.approx(p[f"{KEY}:limited"], rel=1e-6)
        assert q[f"{KEY}:closed"] == pytest.approx(p[f"{KEY}:closed"], rel=1e-9)
        assert r[f"{KEY}:limited"] == pytest.approx(r[f"{KEY}:closed"], rel=1e-4)
    f = law_row(b)
    assert f["type"] == "limit" and f["output_peak"] == pytest.approx(DEG, rel=1e-6) and f["input_peak"] > DEG
    assert 0 < f["time_share"] < 1 and law_row(w)["time_share"] == 0


def test_dead_band_and_scaled_gain_between_open_and_closed(tmp_path):
    """No output below the band: open loop when the band is never left; the gain that falls to zero does the same."""
    a, _ = run(tmp_path, "db", PLANT + GLA + GAIN + "element2 n, deadband, width=9, in=u, out=flap_cmd\n")
    b, _ = run(tmp_path, "sc", PLANT + GLA + GAIN + "sensor2 tip, disp, at=0.6035, 5.79, 0.0, dir=0, 0, 1\n"
               "element2 n, scale, x=-0.05, 0, 0.05, f=0, 1, 0, in=u, tip, out=flap_cmd\n")
    for r in a["gla"]["rows"]:
        assert r[f"{KEY}:limited"] == pytest.approx(r[f"{KEY}:open"], rel=1e-6) and r[f"{KEY}:closed"] < r[f"{KEY}:open"]
    assert law_row(a)["time_share"] == 1
    for r in b["gla"]["rows"]:
        assert r[f"{KEY}:closed"] < r[f"{KEY}:limited"] < 1.02 * r[f"{KEY}:open"]


def test_actuator_limits_and_a_nonlinear_law_together(tmp_path):
    s, _ = run(tmp_path, "both", PLANT + GLA + GAIN + ONE % (1.5 * DEG) + "actuator_limit 1.0\n")
    a, _ = run(tmp_path, "act", PLANT + GLA + DIRECT + "actuator_limit 1.0\n")
    assert "actuator limits" in s["limited_by"] and "nonlinear control elements" in s["limited_by"]
    assert "flap" in s["actuator_limits"]
    for p, q in zip(a["gla"]["rows"], s["gla"]["rows"]):   # the tighter limit decides
        assert q[f"{KEY}:limited"] == pytest.approx(p[f"{KEY}:limited"], rel=1e-6)


def test_response_through_the_element(tmp_path):
    s, _ = run(tmp_path, "r", PLANT + PULSE + "response_signal u\n" + GAIN + ONE % (0.5 * DEG))
    w, _ = run(tmp_path, "rw", PLANT + PULSE + "response_signal u\n" + GAIN + ONE % 100)
    d, _ = run(tmp_path, "rd", PLANT + PULSE + "response_signal flap_cmd\n" + GAIN + ONE % 100)
    assert law_row(s)["output_peak"] == pytest.approx(0.5 * DEG, rel=1e-6)
    assert law_row(w)["input_peak"] > 0.015 and law_row(d)["time_share"] == 0


def test_force_and_worst_gust(tmp_path):
    rad = 0.3 * DEG
    a, _ = run(tmp_path, "fa", PLANT + FORCE + DIRECT + "actuator_limit 0.3\n")
    b, _ = run(tmp_path, "fb", PLANT + FORCE + GAIN + ONE % f"{rad:.12g}")
    x, y = a["force"]["outputs"][KEY], b["force"]["outputs"][KEY]
    assert y["limited"] == pytest.approx(x["limited"], rel=1e-6) and y["closed"] < y["limited"]
    a, _ = run(tmp_path, "ma", PLANT + WORST + DIRECT + "actuator_limit 0.3\n")
    b, _ = run(tmp_path, "mb", PLANT + WORST + GAIN + ONE % f"{rad:.12g}")
    x, y = a["matched_filter"][KEY], b["matched_filter"][KEY]
    assert y["peak_limited"] == pytest.approx(x["peak_limited"], rel=1e-6) and y["peak_limited"] > y["peak"]
    assert law_row(b)["time_share"] > 0


def test_with_freeplay_in_the_hinge(tmp_path):
    hinge = "hinge_dof flap\nhinge_frequency 15\nnonlinear1 freeplay control=flap gap=0.5\n"
    plant = PLANT.replace("method=mdm", "method=fsm")      # the internal load of the nominal stiffness has no gap
    a, _ = run(tmp_path, "ha", plant + GLA + DIRECT + hinge)
    w, _ = run(tmp_path, "hw", plant + GLA + GAIN + ONE % 100 + hinge)
    n, _ = run(tmp_path, "hn", plant + GLA + GAIN + ONE % (0.3 * DEG) + hinge)
    for p, q, r in zip(a["gla"]["rows"], w["gla"]["rows"], n["gla"]["rows"]):
        assert q[f"{KEY}:closed"] == pytest.approx(p[f"{KEY}:closed"], rel=1e-6)
        assert q[f"{KEY}:limited"] == pytest.approx(p[f"{KEY}:closed"], rel=1e-3)
        assert abs(r[f"{KEY}:limited"] - p[f"{KEY}:closed"]) > 1e-3 * p[f"{KEY}:closed"]
    assert 0 < law_row(n)["time_share"] < 1 and law_row(w)["time_share"] == 0


# ---------------------------------------------------------------- checks before the run
def found(text):
    return {d.code: d for d in resolve(parse_text(text))[1].diagnostics if d.severity.name != "INFO"}


def test_checks():
    ok = PLANT + GLA + GAIN + ONE % 0.02
    assert not {c for c, d in found(ok).items() if d.severity.name == "ERROR"}
    for bad, word in ((ONE % 0, "above 0"), ("element2 n, limit, in=u, out=flap_cmd\n", "required"),
                      ("element2 n, table, x=0, 1, y=1, 2, in=u, out=flap_cmd\n", "must be 0 there"),
                      ("element2 n, scale, x=0, 1, f=1, 2, in=u, out=flap_cmd\n", "input"),
                      ("element2 n, product, in=u, u, out=flap_cmd\n", "different")):
        d = [d for d in resolve(parse_text(PLANT + GLA + GAIN + bad))[1].diagnostics if d.severity.name == "ERROR"]
        assert d and any(word in f"{x.message} {x.hint}" for x in d), (bad, [x.message for x in d])
    all_codes = lambda t: {d.code for d in resolve(parse_text(t))[1].diagnostics}   # noqa: E731
    assert "CFG-ASE-027" in all_codes(PLANT + "mode margins\n" + GAIN + ONE % 0.02)
    assert "CFG-ASE-027" not in all_codes(ok)


def test_linear_modes_use_the_linear_gain(tmp_path):
    """Turbulence with slope 0.5 on the element = the same law with half the gain."""
    turb = "mode turbulence\nturbulence_length 762\nturbulence_intensity 10\n"
    a, _ = run(tmp_path, "ta", PLANT + turb + GAIN + "element2 n, limit, max=0.01, slope=0.5, in=u, out=flap_cmd\n")
    b, _ = run(tmp_path, "tb", PLANT + turb + DIRECT.replace("-2.0e-6", "-1.0e-6"))
    x, y = (s["turbulence"]["outputs"][KEY] for s in (a, b))
    assert x["design_closed"] == pytest.approx(y["design_closed"], rel=1e-9)
    assert x["design_closed"] < x["design_open"]
