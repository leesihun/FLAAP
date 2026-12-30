"""Nonlinear elements and hinge degrees of freedom inside the closed aeroservoelastic loop."""
import numpy as np
import pytest

from flaap.io.results_txt import read_result
from flaap.launcher import run_config
from flaap.launcher.parser import parse_text
from flaap.launcher.specs import resolve

COMMON = """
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
sensor1 root_bending, load, station=root, comp=mx, method=fsm
sensor2 tip_acc, acc, at=0.6035, 5.79, 0.0, dir=0, 0, 1
feedback_gains -2.0e-6, 0.0
velocity 100
velocities 40, 250, 8
plots false
"""
GLA = COMMON + "mode gla\ngust_amplitude 5.0\ngust_gradients 5, 30, 2\nt_end 1.0\ndt 1.0e-3\n"
STIFF = "hinge_dof flap\nhinge_frequency 800\n"
SOFT = "hinge_dof flap\nhinge_frequency 15\n"
GAP = SOFT + "nonlinear1 freeplay control=flap gap=0.5\n"


def run(tmp_path, name, text):
    cfg = tmp_path / f"{name}.txt"
    cfg.write_text(f"{text}\noutput_dir out_{name}\n", encoding="utf-8")
    run_config(str(cfg), verbose=False)
    s = read_result(tmp_path / f"out_{name}" / "results.txt")
    assert s["status"] == "ok", s["error"]
    return s["summary"]


def codes(text):
    return {d.code for d in resolve(parse_text(text))[1].diagnostics if d.severity.name in ("ERROR", "WARNING")}


def numbers(x, key=""):
    """{path: value} of the numbers in a nested result."""
    if isinstance(x, dict):
        return {p: v for k, y in x.items() for p, v in numbers(y, f"{key}/{k}").items()}
    if isinstance(x, (list, tuple)):
        return {p: v for i, y in enumerate(x) for p, v in numbers(y, f"{key}/{i}").items()}
    return {key: float(x)} if isinstance(x, (int, float)) and not isinstance(x, bool) else {}


def gust_peaks(s):
    return {p: v for p, v in numbers(s["gla"]["rows"]).items() if "root." in p and "reduction" not in p}


@pytest.fixture(scope="module")
def gla(tmp_path_factory):
    d = tmp_path_factory.mktemp("gla")
    return {n: run(d, n, GLA + t) for n, t in {"direct": "", "stiff": STIFF, "soft": SOFT, "gap": GAP}.items()}


def test_stiff_hinge_is_the_directly_driven_control(gla):
    a, b = gust_peaks(gla["direct"]), gust_peaks(gla["stiff"])
    assert a and set(a) <= set(b)
    for k, x in a.items():
        assert b[k] == pytest.approx(x, rel=5e-3), k
    assert gla["stiff"]["max_real_root"] == pytest.approx(gla["direct"]["max_real_root"], rel=2e-3)


def test_gap_acts_in_the_loop(gla):
    s = gla["gap"]
    e = s["element_response"][0]
    assert s["element_events"] > 0
    assert max(abs(e["max"]), abs(e["min"])) > max(abs(e["max_linear"]), abs(e["min_linear"]))
    assert abs(e["load_max"]) < abs(e["load_max_linear"]) or abs(e["load_min"]) < abs(e["load_min_linear"])


def test_linear_columns_of_the_gap_run_are_the_run_without_gap(gla):
    nl, lin = gust_peaks(gla["gap"]), gust_peaks(gla["soft"])
    pairs = [(k, k.replace(":closed_linear", ":closed")) for k in nl if k.endswith(":closed_linear")]
    assert pairs
    for a, b in pairs:
        assert nl[a] == pytest.approx(lin[b], rel=1e-6), a


def test_tiny_gap_gives_the_linear_loop(tmp_path):
    s = run(tmp_path, "tiny", GLA + SOFT + "nonlinear1 freeplay control=flap gap=1e-5\n")
    e = s["element_response"][0]
    assert e["max"] == pytest.approx(e["max_linear"], abs=2e-3)
    assert e["load_max"] == pytest.approx(e["load_max_linear"], rel=1e-2, abs=0.1)


def test_limits_and_gap_act_together(tmp_path, gla):
    s = run(tmp_path, "both", GLA + GAP + "actuator_limit 0.5\nactuator_rate_limit 20\n")
    lim = s["actuator_limits"]
    assert lim["flap"]["demand_peak_deg"] > 0.5
    assert lim["flap"]["limited_time_share"] > 0
    assert s["element_response"][0]["max"] != pytest.approx(gla["gap"]["element_response"][0]["max"], rel=1e-3)


def test_response_mode(tmp_path):
    s = run(tmp_path, "step", COMMON + GAP + "mode response\nresponse_signal flap_cmd\nresponse_input step\n"
                              "response_amplitude 2.0\nt_end 1.0\ndt 1.0e-3\n")
    e = s["element_response"][0]
    assert max(abs(e["max"]), abs(e["min"])) >= 0.5                    # the flap leaves the gap
    assert np.isfinite(s["max_real_root_gap"])


def test_matched_filter_replays_the_worst_gust(tmp_path):
    s = run(tmp_path, "mf", COMMON + GAP + "mode matched_filter\nmatched_loads root.Mx\n"
                            "actuator_limit 3\nactuator_rate_limit 60\n")
    r = next(iter(s["matched_filter"].values()))
    assert r["peak_nonlinear"] != pytest.approx(r["peak"], rel=1e-5)
    assert r["peak_limited"] > r["peak_nonlinear"]                      # a limited actuator relieves less
    assert "with the actuator limits" in s["element_case"]


def test_actuator_must_be_proper_twice():
    """The hinge spring needs the acceleration-free position of the actuator: two more poles than zeros."""
    bad = GLA.replace("actuator1 flap, 2, 20.0, 0.7", "actuator1 flap, tf, num=100, den=1, 100")
    assert "CFG-ASE-018" in codes(bad + SOFT)
    assert "CFG-ASE-018" not in codes(bad)
    assert "CFG-ASE-018" not in codes(GLA + SOFT)
