"""Nonlinear elements (rows nonlinearN) in the transient route: model transient / force and eject."""
import numpy as np
import pytest

from flaap.io.results_txt import read_result
from flaap.launcher import run_config
from flaap.launcher.parser import parse_text
from flaap.launcher.specs import resolve

WING = """
model transient
structure goland
symmetry symmetric
nmodes 4
damping 0.0
nchord 4
nspan 6
kmax 2.0
nk 12
density 1.225
control1 aileron, goland, 0.75, 0.5, 0.8333
hinge_dof aileron
hinge_frequency 10.0
control_mass 3.7
station1 root, 0.0, 0.05, 0.0, 0.0, 1.0, 0.0
"""
PULSE = "mode force\nload1 node=21 dof=fz shape=half_sine amp=2000 t0=0.0 dur=0.05 name=pulse\n"
EJECT = """
mode eject
store_node 11
store_mass 250.0
store_cg 0.10, 0.0, -0.30
store_inertia 4.0, 60.0, 60.0
store_in_model false
release_time 0.05
load1 node=11 dof=fz shape=table t0=0.05 points=0,0,0.005,30000,0.035,30000,0.05,0 name=ejector
"""
FREEPLAY = "nonlinear1 freeplay control=aileron gap=0.5\n"


def run(tmp_path, name, text, ok=True):
    cfg = tmp_path / f"{name}.txt"
    cfg.write_text(f"{text}\noutput_dir out_{name}\n", encoding="utf-8")
    try:
        run_config(str(cfg))
    except Exception:
        if ok:
            raise
    out = tmp_path / f"out_{name}"
    s = read_result(out / "results.txt")
    if not ok:
        return s, out
    assert s["status"] == "ok", s["error"]
    return s["summary"], out


def series(out):
    d = read_result(out / "timehist_transient.txt")
    return np.asarray(d["t"]), {k: np.asarray(x) for k, x in d["series"].items()}


def codes(text):
    return {d.code for d in resolve(parse_text(text))[1].diagnostics if d.severity.name in ("ERROR", "WARNING")}


@pytest.mark.parametrize("loads", [PULSE, EJECT], ids=["force", "eject"])
def test_element_without_a_kink_is_the_linear_run(tmp_path, loads):
    """A bilinear spring with the same stiffness inside and outside: the run without the element."""
    base = WING + loads + "velocity 60\nt_end 0.5\ndt 1.0e-3\n"
    s0, o0 = run(tmp_path, "lin", base)
    s1, o1 = run(tmp_path, "nl", base + "nonlinear1 bilinear control=aileron gap=0.5 inner=1.0\n")
    _, a = series(o0)
    _, b = series(o1)
    assert {k.rsplit(".", 1)[1] for k in a if k not in b and not k.startswith("eta:")} <= {"mdm", "mam"}
    common = [k for k in a if k in b and not k.startswith("eta:")]
    assert any(k.startswith("disp:") for k in common) and "root.Mx.fsm" in common
    for k in common:
        assert np.allclose(a[k], b[k], rtol=0, atol=1e-7 * max(np.abs(a[k]).max(), 1e-12)), k
        if k + ":linear" in b:
            assert np.allclose(a[k], b[k + ":linear"], rtol=0, atol=1e-7 * max(np.abs(a[k]).max(), 1e-12)), k
    assert np.allclose(b["element:aileron"], b["element:aileron:linear"], atol=1e-6)


def test_pulse_ends_in_the_limit_cycle_of_the_freeplay_route(tmp_path):
    s, out = run(tmp_path, "tr", WING + PULSE + FREEPLAY + "velocity 60\nt_end 30.0\n")
    f, _ = run(tmp_path, "fp", WING.replace("model transient", "model freeplay").replace("station1 root, 0.0, 0.05, 0.0, "
               "0.0, 1.0, 0.0\n", "") + "mode time\n" + FREEPLAY + "velocity 60\nt_end 8.0\n")
    r = s["element_response"][0]
    assert r["after_load"] == "steady oscillation" and s["response_decayed"] is False
    assert s["max_real_root"] < 0 < s["max_real_root_gap"]
    ref = f["lco"]
    assert r["after_load_amplitude"] == pytest.approx(ref["amplitude_deg"], rel=0.02)
    assert r["after_load_frequency"] == pytest.approx(ref["freq_hz"], rel=0.005)
    t, x = series(out)
    late = t > 20.0
    assert np.abs(x["disp:n21.uz:linear"][late]).max() < 0.02 * np.abs(x["disp:n21.uz"][late]).max()


def test_a_motion_that_still_settles_is_not_called_steady(tmp_path):
    s, _ = run(tmp_path, "short", WING + PULSE + FREEPLAY + "velocity 60\nt_end 8.0\n")
    r = s["element_response"][0]
    assert r["after_load"] == "still shrinking"
    assert r["after_load_amplitude_limit"] < r["after_load_amplitude"]


def test_hinge_load_follows_the_freeplay_law(tmp_path):
    s, out = run(tmp_path, "law", WING + EJECT + FREEPLAY + "velocity 60\nt_end 0.5\n")
    _, x = series(out)
    K = s["elements"][0]["K_outer"]
    y = np.radians(x["element:aileron"])
    g = np.radians(0.5)
    law = K * (np.where(y > g, y - g, 0.0) + np.where(y < -g, y + g, 0.0))
    assert np.allclose(x["element_load:aileron"], law, atol=1e-3 * np.abs(law).max())
    assert np.abs(law).max() > 0


def test_without_air_the_hinge_still_has_its_mass(tmp_path):
    """in_vacuo: no loads after the pulse and no damping, so the energy of the linear run stays; the element acts."""
    s, out = run(tmp_path, "vac", WING + PULSE + FREEPLAY + "in_vacuo true\nt_end 0.5\n")
    assert s["in_vacuo"] is True and s["element_events"] > 4
    _, x = series(out)
    assert np.abs(x["element:aileron"]).max() > 0.5


def test_flight_point_above_flutter_is_named(tmp_path):
    s, _ = run(tmp_path, "div", WING + PULSE + FREEPLAY + "velocity 260\nt_end 20\n", ok=False)
    assert s["status"] != "ok" and s["error_field"] == "velocity" and "grows without limit" in s["error"]


def test_preflight(tmp_path):
    base = WING + PULSE + "velocity 60\n"
    assert not {c for c in codes(base + FREEPLAY) if "NL" in c or "KEY" in c or "HINGE" in c}
    assert "CFG-NL-022" in codes(base + "nonlinear1 freeplay control=aileron gap=0.5 initial=1.0\n")
    assert codes(base.replace("hinge_dof aileron\n", "") + FREEPLAY) - codes(base.replace("hinge_dof aileron\n", ""))
