"""Pilot control commands (rows commandN) in the applied-force / ejection runs of transient and ase."""
import re
from pathlib import Path

import numpy as np
import pytest

from flaap.io.results_txt import read_result
from flaap.launcher import run_config
from flaap.launcher.parser import parse_text
from flaap.launcher.specs import resolve

ROOT = Path(__file__).resolve().parents[1]
GOLAND = """
structure goland
symmetry symmetric
nmodes 6
damping 0.02
nchord 6
nspan 10
kmax 2.0
nk 15
density 1.225
velocity 100
control1 flap, goland, 0.75, 0.5, 0.8333
hinge_static_moment 0.6689
hinge_inertia 0.2548
station1 root, 0.0, 0.01, 0.0, 0.0, 1.0, 0.0
t_end 0.6
dt 0.001
plots false
"""
# the same second-order actuator in both routes: 20 Hz, damping 0.7 as a0 / (s^3 + ...) with a far third pole
W, Z, FAR = 2 * np.pi * 20.0, 0.7, 4000.0
THIRD = f"{W**2 * FAR:.10g}, {W**2 + 2 * Z * W * FAR:.10g}, {2 * Z * W + FAR:.10g}"
LOAD = "load1 name=tip node=21 dof=fz shape=half_sine amp=4000 t0=0.05 dur=0.05\n"
CMD = "command1 control=flap shape=half_sine amp=2 t0=0.1 dur=0.2\n"


def run(tmp, name, text, hist):
    cfg = tmp / f"{name}.txt"
    cfg.write_text(text, encoding="utf-8")
    run_config(str(cfg), output_dir=str(tmp / name), verbose=False)
    res = read_result(tmp / name / "results.txt")
    assert res["status"] == "ok", res.get("error")
    return res["summary"], read_result(tmp / name / hist)


def transient(tmp, name, rows, mode="force"):
    return run(tmp, name, f"model transient\nmode {mode}\n{GOLAND}{rows}", "timehist_transient.txt")


def ase(tmp, name, rows):
    return run(tmp, name, f"model ase\nmode force\n{GOLAND}{rows}", "timehist_force.txt")


def col(h, key):
    return np.asarray(h["series"][key], float)


@pytest.fixture(scope="module")
def base(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("cmd")
    act = f"actuator {THIRD}\n"
    return tmp, {"load": transient(tmp, "load", LOAD), "cmd": transient(tmp, "cmd", CMD + act),
                 "both": transient(tmp, "both", LOAD + CMD + act)}


def test_load_and_command_superpose(base):
    _, r = base
    for k in ("root.Mx.fsm", "root.Fz.fsm", "disp:n21.uz"):
        k = next(x for x in r["both"][1]["series"] if x.startswith(k))
        both = col(r["both"][1], k)
        parts = col(r["load"][1], k) + col(r["cmd"][1], k) if k in r["cmd"][1]["series"] else None
        if parts is None:
            continue
        assert np.abs(both - parts).max() < 2e-5 * np.abs(both).max(), k


def test_command_reaches_the_control_through_its_actuator(base):
    _, r = base
    s, h = r["cmd"]
    cmd, d, t = col(h, "flap command [deg]"), col(h, "flap [deg]"), np.asarray(h["t"], float)
    assert cmd.max() == pytest.approx(2.0, rel=1e-6)
    lag = t[d.argmax()] - t[cmd.argmax()]
    assert lag == pytest.approx(2 * Z / W, rel=0.15)                      # delay of a 2nd-order lag well above the pulse
    assert s["peak_controls_deg"]["flap"] == pytest.approx(d.max(), rel=1e-4)
    row = s["commands"][0] if isinstance(s["commands"], list) else s["commands"]["1"]
    assert (row["control"], row["unit"], row["amplitude"]) == ("flap", "deg", 2.0)
    assert "flap command [deg]" not in r["load"][1]["series"]


def test_ase_without_feedback_is_the_transient_run(base):
    tmp, r = base
    law = "sensor1 tip, acc, at=0.6, 6.0, 0.0\nelement1 k, gain, k=0.0, in=tip, out=flap_cmd\n"
    _, h = ase(tmp, "law0", LOAD + CMD + law + "actuator1 flap, 2, 20.0, 0.7\n")
    want = col(r["both"][1], "root.Mx.fsm")
    for tail in ("open loop", "closed loop"):
        got = col(h, f"root.Mx.fsm:{tail}")
        assert np.abs(got - want).max() < 3e-3 * np.abs(want).max()
    assert np.abs(col(h, "flap:closed loop")).max() == pytest.approx(np.abs(col(h, "flap:open loop")).max(), rel=1e-9)


def test_control_inertia_as_in_the_frequency_response(tmp_path):
    """A long 5 Hz command settles on the frequency response to the same flap rotation.  The static moment is large
    (20 kg m) so that a run that leaves out the inertia of the moving flap is far off."""
    f = 5.0
    text = GOLAND.replace("t_end 0.6", "t_end 4").replace("hinge_static_moment 0.6689", "hinge_static_moment {}")
    tt = np.arange(0.0, 4.0001, 0.004)
    points = ",".join(f"{a:.3f},{b:.6g}" for a, b in zip(tt, 2.0 * np.sin(2 * np.pi * f * tt)))
    row = f"response_nodes 21\nactuator {THIRD}\ncommand1 control=flap shape=table points={points}\n"

    def per_degree(s):
        _, h = run(tmp_path, f"t{s}", f"model transient\nmode force\n{text.format(s)}{row}", "timehist_transient.txt")
        t = np.asarray(h["t"], float)
        last = t > 3.0                                                       # five periods, the start has died out
        w = 2 * np.pi * f * t[last]
        A = np.c_[np.cos(w), np.sin(w), np.ones(w.size)]
        amp = {k: np.hypot(*np.linalg.lstsq(A, col(h, k)[last], rcond=None)[0][:2])
               for k in ("flap [deg]", "disp:n21.uz", "root.Mx.fsm")}
        return {k: amp[k] / amp["flap [deg]"] for k in amp}

    heavy = text.format(20).replace("t_end 4", "").replace("dt 0.001", "")
    _, fr = run(tmp_path, "freq", f"model transient\nmode frequency\n{heavy}response_nodes 21\n"
                f"frequency_list {f}\nload1 control=flap amp=1.0 phase=0 name=flap\n", "freqresp.txt")
    with_inertia, without = per_degree(20), per_degree(0)
    for k in ("disp:n21.uz", "root.Mx.fsm"):
        want = fr["abs"][k][0]
        assert with_inertia[k] == pytest.approx(want, rel=0.01), k
        assert without[k] > 1.5 * want, k


@pytest.mark.parametrize("row, hit", [("load1 node=21 dof=fz shape=step amp=10 name=a", True),
                                      ("command1 control=flap shape=step amp=1 name=a", False)])
def test_control_inertia_without_a_moving_control_is_reported(row, hit):
    text = f"model transient\nmode force\n{GOLAND}{row}\n"
    _, rep = resolve(parse_text(text, ROOT / "x.txt"))
    said = [d for d in rep.diagnostics if d.field in ("hinge_static_moment", "hinge_inertia") and "ignored" in d.message]
    assert bool(said) is hit


def test_limits_act_on_command_plus_law(base):
    tmp, _ = base
    law = ("sensor1 tip, acc, at=0.6, 6.0, 0.0\nelement1 k, gain, k=0.0, in=tip, out=flap_cmd\n"
           "actuator1 flap, 2, 20.0, 0.7\nactuator_limit 1.0\n")
    _, h = ase(tmp, "lim", CMD + law)
    free, lim = col(h, "flap:closed loop").max(), col(h, "flap:closed loop, limited").max()
    k = np.degrees(1.0) if free < 0.1 else 1.0                                  # stored in rad or deg
    assert free * k > 1.8 and lim * k < 1.1


def test_force_effector_command(base):
    tmp, _ = base
    rows = ("effector1 name=jet node=21 dof=fz\nsensor1 tip, rate, at=0.6035, 6.096, 0.0, method=node\n"
            "element1 k, gain, k=0.0, in=tip, out=jet_cmd\nactuator1 jet, 2, 200.0, 0.7\n")
    _, h = ase(tmp, "jet", rows + "command1 control=jet shape=half_sine amp=4000 t0=0.05 dur=0.05\n")
    s, h0 = base[1]["load"]
    # a 200 Hz actuator hardly changes the 10 Hz pulse: same response as the applied force
    want = float(np.abs(col(h0, "root.Mx.fsm")).max())
    assert float(np.abs(col(h, "root.Mx.mdm:closed loop" if "root.Mx.mdm:closed loop" in h["series"] else "root.Mx.fsm:closed loop")).max()) \
        == pytest.approx(want, rel=0.15)


def codes(text):
    _, rep = resolve(parse_text(text))
    return {d.code for d in rep.diagnostics if d.severity == "error"}


@pytest.mark.parametrize("extra, code", [
    (CMD, "CFG-TRANS-011"),                                                       # no actuator
    (CMD + f"actuator {THIRD}\nin_vacuo true\n", "CFG-TRANS-011"),
    (LOAD + f"actuator {THIRD}\n", "CFG-KEY-003"),                                # actuator without a command
])
def test_rules(extra, code):
    _, rep = resolve(parse_text(f"model transient\nmode force\n{GOLAND}{extra}"))
    assert code in {d.code for d in rep.diagnostics}


def test_command_alone_is_enough():
    assert not codes(f"model transient\nmode force\n{GOLAND}{CMD}actuator {THIRD}\n")


def test_unknown_control_is_named(tmp_path):
    cfg = tmp_path / "x.txt"
    cfg.write_text(f"model transient\nmode force\n{GOLAND}command1 control=rudder amp=1 t0=0 dur=0.1 shape=half_sine\nactuator {THIRD}\n",
                   encoding="utf-8")
    _, rep = resolve(parse_text(cfg.read_text(encoding="utf-8")))
    text = " ".join(d.message for d in rep.diagnostics)
    if "rudder" not in text:
        try:
            run_config(str(cfg), output_dir=str(tmp_path / "o"), verbose=False)
        except Exception:                                                          # noqa: BLE001 - only the file counts
            pass
        text = str(read_result(tmp_path / "o" / "results.txt").get("error"))
    assert "rudder" in text


def test_example_checks():
    p = ROOT / "configs/transient/ex8/config_goland_store_ejection_flap.txt"
    text = re.sub(r"(?m)^output_dir.*$", "", p.read_text(encoding="utf-8"))
    assert not codes(text)
