"""Force effectors of the ase route (``effectorN``: jet, shaker, reaction wheel, piezo patch): an actuator whose output is a force."""
import re

import numpy as np
import pytest

from flaap.io.results_txt import read_result
from flaap.launcher import ase_routes, run_config
from flaap.launcher.parser import parse_text
from flaap.launcher.specs import resolve

L_WING, EI = 6.096, 9.77e6                       # Goland wing: semi-span [m], bending stiffness [N m^2]
WING = """
structure goland
symmetry symmetric
nmodes 6
damping 0.02
nchord 4
nspan 6
kmax 2.0
nk 12
density 1.225
station1 root, 0.0, 0.01, 0.0, 0.0, 1.0, 0.0
"""
JET = "effector1 name=jet node=21 dof=fz\nactuator1 jet, 1, 5\n"
TIP = "sensor1 tip, disp, at=0.6035, 6.096, 0.0, dir=0, 0, 1, method=node\n" \
      "sensor2 vtip, rate, at=0.6035, 6.096, 0.0, dir=0, 0, 1, method=node\n"
LAW = "element1 k1, gain, k=0.0, in=vtip, out=jet_cmd\n"
FLAP = "control1 flap, goland, 0.75, 0.5, 0.8333\nhinge_static_moment 0.6689\nhinge_inertia 0.2548\n"


def setk(text, **kw):
    for k, x in kw.items():
        text, n = re.subn(rf"(?m)^{k} .*$", f"{k} {x}", text)
        if not n:
            text += f"{k} {x}\n"
    return text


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
    return np.asarray(d["t"]), {k: np.asarray(x) for k, x in d["series"].items()}


def codes(text):
    _, rep = resolve(parse_text(text))
    return {d.code for d in rep.diagnostics if d.severity.name == "ERROR"}


def grab(monkeypatch, tmp_path, text):
    """(ase, control law, plant) as the route builds them."""
    got = {}
    monkeypatch.setattr(ase_routes, "_m_margins", lambda out, v, ase, ctl, Vs, P, **_: got.update(x=(ase, ctl, P)))
    run(tmp_path, "grab", "model ase\nmode margins\nvelocity 100\nvelocities 60, 220, 9\n" + text)
    return got["x"]


STEP = "model ase\nmode response\nvelocity 100\nresponse_signal jet_cmd\nresponse_input step\nresponse_amplitude 1000\n"


def test_steady_force_without_air(tmp_path):
    """Without air a steady tip force F gives F and F times its arm at the station and the beam deflection F L^3 / 3 EI."""
    text = setk(STEP + WING + JET + TIP + LAW, density="1e-9", damping="0.4", nmodes="12", t_end="3.0", dt="2e-3")
    s, out = run(tmp_path, "static", text)
    _, x = series(out / "timehist_response.txt")
    end = {k.split(":")[0]: y[-1] for k, y in x.items()}
    assert end["jet"] == pytest.approx(1000.0, rel=1e-9)
    assert end["root.Fz.fsm"] == pytest.approx(1000.0, rel=1e-4)
    assert end["root.Mx.fsm"] == pytest.approx(1000.0 * (L_WING - 0.01), rel=1e-4)
    # the modes carry this share of the static deflection energy, which for one force is the share of its deflection
    share = s["effector_static_completeness"]["jet"]
    assert 0.99 < share <= 1.0
    assert end["tip"] == pytest.approx(share * 1000.0 * L_WING ** 3 / (3 * EI), rel=1e-3)


def test_rate_feedback_is_a_damper(tmp_path, monkeypatch):
    """A force -c times the velocity of its own point is a damper c there: same roots as the open loop with C + c b b^T."""
    from flaap.ase import ASEModel
    c = 400.0
    ase, ctl, P = grab(monkeypatch, tmp_path, WING + setk(JET, actuator1="jet, 1, 1e6") + TIP
                       + f"element1 k1, gain, k={-c}, in=vtip, out=jet_cmd\n")
    b = P["effectors"]["jet"].b
    cl = np.linalg.eigvals(ase.closed_loop(100.0, ctl).A)
    fr = ase.flutter_freq(P["table"], [60.0, 100.0], ctl).roots
    sysm = P["sysm"]
    monkeypatch.setattr(sysm, "C", sysm.C + c * np.outer(b, b))
    damped = ASEModel(sysm, [], [], ase.rho)
    ref = np.linalg.eigvals(damped.closed_loop(100.0).A)
    osc = ref[ref.imag > 5.0]
    assert osc.size >= 6
    for r in osc:
        assert np.min(np.abs(cl - r)) < 1e-4 * abs(r)
    fd = damped.flutter_freq(P["table"], [60.0, 100.0]).roots
    np.testing.assert_allclose(np.sort_complex(fr[1]), np.sort_complex(fd[1]), rtol=1e-4)


def test_direct_margins_agree_with_the_state_space(tmp_path, monkeypatch):
    from flaap.ase_direct import DirectLoop
    ase, ctl, P = grab(monkeypatch, tmp_path, WING + JET + TIP + "element1 k1, gain, k=1000, in=vtip, out=jet_cmd\n")
    a, d = ase.cut_margins(100.0, ctl, "jet_cmd"), DirectLoop(ase, P["table"]).cut_margins(100.0, ctl, "jet_cmd")
    assert np.isfinite(a.gm_upper)
    assert d.closed_loop_stable == a.closed_loop_stable
    assert d.gm_upper_db == pytest.approx(a.gm_upper_db, abs=0.2)
    assert d.w_gm == pytest.approx(a.w_gm, rel=0.01)


def test_force_through_the_actuator_is_an_applied_force(tmp_path):
    """The open loop driven through a first-order lag is the transient route with the lagged force F0 (1 - exp(-t/tau))."""
    tau = 1 / (2 * np.pi * 5.0)
    times = "t_end 0.4\ndt 5e-4\n"
    _, a = run(tmp_path, "ase", STEP + WING + JET + TIP + LAW + times)
    t = np.linspace(0, 0.4, 401)
    pts = ",".join(f"{x:.6g},{1000 * (1 - np.exp(-x / tau)):.8g}" for x in t)
    _, b = run(tmp_path, "tr", "model transient\nmode force\nvelocity 100\nresponse_nodes 21\n" + WING + times
               + f"load1 node=21 dof=fz shape=table points={pts} name=f\n")
    ta, sa = series(a / "timehist_response.txt")
    tb, sb = series(next(b.glob("timehist_*.txt")))
    sa = {k.split(":")[0]: y for k, y in sa.items()}
    for l in ("root.Mx.fsm", "root.Fz.fsm", "root.My.fsm"):
        assert np.max(np.abs(np.interp(tb, ta, sa[l]) - sb[l])) < 3e-3 * np.max(np.abs(sb[l])), l


def test_effector_rows_add_up(tmp_path, monkeypatch):
    """Rows of one name form one effector; ``modal=`` gives the same plant as the nodes it stands for."""
    two = "effector1 name=jet node=21 dof=fz\neffector2 name=jet at=0.6,3.048,0 dir=0,0,2 amp=0.5\nactuator1 jet, 1, 5\n"
    ase, _, P = grab(monkeypatch, tmp_path, WING + two + TIP + LAW)
    f = P["effectors"]["jet"]
    phi = np.asarray(P["case"].modal.shapes)
    np.testing.assert_allclose(f.b, phi[20, 2] + 0.5 * phi[10, 2], rtol=1e-12)
    assert f.feed["root.Fz.fsm"] == pytest.approx(1.5)
    assert f.feed["root.Mx.fsm"] == pytest.approx(L_WING - 0.01 + 0.5 * (L_WING / 2 - 0.01))
    m = f"effector1 name=jet modal={','.join(repr(float(x)) for x in f.b)}\nactuator1 jet, 1, 5\n"
    ase2, _, P2 = grab(monkeypatch, tmp_path, WING + m + TIP + LAW)
    np.testing.assert_allclose(ase2.plant(100.0).A, ase.plant(100.0).A, rtol=1e-9, atol=1e-9)
    assert P2["effectors"]["jet"].unit == "" and not any(l.endswith(".fsm") for l in P2["loads"])


def test_limits_have_the_unit_of_each_actuator(tmp_path):
    """Degrees for the flap, newtons for the jet."""
    law = "element1 k1, gain, k=-3000, in=vtip, out=jet_cmd\nelement2 k2, gain, k=-2, in=vtip, out=flap_cmd\n"
    s, _ = run(tmp_path, "lim", setk(STEP, response_amplitude="5000") + WING + FLAP
               + "effector1 name=jet node=21 dof=fz\nactuator1 flap, 2, 20, 0.7\nactuator2 jet, 1, 10\n" + TIP + law
               + "actuator_limit 2, 500\nactuator_rate_limit 90, 1e6\nt_end 0.5\ndt 1e-3\n")
    a = s["actuator_limits"]
    assert a["jet"]["force_peak_N"] == pytest.approx(500.0, rel=1e-6) and a["jet"]["demand_peak_N"] > 500.0
    assert a["jet"]["limit_N"] == 500.0 and a["jet"]["rate_limit_N_s"] == 1e6
    assert a["flap"]["deflection_peak_deg"] < 2 * 1.06 and a["flap"]["limit_deg"] == pytest.approx(2.0)
    assert "deflection_peak_deg" not in a["jet"] and "force_peak_N" not in a["flap"]


def test_checks():
    base = "model ase\nmode margins\nvelocity 100\n" + WING + TIP
    assert not codes(base + JET + LAW)
    assert "CFG-ASE-001" in codes(base + "effector1 name=jet node=21\n" + LAW)
    assert "CFG-ASE-025" in codes(base + FLAP + JET.replace("name=jet", "name=flap").replace("jet, 1", "flap, 1")
                                  + LAW.replace("jet", "flap"))
    assert codes(base + JET + LAW.replace("jet_cmd", "nozzle_cmd"))
    noamp = STEP.replace("response_amplitude 1000\n", "")
    assert "CFG-ASE-011" in codes(noamp + WING + TIP + JET + LAW)


def test_clamped_node_is_an_input_error(tmp_path):
    cfg = tmp_path / "c.txt"
    cfg.write_text("model ase\nmode margins\nvelocity 100\n" + WING + JET.replace("node=21", "node=1") + TIP + LAW
                   + "output_dir out_c\n", encoding="utf-8")
    run_config(str(cfg), verbose=False)
    r = read_result(tmp_path / "out_c" / "results.txt")
    assert r["status"] != "ok" and r["error_field"] == "effector1" and "moves none" in str(r["error"])
