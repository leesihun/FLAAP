"""Actuator deflection and rate limits of the closed-loop responses (ASE modes gla / response)."""
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from flaap import ase as A
from flaap import launcher
from flaap.launcher.main import preflight
from flaap.io.results_txt import read_result

CFG = Path(__file__).resolve().parents[1] / "configs" / "ase"


def test_rate_limited_sine_becomes_a_triangle():
    """Far above the rate limit the limited command is a triangle wave of slope R (amplitude R T / 4)."""
    sys = A.gain(np.array([[1.0]]), ["r"], ["c__out"])
    sys = A.StateSpace(np.zeros((1, 1)) - 1.0, np.zeros((1, 2)), np.zeros((1, 1)), np.array([[1.0, 0.0]]), ["x"],
                       ["r", "c__in"], ["c__out"])
    T, R = 0.5, 1.0
    t = np.linspace(0, 20 * T, 40001)
    r = A.simulate_limited(sys, t, 10.0 * np.sin(2 * np.pi * t / T), ["c"], None, R)
    w = r["command"][t > 19 * T, 0]                 # one period: the start offset decays slowly
    assert (w.max() - w.min()) / 2 == pytest.approx(R * T / 4, rel=1e-2)
    assert np.abs(np.diff(r["command"][:, 0])).max() <= R * (t[1] - t[0]) * (1 + 1e-9)


def test_saturated_loop_equals_a_fine_ode_solution():
    """Unstable plant x' = x + 2 u, first-order actuator, demand -3 x, |command| <= 0.4: against an adaptive ODE."""
    plant = A.ss([[1.0]], [[2.0]], [[1.0]], [[0.0]], ["d"], ["x"], prefix="p")
    act = A.tf([1.0], [0.02, 1.0], "c__in", "d", prefix="a.")
    law = A.gain(np.array([[-3.0, 1.0]]), ["x", "r"], ["c__out"])
    sys = A.connect([plant, act, law], ["r", "c__in"], ["x", "c__out"])
    t = np.linspace(0, 4, 8001)
    r = A.simulate_limited(sys, t, np.where(t < 0.3, 2.0 * t, 0.6), ["c"], 0.4)

    def f(s, z):
        ref = 2.0 * s if s < 0.3 else 0.6
        c = np.clip(-3 * z[0] + ref, -0.4, 0.4)
        return [z[0] + 2 * z[1], (c - z[1]) / 0.02]
    o = solve_ivp(f, (0, 4), [0, 0], t_eval=t[::80], rtol=1e-9, atol=1e-11, max_step=1e-3)
    assert r["saturated"].any() or np.abs(r["demand"]).max() <= 0.4
    assert np.allclose(r["y"][::80, 0], o.y[0], atol=2e-5)


def run(tmp_path, cfg, name, **kv):
    txt = [l for l in (CFG / cfg).read_text(encoding="utf-8").splitlines() if l.split(" ")[0] not in {*kv, "output_dir"}]
    p = tmp_path / f"{name}.txt"
    p.write_text("\n".join(txt + [f"{k} {x}" for k, x in {**kv, "output_dir": tmp_path / name, "plots": "false",
                                                        "animation": "false"}.items()]), encoding="utf-8")
    r = launcher.run_config(p, verbose=False)
    assert r["status"] == "ok", r["error"]
    return r["summary"], tmp_path / name


def test_gla_with_limits(tmp_path):
    cfg = "ex7/config_goland_general_gla.txt"
    kv = {"gust_gradients": "10, 30, 2", "velocities": "40, 200, 5"}
    wide, _ = run(tmp_path, cfg, "w", actuator_limit=80, actuator_rate_limit=1e5, **kv)
    for row in wide["gla"]["rows"]:                       # never reached: the linear closed loop
        for k in row:
            if k.endswith(":limited"):
                assert row[k] == pytest.approx(row[k.replace(":limited", ":closed")], rel=1e-4)
        assert row["limited_time_share"] == 0
    s, d = run(tmp_path, cfg, "n", actuator_limit=2, actuator_rate_limit=40, **kv)
    a = s["actuator_limits"]
    assert a["flap"]["limited_time_share"] > 0 and a["flap"]["deflection_peak_deg"] < 2 * 1.06
    assert a["flap"]["rate_peak_deg_s"] < 40 * 1.1 and a["flap"]["demand_peak_deg"] > 2
    row = s["gla"]["rows"][-1]
    k = "root.Mx.fsm"
    assert row[f"{k}:closed"] < row[f"{k}:limited"] <= row[f"{k}:open"] * 1.02
    h = read_result(d / "timehist_gla.txt")
    assert any("limited" in str(c) for c in str(h).split("'"))


def test_response_with_limits(tmp_path):
    cfg = "ex8/config_goland_response.txt"
    s, _ = run(tmp_path, cfg, "a", actuator_limit=30, actuator_rate_limit=1e5)
    for k, x in s["response"]["peak_limited"].items():
        assert x == pytest.approx(s["response"]["peak"][k], rel=1e-4), k
    s, _ = run(tmp_path, cfg, "b", actuator_limit=0.5)
    assert s["actuator_limits"]["flap"]["deflection_peak_deg"] < 0.5 * 1.06
    assert s["response"]["peak_limited"]["root.Mx.fsm"] < s["response"]["peak"]["root.Mx.fsm"]


def test_wrong_number_of_limits(tmp_path):
    p = tmp_path / "c.txt"
    p.write_text((CFG / "ex7/config_goland_general_gla.txt").read_text(encoding="utf-8")
                 + "\nactuator_limit 10, 20\nactuator_rate_limit -5\n", encoding="utf-8")
    codes = {(d.code, d.field) for d in preflight(p)[-1].diagnostics}
    assert ("CFG-ASE-022", "actuator_limit") in codes and ("CFG-VALUE-001", "actuator_rate_limit") in codes
