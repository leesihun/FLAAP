"""Gain schedule of the ase control law (scheduleN): factor over speed, dynamic pressure and air density, and a run whose
scheduled gain must give what the same gain gives without a schedule."""
from pathlib import Path

import numpy as np
import pytest

from flaap.ase import Schedule
from flaap.launcher import run_config
from flaap.launcher.ase_spec import schedule_spec
from flaap.launcher.parser import parse_text
from flaap.launcher.specs import resolve

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "configs/ase/ex6/config_goland_mimo_margins.txt"
K = (-1.0e-6, 0.0, -2.0e-6, 0.02)


@pytest.mark.parametrize("var, x, V, rho, want", [
    ("v", [100, 200], 150, 9.9, 1.5), ("v", [200, 100], 125, 9.9, 1.75),          # breakpoints in any order
    ("q", [1000, 2000], 50, 1.2, 1.5), ("rho", [0.4, 1.2], 777, 0.8, 1.5), ("rho", [0.4, 1.2], 777, 5.0, 2.0)])
def test_factor(var, x, V, rho, want):
    assert Schedule("k", var, np.array(x, float), np.array([1.0, 2.0])).factor(V, rho) == pytest.approx(want)


def test_reading():
    s = schedule_spec(["mix", "rho", 0.4, 1.4, 1.225, 1.0])
    assert (s.target, s.var, list(s.x), list(s.f)) == ("mix", "rho", [0.4, 1.225], [1.4, 1.0])
    with pytest.raises(ValueError, match="rho .air density."):
        schedule_spec(["mix", "mach", 0.4, 1.4, 0.8, 1.0])


def _text(gain, schedule=""):
    lines = [ln for ln in EX.read_text(encoding="utf-8").splitlines() if not ln.startswith(("schedule1", "element3"))]
    row = ", ".join(f"{gain * k:.12g}" for k in K)
    return "\n".join([*lines, f"element3 mix, gain, k={row}, in=rb_f, q_wo, out=flap_in_cmd, flap_out_cmd", schedule, ""])


def test_run_with_a_density_schedule(tmp_path):
    def summary(name, text):
        cfg = tmp_path / f"{name}.txt"
        cfg.write_text(text, encoding="utf-8")
        res = run_config(cfg, output_dir=tmp_path / name, verbose=False)
        assert res["status"] == "ok", res["error"]
        return {k: x for k, x in _flat(res["summary"]) if isinstance(x, float) and np.isfinite(x)}
    # density 1.225: half way between the breakpoints, factor 1.5
    a = summary("schedule", _text(1.0, "schedule1 mix, rho, 1.0, 1.0, 1.45, 2.0"))
    b = summary("gain", _text(1.5))
    c = summary("plain", _text(1.0))
    keys = [k for k in b if "time" not in k and "wall" not in k]
    assert set(a) >= set(keys) and len(keys) > 3
    assert all(a[k] == pytest.approx(b[k], rel=1e-6, abs=1e-9) for k in keys)
    assert any(abs(c[k] - b[k]) > 1e-3 * abs(b[k]) for k in keys if k in c)       # the gain does matter


def _flat(d, pre=""):
    for k, x in d.items():
        yield from _flat(x, f"{pre}{k}.") if isinstance(x, dict) else [(f"{pre}{k}", x)]


def test_unknown_variable_is_an_error():
    rep = resolve(parse_text(_text(1.0, "schedule1 mix, mach, 0.5, 1.0, 0.8, 2.0")))[1]
    assert any(d.field == "schedule1" and d.severity.name == "ERROR" for d in rep.diagnostics)
