"""Peak values of a pitch maneuver that unloads the aircraft: the signed extreme, not the largest positive value."""
import pytest

from flaap.io.results_txt import read_result
from flaap.launcher import run_config

BASE = """model maneuver
structure demo_aircraft
velocity 100.0
density 1.225
nlag 4
kmax 1.0
plots false
"""


def _run(tmp_path, name, text):
    cfg = tmp_path / f"config_{name}.txt"
    cfg.write_text(BASE + text, encoding="utf-8")
    out = tmp_path / name
    run_config(cfg, output_dir=out, verbose=False)
    r = read_result(out / "results.txt")
    assert r["error"] is None
    return r["summary"]


def test_nose_down_check_reports_negative_angle_and_rate(tmp_path):
    """The model is linear and both checks use the same input shape: the nose-down case (1 g to 0 g) is the nose-up
    case (1 g to 2.5 g) times -1/1.5."""
    s = _run(tmp_path, "checked", "mode checked\nv_a 90\nnz_limit 2.5\ncontrol elevator\ncontrol_limits elevator, -25, 20\n")
    d = s["nose_down"]
    assert s["peak_alpha_deg"] > 0 > d["peak_alpha_deg"]
    assert d["peak_alpha_deg"] == pytest.approx(-s["peak_alpha_deg"] / 1.5, rel=1e-3)
    assert d["peak_q_deg_s"] == pytest.approx(-s["peak_q_deg_s"] / 1.5, rel=1e-3)


def test_abrupt_step_of_either_sign(tmp_path):
    a, b = (_run(tmp_path, n, f"mode abrupt\namplitude_deg {x}\nt_end 1.5\n") for n, x in (("plus", 1.0), ("minus", -1.0)))
    assert a["peak_alpha_deg"] == pytest.approx(-b["peak_alpha_deg"], rel=1e-6)
    # a positive command is nose up: the elevator trailing edge goes up, a negative deflection
    assert (a["peak_control_deg"], b["peak_control_deg"]) == pytest.approx((-1.0, 1.0))
    assert a["peak_nz"] - 1 == pytest.approx(1 - b["min_nz"], rel=1e-4)
    assert a["min_nz"] - 1 == pytest.approx(1 - b["peak_nz"], rel=1e-4)
