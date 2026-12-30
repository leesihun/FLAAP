"""Route ``ase`` / mode ``synthesis`` (LQR / LQG / H-infinity design on the RFA state space): preflight rules and
small real runs on the typical section."""
from pathlib import Path

import numpy as np
import pytest

from flaap.io.results_txt import read_result
from flaap.launcher import parse_text, resolve, run_config

ROOT = Path(__file__).resolve().parents[1]
CFG = ROOT / "configs/ase/ex10/config_section_lqr.txt"

BASE = """model ase
mode synthesis
structure section
sensors pitch, pitch_rate, plunge, plunge_rate
velocity 12
velocities 1, 25, 25
"""


def _codes(text):
    vals, rep = resolve(parse_text(text))
    return {d.code for d in rep.diagnostics if d.severity.name == "ERROR"}, vals, rep


def test_synthesis_keys_only_in_synthesis_mode():
    _, _, rep = _codes("model ase\nmode margins\nstructure section\nsynthesis_q 1\n")
    assert any(d.code == "CFG-KEY-003" and d.field == "synthesis_q" for d in rep.diagnostics)
    errs, _, _ = _codes(BASE + "synthesis_method lqr\nsynthesis_q 10, 1, 10, 1\nsynthesis_r 50\n")
    assert not errs


def test_synthesis_metadata():
    from flaap.launcher import words_spec as W
    _, vals, rep = _codes(BASE + "feedback_gains 1, 2, 3, 4\n")
    assert any(d.code == "CFG-KEY-003" and d.field == "feedback_gains" for d in rep.diagnostics)
    assert vals["synthesis_method"] == "lqr"
    assert W.key_words("synthesis_method", "ase")["choices"] == ["lqr", "lqg", "hinf"]
    assert W.shown_when("synthesis_gamma", "ase") == {"synthesis_method": ["hinf"]}
    assert W.shown_when("synthesis_process_noise", "ase") == {"synthesis_method": ["lqg"]}
    _, _, rep = _codes("model ase\nmode margins\nstructure section\nfeedback_gains 1, 2, 3, 4\n")
    assert not any(d.code == "CFG-KEY-003" and d.field == "feedback_gains" for d in rep.diagnostics)


def test_synthesis_preflight_errors():
    errs, _, rep = _codes(BASE + "synthesis_method kalman\n")
    assert "CFG-VALUE-001" in errs
    errs, _, _ = _codes(BASE + "synthesis_r 0\n")                        # R must be > 0
    assert "CFG-RANGE-012" in errs
    errs, _, _ = _codes(BASE + "synthesis_q -1\n")
    assert "CFG-RANGE-012" in errs
    errs, _, _ = _codes(BASE + "synthesis_q abc\n")
    assert "CFG-TYPE-002" in errs
    errs, _, _ = _codes(BASE + "synthesis_q 1, 2\n")                     # 2 weights for 4 sensors
    assert "CFG-VALUE-005" in errs
    errs, _, _ = _codes(BASE + "synthesis_method hinf\nsynthesis_gamma -3\n")
    assert "CFG-RANGE-012" in errs


def test_wrong_number_of_weights_names_the_setting():
    from flaap.errors import InputError
    from flaap.launcher.synthesis_routes import _weights
    with pytest.raises(InputError, match="has 2 values for 3 sensors") as e:       # sensors only the model knows
        _weights({"synthesis_q": [1.0, 2.0]}, "synthesis_q", 3, 1.0, "sensors", ["a", "b", "c"])
    assert e.value.field_name == "synthesis_q" and "one per sensor" in e.value.hint


def test_synthesis_lqr_run(tmp_path):
    res = run_config(CFG, output_dir=tmp_path / "lqr", verbose=False, overrides={"plots": True})
    assert res["status"] == "ok"
    s = res["summary"]
    assert s["synthesis_method"] == "lqr" and s["closed_stable_at_design"] is True
    assert s["closed_max_re"] < 0 < s["open_max_re"]
    assert s["V_f_closed"] > 1.3 * s["V_f_open"]                         # the design raises the flutter speed
    d = read_result(tmp_path / "lqr" / "ase_synthesis.txt")
    assert d["method"] == "lqr" and len(d["gain"]) == s["plant_states"]
    assert max(p["re"] for p in d["poles_closed"]) < 0 < max(p["re"] for p in d["poles_open"])
    assert (tmp_path / "lqr" / "figures" / "synthesis.png").is_file()


@pytest.mark.parametrize("method, extra", [("hinf", {}), ("lqg", {"synthesis_measurement_noise": 1e-4})])
def test_synthesis_other_methods(tmp_path, method, extra):
    res = run_config(CFG, output_dir=tmp_path / method, verbose=False,
                     overrides={"synthesis_method": method, "plots": False, "velocities": [1.0, 25.0, 25], **extra})
    assert res["status"] == "ok"
    s = res["summary"]
    assert s["synthesis_method"] == method and s["closed_stable_at_design"] is True
    assert np.isfinite(s["V_f_closed"]) or "V_f_closed_note" in s
    if method == "hinf":
        assert s["gamma"] > s["gamma_opt"] and s["hinf_norm"] <= 1.02 * s["gamma"]
    else:
        assert s["controller_states"] == s["plant_states"]
