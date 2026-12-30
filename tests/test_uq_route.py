"""Route ``flutter`` / mode ``uq`` (Monte-Carlo flutter scatter): preflight rules and a small real run."""
from pathlib import Path

import numpy as np
import pytest

from flaap.io.results_txt import read_result
from flaap.launcher import parse_text, resolve, run_config

ROOT = Path(__file__).resolve().parents[1]
CFG = ROOT / "configs/flutter/ex41/config_goland_uq.txt"

BASE = """model flutter
mode uq
structure goland
nmodes 4
density 1.225
velocities 60, 260, 21
"""


def _codes(text):
    vals, rep = resolve(parse_text(text))
    return {d.code for d in rep.diagnostics if d.severity.name == "ERROR"}, vals, rep


def test_uq_keys_only_in_uq_mode():
    _, _, rep = _codes("model flutter\nmode pk\nuq_samples 10\n")
    assert any(d.code == "CFG-KEY-003" and d.field == "uq_samples" for d in rep.diagnostics)
    errs, vals, _ = _codes(BASE + "uq_stiffness_cov 0.02\n")
    assert not errs
    assert vals["uq_samples"] == 100 and vals["uq_seed"] == 0          # route defaults


def test_uq_preflight_errors():
    errs, vals, rep = _codes(BASE)                                        # default: 2 % stiffness scatter
    assert not errs and vals["uq_stiffness_cov"] == 0.02
    errs, _, rep = _codes(BASE + "uq_stiffness_cov 0\n")                  # no scatter at all
    assert "CFG-REQ-002" in errs
    errs, _, rep = _codes(BASE + "uq_stiffness_cov 0.02\nuq_samples 0\n")
    assert "CFG-RANGE-012" in errs
    errs, _, rep = _codes(BASE + "uq_stiffness_cov 0.02\nuq_samples 100000\n")
    d = next(d for d in rep.diagnostics if d.code == "CFG-RANGE-012")
    assert d.field == "uq_samples" and d.hint and "2000" in d.message
    errs, _, _ = _codes(BASE + "uq_stiffness_cov -0.1\n")
    assert "CFG-RANGE-012" in errs
    errs, _, _ = _codes(BASE + "uq_stiffness_cov abc\n")                  # text in a number field
    assert errs
    errs, _, _ = _codes(BASE + "uq_stiffness_cov 0.02\naero_method zona7\nmach 1.5\n")
    assert "CFG-ROUTE-003" in errs


def test_uq_run_goland(tmp_path):
    res = run_config(CFG, output_dir=tmp_path / "uq", verbose=False,
                     overrides={"uq_samples": 8, "plots": True})
    assert res["status"] == "ok"
    s = res["summary"]
    assert s["uq_n_samples"] == 8 and s["uq_n_flutter"] + s["uq_n_stable"] == 8
    # nominal = the pk result of configs/flutter/ex1/config_goland_pk.txt (same grid, density, mesh)
    assert s["flutter_speed_nominal"] == pytest.approx(153.2855, abs=2e-3)
    assert s["flutter_freq_nominal"] == pytest.approx(11.24785, abs=2e-4)
    assert s["flutter_speed_p05"] <= s["flutter_speed_p50"] <= s["flutter_speed_p95"]
    assert 0.0 < s["flutter_speed_std"] < 0.05 * s["flutter_speed_mean"]
    assert abs(s["flutter_speed_mean"] / s["flutter_speed_nominal"] - 1.0) < 0.03
    assert s["flutter_freq_std"] > 0.0
    tab = read_result(tmp_path / "uq/uq_samples.txt")
    rows = tab["samples"]
    assert len(rows) == 8 and tab["n_samples"] == 8
    v = np.array([r["flutter_speed"] for r in rows if r["flutter_found"]], float)
    assert v.mean() == pytest.approx(s["flutter_speed_mean"], rel=1e-5)
    assert np.std(v, ddof=1) == pytest.approx(s["flutter_speed_std"], rel=1e-4)
    assert (tmp_path / "uq/figures/uq_flutter_speed.png").is_file()
    assert (tmp_path / "uq/results.txt").is_file()


def test_uq_same_seed_same_samples(tmp_path):
    kw = dict(verbose=False, overrides={"uq_samples": 3, "plots": False, "nk": 8, "velocities": [100, 200, 21]})
    a = run_config(CFG, output_dir=tmp_path / "a", **kw)["summary"]
    b = run_config(CFG, output_dir=tmp_path / "b", **kw)["summary"]
    assert a["flutter_speed_mean"] == b["flutter_speed_mean"]
    assert a["flutter_speed_std"] == b["flutter_speed_std"]
    c = run_config(CFG, output_dir=tmp_path / "c", **{**kw, "overrides": {**kw["overrides"], "uq_seed": 7}})
    assert c["summary"]["flutter_speed_mean"] != a["flutter_speed_mean"]
