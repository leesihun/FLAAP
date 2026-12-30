"""Canard doublet of a free aircraft, total wing-root loads (configs/maneuver/ex9), by both maneuver methods.

Reference numbers: ZAERO Applications Manual, chapter 6, case M144OPEN: printed maximum and rms value of the wing root
bending moment over t = -2 ... 5 s (mode displacement and summation of forces) and its 1-g value."""
from pathlib import Path

import numpy as np
import pytest

from flaap import launcher
from flaap.io.results_txt import read_result

ROOT = Path(__file__).resolve().parents[1] / "configs/maneuver/ex9"
LBF_FT = 1.3558179483


@pytest.mark.parametrize("name", ["config_fsw_canard_doublet.txt", "config_fsw_canard_doublet_direct.txt"])
def test_total_root_bending_moment_against_zaero(name, tmp_path):
    launcher.run_config(str(ROOT / name), output_dir=str(tmp_path), verbose=False)
    peaks = read_result(tmp_path / "results.txt")["summary"]["loads_total"]["maneuver"]["peaks"]["root_Mb"]
    trim = peaks["trim"] / LBF_FT
    assert trim == pytest.approx(0.44398e5, rel=0.03)
    assert peaks["max"] / LBF_FT == pytest.approx(2.254e5, rel=0.01)
    assert peaks["max"] / LBF_FT == pytest.approx(2.211e5, rel=0.03)
    hist = read_result(tmp_path / "timehist_loads_total_maneuver.txt")
    t = np.asarray(hist["t"], float)
    key = next(k for k in hist["series"] if k.startswith("root") and ("Mb" in k or "Mx" in k))
    m = np.asarray(hist["series"][key], float) / LBF_FT
    rms = np.sqrt((2 * trim ** 2 + np.sum(0.5 * (m[1:] ** 2 + m[:-1] ** 2) * np.diff(t))) / 7)
    print(name, trim, m.max(), rms)
    assert 0.98 * 0.70408e5 < rms < 1.02 * 0.71454e5
