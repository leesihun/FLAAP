"""Two stores released one after the other from a free aircraft (configs/transient/ex9).

Reference numbers: ZAERO Applications Manual, chapter 7, case E144, output of Listing 7.2 (printed maxima and rms
values of the wing root bending moment, of the acceleration of grid 90 and of the stresses of CBAR 110) and the 1-g
values of the moment and the stresses."""
from pathlib import Path

import numpy as np
import pytest

from flaap import launcher
from flaap.io.results_txt import read_result

CFG = Path(__file__).resolve().parents[1] / "configs/transient/ex9/config_fsw_two_store_ejection.txt"
LBF_FT = 1.3558179483
FT = 0.3048
TRIM_MX = 0.44398e5                                     # lbf ft, 1-g flight
G_FT = 32.174


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    out = tmp_path_factory.mktemp("eject")
    launcher.run_config(str(CFG), output_dir=str(out), verbose=False, overrides={"dt": 0.0004})
    hist = read_result(out / "timehist_transient.txt")
    return read_result(out / "results.txt")["summary"], hist, read_result(out / "timehist_element_stress.txt")


def _series(hist, name):
    return np.asarray(hist["t"], float), np.asarray(hist["series"][name], float)


def _rms(t, y, before):
    """Over the 4 s of the ZAERO run: 2 s of 1-g flight, then the history."""
    return np.sqrt((2 * before ** 2 + np.sum(0.5 * (y[1:] ** 2 + y[:-1] ** 2) * np.diff(t))) / 4)


@pytest.mark.parametrize("method", ["fsm", "mdm"])
def test_root_bending_moment_against_zaero(run, method):
    t, m = _series(run[1], f"root.Mx.{method}")
    m = m / LBF_FT + TRIM_MX
    assert m.max() == pytest.approx(1.121e5, rel=0.015)
    assert _rms(t, m, TRIM_MX) == pytest.approx(0.49669e5, rel=0.015)


def test_vertical_acceleration_against_zaero(run):
    t, dn = _series(run[1], "dnz")
    acc = (1 + dn) * G_FT
    assert acc.max() == pytest.approx(74.21, rel=0.05)
    assert _rms(t, acc, G_FT) == pytest.approx(33.728, rel=0.02)


@pytest.mark.parametrize("end, trim, peak, rms", [("sa1", -0.17350e6, 0.4321e6, 0.19167e6),
                                                  ("sb1", -0.10599e6, 0.2504e6, 0.11627e6)])
def test_bar_stress_history_against_zaero(run, end, trim, peak, rms):
    t, s = _series(run[2], f"element110.{end}")
    s = s / 47.880259 + trim                            # lbf/ft^2, with the printed value of the 1-g flight
    assert np.abs(s).max() == pytest.approx(peak, rel=0.02)
    assert _rms(t, s, trim) == pytest.approx(rms, rel=0.01)


def test_the_emptied_grids_do_not_make_a_false_instability(run):
    """The light mode of an emptied grid lies above the aerodynamic table: its aerodynamics is quasi-static."""
    rel = run[0]["store_release"]
    fast = rel["quasi_static_modes_hz"]
    assert fast and all(np.min(f) > 100 for f in fast.values())
    assert rel["quasi_static_note"]
    assert np.abs(_series(run[1], "root.Mx.fsm")[1]).max() < 3e5


def test_short_aerodynamic_table_does_not_diverge(run, tmp_path):
    """After the first release the apparent mass of the rational fit exceeds the mass left at the emptied grid: with a
    short table that is a real root of +1900 1/s, not an oscillating one."""
    launcher.run_config(str(CFG), output_dir=str(tmp_path), verbose=False,
                        overrides={"dt": 0.0004, "kmax": 0.5, "element_stress": False, "stress_outputs": []})
    t, h = _series(read_result(tmp_path / "timehist_transient.txt"), "eta:plunge")
    t0, h0 = _series(run[1], "eta:plunge")
    assert np.abs(h - np.interp(t, t0, h0)).max() < 0.03 * np.abs(h0).max()
    notes = str(read_result(tmp_path / "results.txt")["summary"]["warnings"])
    assert "raise kmax" in notes
