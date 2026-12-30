"""The random turbulence record of gust / continuous: no shock at its start, no repetition, the statistics of the PSD."""
import numpy as np
import pytest

from flaap.gust_shapes import realisation, realisation_lines
from flaap.io.results_txt import read_result
from flaap.launcher import run_config

CFG = """model gust
mode continuous
structure demo_aircraft
velocity 100
density 1.225
mach 0
turbulence_duration 20
plots false
"""


@pytest.fixture(scope="module")
def record(tmp_path_factory):
    d = tmp_path_factory.mktemp("turb")
    (d / "c.txt").write_text(CFG, encoding="utf-8")
    run_config(d / "c.txt", output_dir=d / "out", verbose=False)
    return read_result(d / "out" / "results.txt"), read_result(d / "out" / "timehist_turbulence.txt")


def test_long_record_does_not_repeat():
    T, w_hi = 40.0, 300.0
    n = realisation_lines(T, w_hi)
    assert 2 * np.pi * n / w_hi > T > 2 * np.pi * 1500 / w_hi
    assert realisation_lines(5.0, w_hi) == 1500                     # short records stay as they were
    t = np.arange(0.0, T, 0.01)
    w, wd = realisation({}, 100.0, 10.0, 762.0, t, w_hi, n)
    lag = int(round(2 * np.pi * 1500 / w_hi / 0.01))
    assert np.abs(w[lag:] - w[:-lag]).max() > 5.0
    assert wd[1000] == pytest.approx((w[1001] - w[999]) / 0.02, abs=0.2 * np.abs(wd).max())


def test_record_has_the_statistics_of_the_spectrum(record):
    res, d = record
    assert res["error"] is None
    sig, s = res["summary"]["design_increment"], d["series"]
    for k in ("dnz", "eta:mode1", "eta:mode2"):
        assert np.std(s[k]) == pytest.approx(sig[k], rel=0.25)
    rms = res["summary"]["root_loads"]["Mx_max"]
    assert np.std(s["span01.Mx"]) == pytest.approx(rms, rel=0.25)


def test_record_starts_inside_the_turbulence(record):
    _, d = record
    t, m = np.asarray(d["t"]), np.asarray(d["series"]["span01.Mx"])
    assert abs(d["series"]["wg [m/s]"][0]) > 1.0                    # the gust is already there ...
    assert np.abs(m[t < 0.5]).max() < 3.0 * np.std(m)               # ... and its start is no load case
    assert d["series"]["eta:plunge"][0] == 0.0
    # displacement and acceleration are taken where the wing deforms most, not where the aircraft drifts
    y = float(next(k for k in d["series"] if k.startswith("w [m]")).split("y=")[1].split()[0])
    assert y > 5.0
