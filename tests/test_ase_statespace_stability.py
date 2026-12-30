"""ase / state_space: the stability records of the exported systems (summary.statespace.stability)."""
from pathlib import Path

import numpy as np

from flaap.launcher.ase_routes import _loop_stability

ROOT = Path(__file__).resolve().parents[1]


def test_known_matrices():
    osc = lambda f, z: np.array([[0.0, 1.0], [-(2 * np.pi * f) ** 2, -2 * z * 2 * np.pi * f]])
    A = np.zeros((5, 5))
    A[:2, :2], A[2:4, 2:4] = osc(2.0, 0.05), osc(7.0, 0.01)              # and one root at the origin
    r = _loop_stability(100.0, "open", A)
    assert r["stable"] and r["unstable_roots"] == 0 and r["states"] == 5
    assert abs(r["least_damping_ratio"] - 0.01) < 1e-9 and abs(r["least_damping_freq_hz"] - 7.0 * np.sqrt(1 - 1e-4)) < 1e-6
    A[:2, :2] = osc(2.0, -0.03)
    r = _loop_stability(100.0, "closed", A)
    assert not r["stable"] and r["unstable_roots"] == 2
    assert abs(r["least_damping_ratio"] + 0.03) < 1e-9 and abs(r["max_real_freq_hz"] - 2.0 * np.sqrt(1 - 9e-4)) < 1e-6
    r = _loop_stability(100.0, "open", np.diag([-1.0, 0.5]))             # divergence: no oscillatory root
    assert r["unstable_roots"] == 1 and r["least_damping_ratio"] is None


def test_unstable_above_the_flutter_speed(tmp_path):
    from flaap.launcher import run_config
    res = run_config(ROOT / "configs/ase/ex8/config_goland_statespace_minstate.txt", output_dir=tmp_path, verbose=False,
                     overrides={"statespace_velocities": [100.0, 180.0]})
    st = res["summary"]["statespace"]["stability"]
    row = {(r["V"], r["loop"]): r for r in st}
    assert len(st) == 4 and row[100, "open"]["stable"] and not row[180, "open"]["stable"]      # flutter at 153 m/s
    assert row[180, "open"]["least_damping_ratio"] < 0 and 8 < row[180, "open"]["least_damping_freq_hz"] < 14
