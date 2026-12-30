"""ASE flutter_freq: branch names follow the structural mode (rigid-body modes have no p-k branch), and the
synthesis route's stability test treats a neutral root as neutral."""
from types import SimpleNamespace
from pathlib import Path

import numpy as np
import pytest

from flaap.ase import ASEModel

ROOT = Path(__file__).resolve().parents[1]


def _fake_ase(K, names):
    n = len(K)
    system = SimpleNamespace(ns=n, M=np.eye(n), C=np.zeros((n, n)), K=np.diag(K).astype(float), M_ctrl=np.zeros((n, 1)))
    fake = SimpleNamespace(system=system, ctrl_names=["flip"], actuators=[SimpleNamespace(name="flip")], rho=1.2,
                           struct_names=list(names), hinges={})
    fake.load_paths = dict                                      # no force effectors
    fake.deflection_transfer = lambda V, controller, gain: (lambda s: np.zeros((1, n)))
    return fake


def test_flutter_freq_names_skip_rigid_modes():
    """rigid1, rigid2 (zero stiffness) and three elastic modes: the three branches are mode 3, 4, 5 (before: the first
    three names rigid1, rigid2, mode 3)."""
    fake = _fake_ase([0.0, 0.0, 283.6 ** 2, 793.8 ** 2, 1567.3 ** 2], ["rigid1", "rigid2", "mode 3", "mode 4", "mode 5"])
    tab = SimpleNamespace(bref=0.4, k=np.array([0.0, 2.0]), interp=lambda k: (np.zeros((6, 6)), None))
    r = ASEModel.flutter_freq(fake, tab, [50.0, 100.0], None)
    assert r.nbranch == 3 and r.names == ["mode 3", "mode 4", "mode 5"]
    assert r.freq[0] == pytest.approx([283.6 / 2 / np.pi, 793.8 / 2 / np.pi, 1567.3 / 2 / np.pi], rel=1e-6)


def test_flutter_freq_names_with_unsorted_coordinates():
    """a rigid mode in the middle of the list and elastic modes out of frequency order keep their own names."""
    fake = _fake_ase([300.0 ** 2, 0.0, 100.0 ** 2], ["a", "rigid", "c"])
    tab = SimpleNamespace(bref=0.4, k=np.array([0.0, 2.0]), interp=lambda k: (np.zeros((4, 4)), None))
    r = ASEModel.flutter_freq(fake, tab, [50.0], None)
    assert r.names == ["c", "a"]


def test_max_real_neutral_root_is_not_unstable():
    from flaap.launcher.synthesis_routes import max_real
    lam = np.array([-1e-13 + 300j, -1e-13 - 300j, -5.0 + 70j, -5.0 - 70j])
    assert max_real(lam) < 0                                    # was -1e-13 or (rounding of the other sign) +5e-14
    assert max_real(np.array([5e-14 + 300j, 5e-14 - 300j, -5.0 + 70j])) < 0
    assert max_real(np.array([0.5 + 300j, -5.0])) == pytest.approx(0.5)      # a real instability stays
    assert max_real(np.array([1e-6 + 300j])) > 0                # 3e-9 relative: not neutral


def test_synthesis_route_neutral_actuator_pole_not_unstable_at_first_speed(tmp_path):
    """Edwards (1977) section, LQR, actuator damping 0 (marginal pole pair at +-300i): the open loop is stable at the
    first speed (flutter at 300.3 m/s); before, rounding noise of +5e-14 counted as unstable at 200 m/s."""
    from flaap.launcher import run_config
    cfg = ROOT / "validation/64_ase_control_synthesis_edwards1977/input/config_edwards_route_lqr.txt"
    res = run_config(cfg, output_dir=tmp_path / "edw", verbose=False,
                     overrides={"plots": False, "velocities": [200.0, 400.0, 5]})
    s = res["summary"]
    assert s["V_f_open"] == pytest.approx(300.34, abs=0.1) and "V_f_open_note" not in s
    assert s["closed_stable_at_design"] is True
