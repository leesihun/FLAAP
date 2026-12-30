"""Instability speed of an ASE sweep (flaap.ase.ASEModel.flutter_onset, ase_routes._vf_summary).

A loop that is already unstable at the first speed of the sweep is reported at that speed with a note, not as
"no instability in range"; the slow growing rigid-body roots that the turbulence loads leave out
(ase_routes.turbulence_stability) are left out here too and do not hide a later flutter.  The plants are
diagonal state matrices with chosen roots (consistency checks of the criterion, not a validation)."""
from types import SimpleNamespace

import numpy as np
import pytest

from flaap.ase import ASEModel
from flaap.flutter import FlutterResult
from flaap.launcher import ase_routes as AR


def _loop(roots_of_V):
    """Stand-in for an ASEModel whose closed loop at V has the roots ``roots_of_V(V)``."""
    def closed_loop(V, controller=None, gain=1.0, gust=False, extra_outputs=()):
        lam = np.asarray(roots_of_V(V), complex)
        A = np.zeros((2 * lam.size, 2 * lam.size))
        for i, x in enumerate(lam):                  # one real 2 x 2 block per root pair x, conj(x)
            A[2 * i:2 * i + 2, 2 * i:2 * i + 2] = [[x.real, x.imag], [-x.imag, x.real]]
        return SimpleNamespace(A=A)
    m = SimpleNamespace(closed_loop=closed_loop)
    m.flutter_onset = lambda *a, **k: ASEModel.flutter_onset(m, *a, **k)
    m.add_state_space_onset = lambda *a, **k: ASEModel.add_state_space_onset(m, *a, **k)
    return m


def flutter_at(V0):                                  # damping of a 10 Hz pair that crosses zero at V0
    return lambda V: [0.01 * (V - V0) + 63j]


def test_unstable_at_the_first_speed_is_that_speed():
    m = _loop(lambda V: [0.05 + 63j, -1 + 10j])
    assert m.flutter_onset((5.0, 60.0), n=20) == (5.0, "at_start")


def test_a_crossing_inside_the_sweep_is_bisected():
    V, how = _loop(flutter_at(30.0)).flutter_onset((5.0, 60.0), n=20)
    assert how == "" and V == pytest.approx(30.0, rel=1e-5)


def test_slow_rigid_root_does_not_make_a_flutter_report_nor_hide_one():
    slow = 0.0004 + 0j                               # time to double 29 min: below 0.1 V / 762 m from 5 m/s up
    V, how = _loop(lambda V: [slow, *flutter_at(40.0)(V)]).flutter_onset((5.0, 60.0), n=20)
    assert how == "slow_roots" and V == pytest.approx(40.0, rel=1e-5)
    V, how = _loop(lambda V: [slow, -1 + 63j]).flutter_onset((5.0, 60.0), n=20)
    assert how == "slow_roots" and np.isnan(V)


def test_summary_names_the_first_speed_and_the_table_gets_the_point(tmp_path):
    m = _loop(lambda V: [0.05 + 63j, -1 + 10j])
    out = SimpleNamespace(summary={}, log=lambda *_a, **_k: None)
    Vs = np.linspace(5.0, 60.0, 12)
    vo, vc = AR._vf_summary(out, m, Vs, object())
    s = out.summary
    assert vc == 5.0 and s["V_f_closed"] == 5.0 and s["V_f_closed_at_start"] is True
    assert "first speed of the sweep (5 m/s)" in s["V_f_closed_note"]
    nb = 2
    res = FlutterResult("p-method", np.tile(Vs[:, None], (1, nb)), np.full((Vs.size, nb), 10.0),
                        np.full((Vs.size, nb), -0.01), np.full((Vs.size, nb), 0.1), 1.225, 0.15)
    assert AR._add_onset(out, m, res, vc, object(), "closed")
    c = res.critical()
    assert c.kind == "unstable-at-start" and c.velocity == 5.0 and c.freq_hz == pytest.approx(10.03, abs=0.01)


def test_comparison_of_an_onset_below_the_sweep():
    from flaap.launcher.ext_routes import vf_comparison
    inc, txt = vf_comparison(23.0, 5.0, "flutter", "unstable-at-start")
    assert inc is None and "closed loop unstable already at the first speed 5 m/s" in txt
