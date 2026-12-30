"""Flutter identification fixes of 2026-12-22 (validation 111 / 113 / 116):

* a static divergence is reported without a k = 0 entry in the GAF table (Re Q(0) extrapolated from the lowest
  tabulated k, the GAFs of the PK method's real roots): a PK branch that turns into a pair of real roots and follows
  the stable one used to show no divergence at all (111 runs 93 - 95, 116 HA145B);
* weak crossings (neutral branches whose g only flickers through 0) are listed but are not the critical point when
  a flutter / divergence point exists (113 undamped piston-theory panel, 40 modes)."""
import numpy as np

from flaap.aero.strip import strip_gaf_table
from flaap.flutter import FlutterPoint, FlutterResult, crossings, pk_method, static_divergence

KK = np.r_[0.005, 0.02, 0.04, 0.06, 0.08, 0.1, 0.12, 0.15, 0.2, 0.3, 0.5, 1.0]
RHO = 1.225


def _section(kk):
    """Heave / pitch of a 6 m rectangular wing, chord 2 m, elastic axis at 60 % chord (strip theory)."""
    y = np.array([0.0, 6.0])
    return strip_gaf_table(y, np.array([[1.0, 0.0], [1.0, 0.0]]), np.array([[0.0, 1.0], [0.0, 1.0]]), 2.0, 0.6, kk,
                           bref=1.0, nstrip=2, names=["heave", "pitch"])


def _model():
    m, fh, fa = 320.0, 4.0, 8.0
    return np.diag([m, 0.3 * m]), np.diag([m * (2 * np.pi * fh) ** 2, 0.3 * m * (2 * np.pi * fa) ** 2])


def test_static_divergence_without_k0_matches_the_k0_table():
    M, K = _model()
    with0, without = static_divergence(K, _section(np.r_[0.0, KK]), RHO), static_divergence(K, _section(KK), RHO)
    assert without is not None and with0["k_low"] == 0.0 and without["k_low"] == KK[0]
    assert abs(without["q"] / with0["q"] - 1) < 2e-3


def test_pk_lists_the_divergence_the_branch_does_not_follow():
    M, K = _model()
    vd = np.sqrt(2 * static_divergence(K, _section(np.r_[0.0, KK]), RHO)["q"] / RHO)       # 86.6 m/s
    V = np.linspace(0.3 * vd, 1.5 * vd, 100)
    r = pk_method(M, K, _section(KK), RHO, V)
    div = [c for c in crossings(r) if c["kind"] == "divergence"]
    # the PK branch follows the stable one of the two real roots: no sweep crossing, only the static point
    assert len(div) == 1 and div[0]["type"] == "static"
    assert abs(div[0]["velocity"] - vd) < V[1] - V[0]
    assert any(c["kind"] == "flutter" for c in crossings(r))                     # flutter (74.8 m/s) still there


def _result(points):
    V = np.linspace(10.0, 100.0, 10)[:, None]
    r = FlutterResult("pk-method", V, np.ones_like(V), np.zeros_like(V), np.ones_like(V), 1.0, 1.0, ["m1"])
    r.points = points
    return r


def test_weak_crossing_is_not_critical_below_a_flutter_crossing():
    weak = FlutterPoint("weak-crossing", 0, 20.0, 5.0, 0.1, 1.0, 1e-17)
    hard = FlutterPoint("flutter", 0, 80.0, 3.0, 0.1, 1.0, 1e-3)
    assert _result([weak, hard]).critical() is hard
    assert _result([weak]).critical() is weak                    # the only instability candidate: still reported
    assert _result([FlutterPoint("weak-crossing", 0, 20.0, 5.0, 0.1, 1.0, -1e-17)]).critical() is None
