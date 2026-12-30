"""Growing roots of the rational fit above the aerodynamic table: found, left out of the flutter search, never the
result of the program's own suggestion; and the freeplay route with transonic aerodynamics."""
from pathlib import Path

import numpy as np
import pytest

from flaap.aero.gaf import GAFTable
from flaap.aero.rfa import RogerRFA, fit_roger
from flaap.launcher import run_config
from flaap.launcher.runner import rfa_suggestion
from flaap.nonlinear import Freeplay, _keep_in_band, describing_function_lco, flutter_speed_vs_stiffness
from flaap.nonlinear_fe import Element, MultiNonlinearAeroelastic
from flaap.timedomain import AeroelasticSystem

ROOT = Path(__file__).resolve().parents[1]
RHO, B = 1.2, 0.5


def _model(artefact=True, w3=800.0):
    """Two modes that coalesce (undamped flutter at q a = (w2^2 - w1^2) / 2) and a third, uncoupled one at ``w3``
    rad/s which the aerodynamic damping term drives unstable: at w3 = 800 far above the table (k <= 1)."""
    a = 2.0 / 3.0
    A = np.zeros((4, 3, 3))
    A[0, 0, 1], A[0, 1, 0] = a, -a
    A[1, 2, 2] = 4.0 if artefact else -4.0
    rfa = RogerRFA(A, np.array([0.3]), None, B, 0.0, ["m1", "m2", "m3"], kmax=1.0)
    K = np.diag([40.0 ** 2, 60.0 ** 2, w3 ** 2])
    sysm = AeroelasticSystem(np.eye(3), K, rfa, C=np.diag([1e-3, 1e-3, 0.0]))
    el = Element("hinge", np.array([1.0, 0.0, 0.0]), Freeplay(1e3, 0.01), 0.0)
    return sysm, MultiNonlinearAeroelastic(sysm, [el])


def test_growing_root_above_the_table_is_found():
    r = _model()[0].fit_artefact([20.0, 50.0], RHO)
    assert r["V"] == 50.0 and r["freq_hz"] == pytest.approx(800 / (2 * np.pi), rel=1e-3)
    assert r["k"] == pytest.approx(8.0, rel=1e-3) and r["growth"] > 0.01
    assert _model(artefact=False)[0].fit_artefact([20.0, 50.0], RHO) is None


@pytest.mark.parametrize("artefact", [True, False])
def test_flutter_speed_is_that_of_the_root_inside_the_table(artefact):
    m = _model(artefact)[1]
    V, w = m.flutter_speed(RHO, [0.0], (10.0, 80.0))
    q = (60.0 ** 2 - 40.0 ** 2) / 2 / (2.0 / 3.0)
    assert V == pytest.approx(np.sqrt(2 * q / RHO), rel=2e-3)
    assert w == pytest.approx(np.sqrt((60.0 ** 2 + 40.0 ** 2) / 2), rel=5e-3)


def test_limit_cycle_search_leaves_such_roots_out():
    """The flutter speeds and cycles of the describing function follow the same rule as the flutter search."""
    m = _model()[1]
    V = m.flutter_speed(RHO, [0.0], (10.0, 80.0))[0]
    f = flutter_speed_vs_stiffness(m, RHO, [0.0], (10.0, 80.0))
    assert f["V_f"][0] == pytest.approx(V, rel=1e-4)
    # below the flutter speed only the artificial root grows: no flutter speed, unless every root is asked for
    assert np.isnan(flutter_speed_vs_stiffness(m, RHO, [0.0], (10.0, 0.9 * V))["V_f"][0])
    ref = describing_function_lco(_model(False)[1], RHO, np.linspace(20.0, 60.0, 9))
    got = describing_function_lco(m, RHO, np.linspace(20.0, 60.0, 9))
    assert got.V.size == ref.V.size > 0 and np.allclose(got.A, ref.A, rtol=1e-6)
    assert np.array_equal(got.others_stable, ref.others_stable)


def test_cycles_above_the_band_are_kept_only_when_alone():
    m = _model()[1]
    V, w = 50.0, float(m.omega_band(50.0))
    assert w == pytest.approx(1.5 * 1.0 * 50.0 / B)
    rows = np.array([[V, 0.1, 1.0, 0.5 * w], [V, 0.2, 1.0, 3.0 * w]])
    keep, shapes, beyond = _keep_in_band(m, rows, ["a", "b"])
    assert keep.shape[0] == 1 and shapes == ["a"] and not beyond
    keep, shapes, beyond = _keep_in_band(m, rows[1:], ["b"])
    assert keep.shape[0] == 1 and shapes == ["b"] and beyond


def test_flutter_just_above_the_table_is_still_reported():
    """A crossing at a k a little above the table is a table that is too short, not an artefact: k = 1.2 here."""
    sysm, m = _model(False)
    sysm.rfa.kmax = 0.42
    V, w = m.flutter_speed(RHO, [0.0], (10.0, 80.0))
    assert np.isfinite(V) and 1.0 < w * B / V / 0.42 < 1.5


def test_suggestion_leaves_out_counts_with_such_a_root():
    k = np.linspace(0.0, 2.0, 25)
    Q = (np.exp(-3j * k) * (1 + 1j * k))[:, None, None] * np.ones((1, 2, 2))
    tab = GAFTable(k, Q, None, 0.0, B, ["m1", "m2"])
    free = rfa_suggestion(tab, 2)
    assert free and free.get("meets_limit", True)
    n = free["nlag"]
    sug = rfa_suggestion(tab, 2, artefact=lambda r: r.nlag >= n)
    assert sug is None or (sug["nlag"] < n and sug["meets_limit"] is False
                           and sug["predicted_fit_error"] < fit_roger(tab, 2).fit_error)
    assert rfa_suggestion(tab, 2, artefact=lambda r: None) == free


def test_freeplay_with_transonic_aerodynamics(tmp_path):
    """The thickness lowers the flutter speeds of the flap with and without the hinge stiffness (Mach 0.8)."""
    text = (ROOT / "configs/freeplay/ex11/config_wing_flap_transonic_freeplay.txt").read_text(encoding="utf-8")
    drop = ("tm_velocities", "nonlinear_scan", "scan_velocities", "output_dir", "tsd_thickness", "nmodes", "structure_file", "velocities")
    base = [ln for ln in text.splitlines() if ln.split(" ")[0] not in drop]
    V = {}
    for sec in ("flat", "biconvex06"):
        cfg = tmp_path / f"{sec}.txt"
        cfg.write_text("\n".join(base + [
            f"structure_file {(ROOT / 'configs/freeplay/ex11/wing_flap_hinge.bdf').as_posix()}", "nmodes 3", "nk 6", "plots false",
            f"tsd_thickness {sec}", "velocities 30, 120, 7", f"output_dir {(tmp_path / sec).as_posix()}"]) + "\n", encoding="utf-8")
        r = run_config(str(cfg))
        s = r["summary"] if isinstance(r, dict) else r.summary
        V[sec] = float(s["V_f_gap"]), float(s["V_f_nominal"])
        assert "rfa_artefact_root" not in s
    assert V["biconvex06"][0] < V["flat"][0] and V["biconvex06"][1] < 0.95 * V["flat"][1]
