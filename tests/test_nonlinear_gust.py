"""Nonlinear elements (rows nonlinearN) in the discrete gust route, and the station loads of a hinge degree of freedom."""
from types import SimpleNamespace

import numpy as np
import pytest

from flaap.hinge import HingeSpec, hinge_matrices, station_rows
from flaap.io.results_txt import read_result
from flaap.launcher import run_config
from flaap.launcher.builder import build_case
from flaap.launcher.parser import parse_text
from flaap.launcher.specs import resolve
from flaap.loads import MonitorStation

WING = """
model gust
mode discrete
structure goland
symmetry symmetric
nmodes 4
damping 0.01
nchord 4
nspan 6
kmax 2.0
nk 12
control1 aileron, goland, 0.75, 0.5, 0.8333
hinge_dof aileron
hinge_frequency 10.0
control_mass 3.7
velocity 50
density 1.225
gust_velocity 8.0
gust_gradients 9.0, 107.0, 3
station1 root, 0.0, 0.05, 0.0, 0.0, 1.0, 0.0
plots false
"""
FREEPLAY = "nonlinear1 freeplay control=aileron gap=0.5"


def run(tmp_path, name, text, ok=True):
    cfg = tmp_path / f"{name}.txt"
    cfg.write_text(f"{text}\noutput_dir out_{name}\n", encoding="utf-8")
    try:
        run_config(str(cfg))
    except Exception:
        if ok:
            raise
    s = read_result(tmp_path / f"out_{name}" / "results.txt")
    if ok:
        assert s["status"] == "ok", s["error"]
        d = read_result(tmp_path / f"out_{name}" / "timehist_gust.txt")
        return s["summary"], {k: np.asarray(x) for k, x in d["series"].items()}
    return s, None


def codes(text):
    return {d.code for d in resolve(parse_text(text))[1].diagnostics if d.severity.name in ("ERROR", "WARNING")}


@pytest.mark.parametrize("dihedral", [0.0, 0.3])
def test_control_inertia_at_a_cut_is_the_coupling_to_rigid_motion(dihedral):
    """The load of the control's own mass on the whole wing equals its generalized force on the rigid motions."""
    v, _ = resolve(parse_text(WING))
    mesh = build_case(v, ".", with_controls=False, log=lambda *a: None).mesh
    n = np.array([0.0, -np.sin(dihedral), np.cos(dihedral)])
    mesh.normal[:] = n
    p0 = np.array([0.4, 0.0, 0.0])
    rigid = [(np.eye(3)[i], np.zeros(3)) for i in range(3)] + [(np.zeros(3), np.eye(3)[i]) for i in range(3)]

    def h(points):
        return np.stack([(t + np.cross(w, points - p0)) @ n for t, w in rigid], axis=1)
    slope = np.tile([np.cross(w, [1.0, 0.0, 0.0]) @ n for _, w in rigid], (mesh.n, 1))
    modes = SimpleNamespace(h_f=h(mesh.force_point), h_c=h(mesh.colloc), hx_c=slope)
    spec = HingeSpec("aileron", mass=3.7, inertia=0.5, stiffness=100.0)
    big = np.eye(6) * 1e4
    info = hinge_matrices(mesh, modes, [spec], big, big, 0 * big, log=lambda *a: None)[4]
    st = MonitorStation("all", [0.4, -1.0, 0.0], [0.0, 1.0, 0.0])
    row = station_rows(mesh, st)[:, 0]
    F, M = row[:3], row[3:] + np.cross(st.point - p0, row[:3])
    assert np.allclose(np.r_[F, M], -np.array(info[0]["M_qd"]), atol=1e-12)
    assert abs(row[4]) > 0
    st.point[1] = 100.0
    assert not station_rows(mesh, st).any()


def test_element_without_a_kink_is_the_linear_run(tmp_path):
    s0, a = run(tmp_path, "lin", WING)
    s1, b = run(tmp_path, "nl", WING + "nonlinear1 bilinear control=aileron gap=0.5 inner=1.0")
    assert "root.Mx" in a and set(a) <= set(b)
    for k in a:
        tol = 1e-6 * max(np.abs(a[k]).max(), 1e-12)
        assert np.allclose(a[k], b[k], rtol=0, atol=tol), k
        if k + ":linear" in b:
            assert np.allclose(a[k], b[k + ":linear"], rtol=0, atol=tol), k
    for k in ("root.Fz", "root.Mx"):
        assert s1["peak"][k] == pytest.approx(s0["peak"][k], rel=1e-6)
        assert s1["peak_linear"][k] == pytest.approx(s0["peak"][k], rel=1e-6)
    assert "gust_directions" not in s1


def test_freeplay_changes_the_loads_and_follows_its_law(tmp_path):
    s, x = run(tmp_path, "fp", WING + FREEPLAY)
    K, g = s["elements"][0]["K_outer"], np.radians(0.5)
    y = np.radians(x["element:aileron"])
    law = K * (np.where(y > g, y - g, 0.0) + np.where(y < -g, y + g, 0.0))
    assert np.allclose(x["element_load:aileron"], law, atol=1e-3 * np.abs(law).max())
    assert s["element_events"] > 0 and "gust_directions" not in s
    assert abs(s["peak"]["root.Mx"] / s["peak_linear"]["root.Mx"] - 1.0) > 1e-3
    r = s["element_response"][0]
    assert r["envelope_max"] >= r["max"] - 1e-9 and r["envelope_min"] <= r["min"] + 1e-9


def test_steady_hinge_load_runs_both_directions(tmp_path):
    s, _ = run(tmp_path, "pre", WING + FREEPLAY + " steady=3.0")
    d = s["gust_directions"]
    assert d["peak"] > d["peak_opposite"] > 0 and d["peak"] == pytest.approx(s["peak"][d["output"]], rel=1e-9)
    m, _ = run(tmp_path, "mirror", WING + FREEPLAY + " steady=-3.0")
    assert m["gust_directions"]["critical"] != d["critical"]
    assert m["gust_directions"]["peak"] == pytest.approx(d["peak"], rel=1e-6)
    r, q = s["element_response"][0], m["element_response"][0]
    assert r["envelope_max"] == pytest.approx(-q["envelope_min"], rel=1e-6)


def test_net_station_loads_with_the_elements(tmp_path):
    s, _ = run(tmp_path, "net", WING + FREEPLAY + "\nloads_output true")
    assert (tmp_path / "out_net" / "loads_gust.txt").is_file()
    assert s["peak"]["root.Fz"] > 0


def test_flight_point_above_flutter_is_named(tmp_path):
    s, _ = run(tmp_path, "div", WING.replace("velocity 50", "velocity 260") + FREEPLAY + "\nt_end 20", ok=False)
    assert s["status"] != "ok" and s["error_field"] == "velocity" and "grows without limit" in s["error"]


def test_preflight():
    assert not {c for c in codes(WING + FREEPLAY) if "NL" in c or "KEY" in c or "HINGE" in c}
    assert "CFG-NL-025" in codes(WING + FREEPLAY + "\ngust_method direct")
    assert "CFG-KEY-003" in codes(WING.replace("mode discrete", "mode continuous") + FREEPLAY)
