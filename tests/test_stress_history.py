"""Element stresses of responses over time (flaap.stress_history): against the trim, a modal step response and the covariance."""
from pathlib import Path

import numpy as np
import pytest

from flaap import launcher
from flaap.io.results_txt import read_result
from flaap.launcher.parser import parse_text
from flaap.launcher.specs import resolve

ROOT = Path(__file__).resolve().parents[1]
PLATE = """structure plate
symmetry symmetric
plate_root_le 0.0, 0.0, 0.0
plate_root_chord 0.50
plate_tip_le 0.35, 1.00, 0.0
plate_tip_chord 0.30
thickness 0.003
nmodes 6
surface1 wing, 0.0, 0.0, 0.0, 0.50, 0.35, 1.00, 0.0, 0.30, 6, 10
mach 0.0
altitude 0.0
element_stress true
"""


def run(tmp_path, name, text):
    cfg = tmp_path / f"{name}.txt"
    cfg.write_text(PLATE + text, encoding="utf-8")
    out = tmp_path / name
    launcher.run_config(str(cfg), output_dir=str(out), verbose=False)
    res = read_result(str(out / "results.txt"))
    assert res["status"] == "ok", res.get("error")
    return res, read_result(str(out / "element_stress.txt")), out


def shells(r, key):
    return np.array([row[key] for row in r["shells"]], float)


def codes(text):
    return {d.code: d for d in resolve(parse_text(PLATE + text))[1].diagnostics}


def test_steady_end_of_a_gust_is_the_trim_stress(tmp_path):
    """A sharp-edged gust held on the restrained wing ends in the static aeroelastic state of the incidence w / V: its
    stresses have the pattern of the air load of the trim, which is the difference of two lifts (no inertia)."""
    a, ea, _ = run(tmp_path, "t1", "model trim\nmode loads\nvelocity 25\nnz 1\nlift_mass 4\nflexible true\n")
    b, eb, _ = run(tmp_path, "t2", "model trim\nmode loads\nvelocity 25\nnz 1\nlift_mass 6\nflexible true\n")
    trim = shells(eb, "sy_top") - shells(ea, "sy_top")
    text = ("model maneuver\nmode command\nvelocity 25\ndamping 0.05\ncontrol1 whole, wing, 0.0, 0.0, 1.0\ncontrol whole\n"
            "command_table 0,0,2,2,100,2\nt_end 8\ndt 0.005\n")
    first = run(tmp_path, "m0", text)[1]
    j = int(np.argmax(shells(first, "von_mises")))
    labs = [f"element{int(e)}.sy_top" for e in shells(first, "element")[[j, 3, 20, 33]]]
    _, _, out = run(tmp_path, "m1", text + "stress_outputs " + ", ".join(labs) + "\n")
    h = read_result(str(out / "timehist_element_stress.txt"))
    end = np.array([np.asarray(v)[-1] for v in h["series"].values()])
    want = trim[[j, 3, 20, 33]]
    assert end / end[0] == pytest.approx(want / want[0], abs=0.01)


def test_step_force_against_the_modal_solution(tmp_path):
    """No air, no damping, a step tip force: six modes with the static solution of the rest give the stress history of the
    plate's first forty modes."""
    from flaap.launcher.builder import build_case
    from flaap.stress import element_groups, recover
    text = ("model transient\nmode force\ndensity 1e-9\nvelocity 10\ndamping 0.0\nload1 at=0.5,1.0,0.0 dof=fz shape=step amp=1 "
            "t0=0 name=tip\nt_end 0.6\ndt 0.0005\nstress_outputs element8.sy_top\n")
    _, _, out = run(tmp_path, "s", text)
    h = read_result(str(out / "timehist_element_stress.txt"))
    t, y = np.asarray(h["t"]), np.asarray(next(iter(h["series"].values())))
    v = resolve(parse_text(PLATE.replace("nmodes 6", "nmodes 40") + text))[0]
    case = build_case(v, tmp_path, need_aero=False)
    m = case.modal
    n = int(np.argmin(np.linalg.norm(m.nodes - [0.5, 1.0, 0.0], axis=1)))
    q = m.shapes[n, 2] / (m.gen_mass * m.omega ** 2)
    groups, sections, nodes, unit = element_groups(case)
    s = np.array([next(r["sy_top"] for r in recover(groups, sections, nodes, m.shapes[:, :, i] * q[i], unit)["shells"]
                       if r["element"] == 8) for i in range(m.omega.size)])
    want = (1 - np.cos(np.outer(t, m.omega))) @ s
    assert np.abs(y - want).max() < 0.03 * np.abs(want).max()


def test_release_of_a_store_takes_its_weight_away(tmp_path):
    """No air: long after the release the increment is the stress of the store's weight (force and moment) upwards."""
    end = {}
    common = ("model transient\ndensity 1e-9\nvelocity 10\ndamping 0.4\nt_end 4\ndt 0.002\nstress_outputs element8.sy_top, "
              "element20.txy_top\n")
    for name, text in (("eject", "mode eject\nstore_node 40\nstore_mass 0.5\nstore_cg 0.1, 0.0, 0.0\nstore_in_model false\n"
                                 "release_time 0.05\nnz 1.0\n"),
                       ("force", "mode force\nload1 node=40 dof=fz shape=step amp=4.903325 t0=0\n"
                                 "load2 node=40 dof=my shape=step amp=-0.4903325 t0=0\n")):
        out = run(tmp_path, name, common + text)[2]
        end[name] = [np.asarray(y)[-1] for y in read_result(str(out / "timehist_element_stress.txt"))["series"].values()]
    assert end["eject"] == pytest.approx(end["force"], rel=0.005)


STRAIGHT = """plate_tip_le 0.0, 1.5, 0.0
plate_root_chord 0.30
plate_tip_chord 0.30
plate_nchord 4
plate_nspan 20
thickness 0.004
nmodes 10
surface1 wing, 0.0, 0.0, 0.0, 0.30, 0.0, 1.5, 0.0, 0.30, 6, 16
velocity 25
damping 0.02
plots false
station1 cut, 0.15, 0.4125, 0.0, 0.0, 1.0, 0.0
"""


@pytest.mark.parametrize("kind", ["continuous", "continuous direct", "discrete", "discrete direct"])
def test_section_moment_of_a_gust_equals_the_station_load(tmp_path, kind):
    """Equilibrium: the shell moments and shear forces summed over one row of elements are the station loads (air load +
    inertia) at the centre of the row, for the design value of turbulence and at every time of a 1-cos gust.  The shear
    has the error of the mesh (2.3 % here, 0.4 % with three times as many elements over the span).  "direct": the stresses
    and the loads file follow the method, frequency lines and structural damping chosen for the run."""
    kind, _, direct = kind.partition(" ")
    keys = {ln.split()[0] for ln in STRAIGHT.splitlines()}
    plate = "\n".join(ln for ln in PLATE.splitlines() if ln.split()[0] not in keys) + "\n" + STRAIGHT
    row = range(21, 25)                                                       # centres at y = 0.4125 m
    text = f"model gust\nmode {kind}\n" + (
        "turbulence_intensity 2\n" + ("turbulence_method direct\nturbulence_frequencies 0.1, 12, 200\nstructural_damping_g 0.03\n"
                                       "loads_output true\n" if direct else "") if kind == "continuous" else "gust_shape 1-cos\ngust_velocity 5\ngust_gradients 0.75, 0.75, 1\n"
        "gust_refine 0\n" + ("gust_method direct\nstructural_damping_g 0.03\nloads_output true\n" if direct and kind == "discrete" else "") +
        "stress_outputs " + ", ".join(f"element{e}.{c}" for e in row for c in ("My", "Qy")) + "\n")
    cfg, out = tmp_path / "c.txt", tmp_path / "out"
    cfg.write_text(plate + text, encoding="utf-8")
    launcher.run_config(str(cfg), output_dir=str(out), verbose=False)
    if kind == "continuous":
        rows = [r for r in read_result(str(out / "element_stress.txt"))["shells"] if int(r["element"]) in row]
        assert [r["y"] for r in rows] == pytest.approx([0.4125] * 4)
        want = read_result(str(out / "results.txt"))["summary"]["design_increment"]
        assert sum(r["My"] for r in rows) * 0.075 == pytest.approx(want["cut.Mx"], rel=0.005)
        assert sum(r["Qy"] for r in rows) * 0.075 == pytest.approx(want["cut.Fz"], rel=0.05)
        if direct:
            f = {r["component"]: r["design"] for r in read_result(str(out / "loads_turbulence.txt"))["stats"] if r["method"] == "fsm"}
            assert [f["Mx"], f["Fz"]] == pytest.approx([want["cut.Mx"], want["cut.Fz"]], rel=1e-6)
        return
    s = read_result(str(out / "timehist_element_stress.txt"))["series"]
    h = read_result(str(out / "timehist_gust.txt"))["series"]
    for c, lab, tol in (("my", "cut.Mx", 0.01), ("qy", "cut.Fz", 0.10)):
        a = 0.075 * sum(np.asarray(x, float) for k, x in s.items() if k.lower().endswith("." + c))
        b = np.asarray(h[lab], float)
        assert np.abs(a - b).max() < tol * np.abs(b).max(), lab
        if direct:
            f = read_result(str(out / "timehist_loads_gust.txt"))["series"][lab + ".fsm"]
            assert np.asarray(f, float) == pytest.approx(b, rel=1e-6, abs=1e-6 * np.abs(b).max())


def test_turbulence_rms_and_checks(tmp_path):
    """U_sigma scales the design stresses; a component's RMS in the table equals the one of its own history output."""
    text = "model gust\nmode continuous\nvelocity 30\nturbulence_intensity 2\ndamping 0.02\n"
    r, e, _ = run(tmp_path, "g", text + "stress_outputs element8.sy_top, element20.sx_bottom\n")
    ids = list(shells(e, "element").astype(int))
    o = r["summary"]["element_stress"]["outputs"]
    assert o["element8.sy_top"]["design"] == pytest.approx(shells(e, "sy_top")[ids.index(8)], rel=1e-5)
    assert o["element20.sx_bottom"]["design"] == pytest.approx(shells(e, "sx_bottom")[ids.index(20)], rel=1e-5)
    assert 0.5 < o["element8.sy_top"]["N0"] < 50
    e2 = run(tmp_path, "g2", text.replace("intensity 2", "intensity 4"))[1]
    assert shells(e2, "von_mises") == pytest.approx(2 * shells(e, "von_mises"), rel=1e-5)


def test_discrete_gust_total_with_initial_trim(tmp_path):
    """With initial_trim the stresses contain the trimmed flight: a vanishing gust leaves the element forces of the trim."""
    res = {}
    for name, cfg, over in (("trim", "config_level_flight.txt", {}), ("gust", "config_total_loads_gust.txt", {"gust_velocity": 1e-6})):
        out = tmp_path / name
        launcher.run_config(str(ROOT / "configs/maneuver/ex7" / cfg), output_dir=str(out), verbose=False,
                            overrides={"element_stress": True, **over})
        res[name] = [read_result(str(out / f)) for f in ("results.txt", "element_stress.txt")]
        assert res[name][0]["status"] == "ok", res[name][0].get("error")
    s = res["gust"][0]["summary"]["element_stress"]
    assert s["total"] is True
    a, b = (res[k][1]["bars"] for k in ("trim", "gust"))
    f = lambda t, k: np.array([r[k] for r in t], float)                                   # noqa: E731
    for k in ("moment_1b", "shear_1"):
        assert np.abs(f(a, k) - f(b, k)).max() < 1e-3 * np.abs(f(a, k)).max(), k


def test_config_checks():
    base = "model gust\nmode discrete\nvelocity 30\n"
    assert "CFG-STRESS-002" in codes(base + "stress_outputs element1\n")
    assert codes(base.replace("discrete", "continuous") + "stress_outputs element1.von_mises\n")["CFG-STRESS-002"].severity.name == "ERROR"
    assert "CFG-STRESS-002" not in codes(base + "stress_outputs Element1.von_mises\n")
    t = codes("model transient\nmode force\nvelocity 30\nload1 node=60 dof=fz shape=step amp=1\nnonlinear1 cubic node=60 dof=fz k3=1\n")
    assert "CFG-STRESS-003" in t
    beam = {d.code for d in resolve(parse_text("model gust\nmode discrete\nstructure goland\nvelocity 100\nelement_stress true\n"))[1].diagnostics}
    assert "CFG-STRESS-001" in beam
