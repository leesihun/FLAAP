"""Over-determined trim: least drag, element results in the objective and in the constraints (trim_objective)."""
from pathlib import Path

import numpy as np
import pytest

from flaap.io.nastran_aero import trim_equivalents
from flaap.io.results_txt import read_result
from flaap.launcher import run_config
from flaap.launcher.parser import parse_text
from flaap.launcher.specs import resolve
from test_trim_ext import DEMO, run
from test_zaero_deck import LATERAL, _c7, _read

FSW = Path(__file__).parents[1] / "configs/trim/ex22/config_fsw_min_drag.txt"
TAIL = dict(applied_force1="name=tail at=6.5,0,0 dof=fz")


def fsw(tmp_path, name, **kv):
    """The shipped case with some keys changed (an empty value removes the key)."""
    lines = [ln for ln in FSW.read_text(encoding="utf-8").splitlines()
             if ln.strip() and not ln.startswith("%") and ln.split()[0] not in ("output_dir", *kv)]
    lines = [ln.replace("fsw_half.bdf", (FSW.parent / "fsw_half.bdf").as_posix()) for ln in lines]
    lines += [f"{k} {x}" for k, x in kv.items() if x != ""]
    cfg = tmp_path / f"{name}.txt"
    cfg.write_text("\n".join(lines) + "\n", encoding="utf-8")
    r = run_config(cfg, output_dir=tmp_path / name, verbose=False)
    assert r["status"] == "ok", r["error"]
    return r["summary"]


@pytest.mark.parametrize("kind, key", [("induced_drag", "CDi_trim"), ("pressure_drag", "CD_pressure_trim")])
def test_least_drag_is_the_bottom_of_a_scan(tmp_path, kind, key):
    """The tail force is the redundant variable; the drag of the determined trims at given tail forces is a parabola
    whose lowest point is the solved trim."""
    a = run(tmp_path, "a", trim_free="alpha, elevator, tail", trim_objective=kind, **TAIL)
    assert a["trim_kind"] == "minimum" and a["objective"] == pytest.approx(a[key], rel=1e-9)
    F = a["applied_forces"]["tail"]
    step = 0.2 * a["weight_N"]
    at = [run(tmp_path, f"s{i}", trim_free="alpha, elevator", trim_objective=kind,
              applied_force1=f"name=tail at=6.5,0,0 dof=fz amp={F + d!r}")[key] for i, d in enumerate((-step, 0.0, step))]
    assert at[1] == pytest.approx(a[key], rel=1e-6)
    c2, c1, _ = np.polyfit([-1.0, 0.0, 1.0], at, 2)
    assert c2 > 0 and abs(c1 / (2 * c2)) < 1e-3


def test_load_weight_with_capitals(tmp_path):
    """List values are read in lower case: the station label root.Mx is found all the same, and its weight acts."""
    kw = dict(trim_free="alpha, elevator, tail", **TAIL)
    a = run(tmp_path, "a", **kw)
    b = run(tmp_path, "b", **kw, trim_load_weights="root.Mx, 1000")
    assert abs(b["loads"]["root.Mx"]) < abs(a["loads"]["root.Mx"])
    lim = 0.5 * (abs(a["loads"]["root.Mx"]) + abs(b["loads"]["root.Mx"]))
    c = run(tmp_path, "c", **kw, trim_constraints=f"root.Mx, {-lim!r}, {lim!r}")
    assert abs(c["loads"]["root.Mx"]) == pytest.approx(lim, rel=1e-6)


def test_least_drag_and_stress_against_zaero(tmp_path):
    """ZAERO 9.2 Applications Manual Vol. 1, case 3 of section 4 (Table 4.8 and listing 4.6, pp. 4-37 to 4-45), flexible:
    ALPHA 14.17, CANARD 17.03, TEFLAP 15.0 deg (limit), CDL 0.35662, stress terms 0.74120 and 0.25711, sum 1.3549."""
    s = fsw(tmp_path, "zaero")
    assert s["alpha_deg"] == pytest.approx(14.17, rel=0.03)
    assert s["controls_deg"]["elev"] == pytest.approx(17.03, abs=2.6)
    assert s["controls_deg"]["aileron"] == pytest.approx(15.0) and s["active_limits"] == {"aileron": "upper"}
    assert s["CD_pressure_trim"] == pytest.approx(0.35662, rel=0.06)
    e = s["element_loads"]
    terms = [(e[f"element110.{k}"] / 8.7415e6) ** 2 for k in ("sa1", "sb1")]
    assert terms == pytest.approx([0.74120, 0.25711], rel=0.03)
    assert s["objective"] == pytest.approx(s["CD_pressure_trim"] + sum(terms), rel=1e-6)
    assert s["objective"] == pytest.approx(1.3549, rel=0.04)
    assert abs(s["constraint_values"]["aileron.hinge"]) < 1220.2


def test_element_result_is_that_of_the_stress_file(tmp_path):
    s = fsw(tmp_path, "file")
    t = (tmp_path / "file" / "element_stress.txt").read_text(encoding="utf-8")
    assert read_result(tmp_path / "file" / "element_stress.txt")
    row = next(ln.split() for ln in t.splitlines() if ln.split()[:1] == ["110"])
    nums = [float(x) for x in row if x.replace("-", "").replace("+", "").replace(".", "").replace("e", "").isdigit()]
    for k in ("sa1", "sb1"):
        assert any(x == pytest.approx(s["element_loads"][f"element110.{k}"], rel=1e-5) for x in nums), k


def test_stress_as_a_constraint(tmp_path):
    a = fsw(tmp_path, "a", trim_load_weights="", trim_constraints="", control_limits="")
    v = 0.9 * 7.6e6
    b = fsw(tmp_path, "b", trim_load_weights="", control_limits="", trim_constraints=f"element110.sa1, {-v}, {v}")
    assert abs(b["constraint_values"]["element110.sa1"]) <= v * (1 + 1e-6)
    assert b["CD_pressure_trim"] >= a["CD_pressure_trim"] - 1e-9


@pytest.mark.parametrize("extra, code", [
    ("trim_objective drag", "CFG-VALUE-001"), ("trim_objective induced_drag\nmach 1.2", "CFG-TRIM-015"),
    ("trim_load_weights element5.von_mises, 1e6", "CFG-VALUE-001"), ("trim_load_weights element5.sa1, 1e6", "CFG-STRESS-001")])
def test_refused_settings(extra, code):
    base = {k: x for k, x in DEMO.items() if k != "mach" or "mach" not in extra}
    rep = resolve(parse_text("\n".join(f"{k} {str(x).lower()}" for k, x in base.items()) + "\ntrim_free alpha, elevator, "
                             "tail\napplied_force1 name=tail at=6.5,0,0 dof=fz\n" + extra + "\n"))[1]
    assert any(d.code == code for d in rep.diagnostics), [(d.code, d.message) for d in rep.diagnostics]


def _deck(tmp_path, on_trim, *cards, idobj="", idcons=""):
    base = [c for c in LATERAL if c[0] != "TRIMVAR"]
    return _read(tmp_path, _c7(), *base, ("AESURFZ", "ELEV", "SYM", 9, 61), ("AESURFZ", "FLAP", "SYM", 9, 62),
                 ("TRIMVAR", 1, "ALPHA", -50.0, 50.0), ("TRIMVAR", 2, "ELEV", -40.0, 40.0), ("TRIMVAR", 3, "FLAP", -15.0, 15.0),
                 *cards, ("TRIM", 100, 10, 1000.0, idobj, idcons, *[""] * 5, 50.0, *[""] * 5, "G", "NONE", "NONE", 1.0,
                          "NONE", 0.0, "NONE", "", *on_trim))


def test_zaero_objective_cards(tmp_path):
    """TRIMVAR limits and TRIMOBJ / TRIMCON (Applications Manual, TRIM 300 of the forward swept wing, pp. 4-9, 4-10)."""
    free = (1, "FREE", 2, "FREE", 3, "FREE")
    drag = (11, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0)
    cdl = ("TRIMFNC", 11, "AERO", "CDL", "", "", "INDUCED.")
    t, = trim_equivalents(_deck(tmp_path, free, cdl, ("TRIMOBJ", 10, *[""] * 7, *drag), idobj=10))
    assert t["keys"]["trim_objective"] == "pressure_drag" and not t["rest"] and not t["unmapped"]
    assert t["limits"] == ["alpha", -50.0, 50.0, "elev", -40.0, 40.0, "flap", -15.0, 15.0]
    # the stress of a DMI matrix and the hinge moment of a box set are named, not guessed
    t, = trim_equivalents(_deck(tmp_path, free, cdl, ("TRIMFNC", 30, "MODAL", "DMI", "RHS", "SBAR110", "ABAR110"),
                                ("TRIMFNC", 12, "AERO", "LOADMOD", "RHS", 100),
                                ("TRIMOBJ", 10, *[""] * 7, *drag, 30, 0.3e-10, 0.0, 2.0, 0.0, 0.0, 0.0, 1.0),
                                ("TRIMCON", 20, *[""] * 7, 12, 0.0, 2.0, "LT", 810000.0), idobj=10, idcons=20))
    assert len(t["rest"]) == 2 and "SBAR110" in t["rest"][0] and "trim_constraints" in t["rest"][1]
    # as many free variables as equations: the side constraints are not active
    t, = trim_equivalents(_deck(tmp_path, (1, "FREE", 2, "FREE", 3, 1.0)))
    assert not t["limits"] and "trim_objective" not in t["keys"]


@pytest.mark.parametrize("cfg, way", [
    ("ex1/config_demo_trim.txt", {"elevator": "trailing edge down"}),
    ("ex5/config_plate_roll_trim.txt", {"aileron": "trailing edge down on the right side, up on the left"}),
    ("ex22/config_fsw_min_drag.txt", {"elev": "trailing edge down", "aileron": "trailing edge up",
                                      "rudder": "trailing edge left"})])
def test_which_way_a_positive_deflection_goes(cfg, way):
    """A controlN surface is positive trailing edge down; a deck control follows the hinge axis of its deck."""
    from flaap.launcher.builder import build_case
    from flaap.launcher.trim_ext import control_sense
    f = FSW.parents[1] / cfg
    v, _ = resolve(parse_text(f.read_text(encoding="utf-8")))
    case = build_case(dict(v, k_list=[0.0]), f.parent, with_controls=True, log=lambda *a: None)
    assert {c: control_sense(case, c) for c in case.controls} == way
