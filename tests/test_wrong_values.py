"""Wrong values that the preflight must name: a choice that does not exist, numbers that are not finite, short rows."""
import re
from pathlib import Path

import pytest

from flaap.launcher import parse_text, resolve, run_config
from flaap.launcher.diagnostics import Severity

ROOT = Path(__file__).resolve().parent.parent


def _example(folder):
    return next(Path("configs", folder).glob("config_*.txt"))


def _with(folder, key, value):
    p = _example(folder).resolve()
    text = re.sub(rf"(?m)^{key}[ \t=].*$", "", p.read_text(encoding="utf-8")) + f"\n{key} {value}\n"
    return text, p


def _errors(folder, key, value):
    _, rep = resolve(parse_text(*_with(folder, key, value)))
    return [d for d in rep.diagnostics if d.field == key and d.severity is Severity.ERROR]


@pytest.mark.parametrize("folder, key, good", [
    ("aero/ex11", "heating_wall", "radiation"), ("aero/ex11", "heating_flow", "Laminar"),
    ("ase/ex8", "response_input", "step"), ("trim/ex22", "body_thickness", "off"),
    ("flutter/ex1", "rigid_body_shapes", "ideal")])
def test_a_choice_that_does_not_exist(folder, key, good):
    d = _errors(folder, key, "abc")
    assert len(d) == 1 and "Choose one of" in d[0].message
    assert not _errors(folder, key, good)


@pytest.mark.parametrize("key, value", [("altitude", "1e400"), ("damping", "1e400"), ("velocities", "10, 1e999, 5"),
                                        ("surface1", "wing, 0, 0, 0, 1e400, 0, 6, 0, 1.8, 8, 12")])
def test_numbers_must_be_finite(key, value):
    d = _errors("flutter/ex1", key, value)
    assert d and "not a finite number" in d[0].message


def test_rows_that_stopped_the_check():
    assert _errors("flutter/ex59", "attach1", "1e400")
    text, p = _with("tsd/ex11", "surface1", "")
    _, rep = resolve(parse_text(text, p))
    assert any(d.severity is Severity.ERROR for d in rep.diagnostics)


def test_text_for_the_frequencies_of_own_matrices():
    assert _errors("ase/ex16", "gaf_replace_k", "abc")


def test_unknown_control_names_its_field(tmp_path):
    from flaap.io.results_txt import read_result
    text, _ = _with("trim/ex3", "control", "abc")
    cfg = tmp_path / "case.txt"
    cfg.write_text(text, encoding="utf-8")
    run_config(str(cfg), output_dir=str(tmp_path / "out"), verbose=False, overrides={"plots": False})
    r = read_result(tmp_path / "out" / "results.txt")
    assert r["status"] == "error" and r["error_field"] == "control" and "aileron" in r["error"]


@pytest.mark.parametrize("folder, key, value", [
    ("maneuver/ex7", "rigid_body_axes", "plunge, pitch, plunge"), ("flutter/ex14", "hinge_dof", "aileron, aileron"),
    ("aero/ex1", "deflections", "aileron, 10, aileron, 5"), ("maneuver/ex1", "control_limits", "elevator, -9, 9, elevator, -5, 5"),
    ("ase/ex8", "response_table", "0, 0, 0.1, 0.01, 0.05, 0.02"), ("maneuver/ex3", "command_table", "0, 0, 0.2, -2, 0.1, 3")])
def test_one_name_twice_and_times_that_go_back(folder, key, value):
    d = _errors(folder, key, value)
    assert [x.code for x in d] == ["CFG-VALUE-009"]


def test_a_step_in_a_time_table_is_allowed():
    assert not _errors("ase/ex8", "response_table", "0, 0, 0.1, 0, 0.1, 0.02")


def test_store_inertia_with_products():
    assert not _errors("ase/ex12", "store_inertia", "4, 60, 60, -1, 2, 5")          # products may be negative
    assert _errors("ase/ex12", "store_inertia", "4, 60, 60, 4, 60, 60")
    assert _errors("ase/ex12", "store_inertia", "-4, 60, 60")


def test_body_grids_need_grid_ids():
    assert _errors("flutter/ex47", "body_grids1", "nan")


def _aero_deck(tmp_path, old, new):
    from flaap.io.nastran_aero import read_aero_deck
    text = Path("configs/flutter/ex36/wing_tiptank_aero.bdf").read_text(encoding="utf-8")
    assert old in text
    p = tmp_path / "deck.bdf"
    p.write_text(text.replace(old, new), encoding="utf-8")
    return read_aero_deck(str(p))


@pytest.mark.parametrize("box1, box2, word", [("1000", "", "BOX2 is empty"), ("", "1199", "BOX1 is empty"),
                                              ("1199", "1000", "before the first box")])
def test_spline_card_without_its_box_range(tmp_path, box1, box2, word):
    from flaap.io.nastran_aero import AeroDeckError
    with pytest.raises(AeroDeckError, match=word):
        _aero_deck(tmp_path, "SPLINE1 70      1000    1000    1199    ", f"SPLINE1 70      1000    {box1:<8}{box2:<8}")


def test_mass_unit_parameter_that_is_text():
    from types import SimpleNamespace

    from flaap.io import nastran_aero as na
    deck = SimpleNamespace(params={"WTMASS": "abc"}, path="deck.bdf", run_deck=True)
    f = next(x for x in vars(na).values() if callable(x) and "With AUNITS = WTMASS" in (x.__doc__ or ""))
    with pytest.raises(na.AeroDeckError, match="WTMASS"):
        f(deck, {}, None)


def test_static_deformation_of_a_model_with_a_free_motion():
    import numpy as np

    from flaap.errors import InputError
    from flaap.trim import divergence
    assert divergence(np.diag([4.0, 9.0]), np.diag([2.0, 1.0])) == pytest.approx(2.0)
    with pytest.raises(InputError) as e:
        divergence(np.diag([0.0, 9.0]), np.eye(2))
    assert e.value.field_name == "rigid_body_axes"


def test_element_size_of_a_geometry():
    from flaap.errors import InputError
    from flaap.structures.geometry_modal import DEFAULT_ELEMENTS, _element_size
    assert _element_size(0.03, 0.001, 0.1, 3) == 0.03
    h = _element_size(None, 0.001, 0.1, 3)                       # a thin plate: 1/15 of the thickness is too fine
    assert 0.1 / (h ** 3 / (6 * 2 ** 0.5)) == pytest.approx(DEFAULT_ELEMENTS)
    assert _element_size(None, 0.2, 0.1, 3) == 0.2
    with pytest.raises(InputError) as e:
        _element_size(1e-4, 0.001, 0.1, 3)
    assert e.value.field_name == "mesh_size"


@pytest.mark.parametrize("folder", ["gust/ex6"])
def test_worst_gust_needs_a_turbulence_intensity(folder):
    assert _errors(folder, "turbulence_intensity", "0")
    assert not _errors(folder, "turbulence_intensity", "10")


def test_cruise_speed_below_the_stall_speed():
    from flaap.errors import InputError
    from flaap.vn_diagram import vn_diagram
    given = "vn_mass 1000\nvn_wing_area 16\nvn_vc"                    # the preflight knows the stall speed: 26.7 m/s
    for vc, bad in (("20", True), ("60", False)):
        text, p = _with("trim/ex17", "vn_vc", vc)
        _, rep = resolve(parse_text(text.replace("\nvn_vc", "\n" + given, 1), p))
        assert any(d.field == "vn_vc" and "stall speed" in d.message for d in rep.diagnostics) is bad
    with pytest.raises(InputError) as e:                             # mass and area of the model: found in the run
        vn_diagram(1000.0, 16.0, 1.5, 1.4, 20.0)
    assert e.value.field_name == "vn_vc"


def test_wing_body_method_without_a_body(tmp_path):
    p = Path("configs/trim/ex12/config_demo_wingbody_trim.txt")
    cfg = tmp_path / "case.txt"
    cfg.write_text(re.sub(r"(?m)^body1 .*$", "", p.read_text(encoding="utf-8")), encoding="utf-8")
    rep = resolve(parse_text(cfg.read_text(encoding="utf-8"), p.resolve()))[1]
    assert [(d.code, d.field) for d in rep.roots() if d.severity == "error"] == [("CFG-BODY-017", "body1")]


def _free_deck(mode, extra=""):
    folder = ROOT / "configs/trim/ex15"
    text = next(folder.glob("config_*.txt")).read_text(encoding="utf-8")
    text = re.sub(r"(?m)^(rigid_body_axes|output_dir)\s.*$", "", text)
    text = re.sub(r"(?m)^mode\s.*$", f"mode {mode}", text) + f"\nplots false\n{extra}"
    return resolve(parse_text(text, folder / "config_test.txt"))[0], folder


def test_free_flying_model_without_declared_motions():
    from flaap.launcher.builder import build_case, method_stop
    vals, folder = _free_deck("derivatives")
    case = build_case(vals, folder, log=lambda *a: None)
    assert method_stop(case).field_name == "rigid_body_axes"
    vals, folder = _free_deck("derivatives", "rigid_body_axes plunge, pitch\n")
    assert method_stop(build_case(vals, folder, log=lambda *a: None)) is None


def test_divergence_of_a_free_flying_model_holds_the_rigid_motions(tmp_path):
    """The elastic modes at a fixed attitude: the same dynamic pressure as trim / control gives."""
    from flaap.io.results_txt import read_result
    q = {}
    for mode in ("divergence", "control"):
        folder = ROOT / "configs/trim/ex15"
        text = next(folder.glob("config_*.txt")).read_text(encoding="utf-8")
        text = re.sub(r"(?m)^(rigid_body_axes|output_dir)\s.*$", "", text)
        text = re.sub(r"(?m)^mode\s.*$", f"mode {mode}", text).replace("ha144a.bdf", (folder / "ha144a.bdf").as_posix())
        cfg = tmp_path / f"{mode}.txt"
        cfg.write_text(text, encoding="utf-8")
        run_config(str(cfg), output_dir=str(tmp_path / mode), verbose=False, overrides={"plots": False})
        res = read_result(tmp_path / mode / "results.txt")
        assert res["status"] == "ok", res["error"]
        q[mode] = res["summary"]["q_divergence"]
    assert q["divergence"] == pytest.approx(q["control"], rel=1e-6)


@pytest.mark.parametrize("mach_keys, read", [("mach 0.6\nmach_list 0.6, 1.5", True), ("mach 1.5", True),
                                             ("mach 0.6\nmach_list 0.6, 0.9", False)])
def test_section_thickness_with_automatic_method(mach_keys, read):
    """aero_method auto takes zona7 above Mach 1, also at one Mach number of mach_list: the thickness is read there."""
    from flaap.launcher.specs import ROUTES, key_is_read, reads_zona7
    cfg = ROOT / "configs/flutter/ex45/config_wing_tiptank_through_mach1.txt"
    lines = [x for x in cfg.read_text(encoding="utf-8").splitlines() if not x.startswith(("mach ", "mach_list"))]
    pc = parse_text("\n".join(lines) + f"\n{mach_keys}\nthickness_section biconvex, 0.06\n", cfg)
    vals, rep = resolve(pc)
    ignored = [d for d in rep.diagnostics if d.code == "CFG-KEY-003" and d.field == "thickness_section"]
    assert reads_zona7(vals) is read and bool(ignored) is not read
    if read:
        assert key_is_read(ROUTES["flutter"], "pk", "thickness_section", vals)


@pytest.mark.parametrize("folder, code", [("freeplay/ex1", "CFG-NL-016"), ("ase/ex1", "CFG-VALUE-010"),
                                          ("transient/ex1", "CFG-VALUE-010")])
def test_far_too_many_time_steps(folder, code):
    """The record of 1e10 time steps does not fit in memory: named before the run, and the check itself stays small."""
    text, p = _with(folder, "dt", "5e-6")
    text = re.sub(r"(?m)^t_end[ \t=].*$", "", text) + "\nt_end 80000\n"
    _, rep = resolve(parse_text(text, p))
    d = [d for d in rep.diagnostics if d.field == "dt" and d.severity is Severity.ERROR]
    assert [x.code for x in d] == [code] and "too short" in d[0].message


def test_memory_error_is_said_in_words():
    from flaap.launcher.diagnostics import from_exception
    assert "memory" in from_exception(MemoryError("Unable to allocate 119. GiB"))["message"]


@pytest.mark.parametrize("cfg, line", [
    ("flutter/ex40/config_beam_pk.txt", "altitudes 0, 11000, 45"),
    ("flutter/ex9/config_plate_piston_M2.txt", "ground_height 2.0"),
    ("modal/ex9/config_gmsh_plate.txt", "grid_force_balance true"),
    ("trim/ex17/config_demo_load_survey.txt", "aero_deck_trim 1"),
])
def test_an_ignored_setting_does_not_reach_the_run(cfg, line):
    """The check says 'ignored': the values of the run are those without the line (some routes only look at whether
    a key is given, and stopped or wrote other results)."""
    path = ROOT / "configs" / cfg
    text = path.read_text(encoding="utf-8")
    base, _ = resolve(parse_text(text, path))
    vals, rep = resolve(parse_text(text + "\n" + line + "\n", path))
    key = line.split()[0]
    assert [d.code for d in rep.diagnostics if d.field == key and d.severity.name == "WARNING"]
    assert vals == base


def test_ignored_numbered_rows_leave_together():
    path = ROOT / "configs/transient/ex1/config_goland_tip_pulse.txt"
    text = path.read_text(encoding="utf-8") + "\nstore1 node=1 mass=10 t=0.1\nstore2 node=2 mass=10 t=0.1\n"
    vals, rep = resolve(parse_text(text, path))
    assert any(d.code == "CFG-KEY-003" and d.field == "store1" for d in rep.diagnostics)
    assert not [k for k in vals if k.startswith("store") and k[5:].isdigit()]


@pytest.mark.parametrize("cfg, line, says", [
    ("flutter/ex1/config_goland_pk.txt", "control_mass 3", "hinge_dof"),              # needs another key
    ("flutter/ex1/config_goland_pk.txt", "structure_file x.f06", "structure"),        # this structure reads no file
    ("flutter/ex1/config_goland_pk.txt", "body_method slender", "bod"),               # there is no body
    ("transient/ex1/config_goland_tip_pulse.txt", "hinge_inertia 0.3", "a control moves"),
    ("modal/ex2/config_plate_modal.txt", "damping 0.02", ""),                         # frequencies are undamped
])
def test_a_key_without_effect_is_reported(cfg, line, says):
    path = ROOT / "configs" / cfg
    text = path.read_text(encoding="utf-8")
    key = line.split()[0]
    text = re.sub(rf"(?m)^{key}[ \t=].*$", "", text)
    vals, rep = resolve(parse_text(text + "\n" + line + "\n", path))
    said = [d for d in rep.diagnostics if d.field == key and d.code in ("CFG-KEY-003", "CFG-KEY-002")]
    assert len(said) == 1 and "ignored" in said[0].message and says in said[0].message, [d.message for d in rep.diagnostics]


def test_box_range_of_the_automatic_wing_is_not_called_unused():
    """kmax sizes the boxes of a planform that is found from the structure, also with a k_list."""
    path = ROOT / "configs/flutter/ex1/config_goland_pk.txt"
    for structure, hit in (("goland", True), ("nastran", False)):
        text = (f"model flutter\nmode pk\nstructure {structure}\nstructure_file wing.f06\nkmax 1\nk_list 0.1, 0.5\n"
                "velocities 50, 200, 5\nmach 0\ndensity 1.2\n")
        _, rep = resolve(parse_text(text, path))
        assert bool([d for d in rep.diagnostics if d.field == "kmax" and "ignored" in d.message]) is hit


@pytest.mark.parametrize("cfg, line, says", [
    ("aero/ex1", "deflections nope, 2", "no control surface 'nope'"),
    ("flutter/ex35", "spc_set 987", "no SPC set 987"),
    ("flutter/ex35", "fe_factors E:98765, 1.1", "no such item"),
])
def test_a_name_the_model_does_not_have_stops_before_the_run(cfg, line, says):
    path = sorted((ROOT / "configs" / cfg).glob("config_*.txt"))[0]
    key = line.split()[0]
    text = re.sub(rf"(?m)^{key}[ \t=].*$", "", path.read_text(encoding="utf-8"))
    _, rep = resolve(parse_text(text + "\n" + line + "\n", path))
    said = [d for d in rep.diagnostics if d.severity is Severity.ERROR]
    assert [d.field for d in said] == [key] and says in said[0].message and said[0].hint
