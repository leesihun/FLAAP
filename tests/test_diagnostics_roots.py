"""One wrong value is shown as one problem, and wrong values never end the preflight with a Python error."""
from pathlib import Path

import pytest

from flaap.launcher import parse_text, resolve
from flaap.launcher.diagnostics import DiagnosticReport, Severity, render_report

ROOT = Path(__file__).resolve().parents[1] / "configs"
GOLAND = "flutter/ex1/config_goland_pk.txt"


def check(example, **changed):
    """The preflight report of a shipped example with some settings replaced."""
    path = ROOT / example
    lines = [line for line in path.read_text(encoding="utf-8").splitlines()
             if not (line.split() and line.split()[0] in changed)]
    text = "\n".join(lines + [f"{k} {v}" for k, v in changed.items() if v is not None])
    return resolve(parse_text(text, path))[1]


def errors(report):
    return [d for d in report.roots() if d.severity is Severity.ERROR]


def test_consequences_are_marked_and_counted_once():
    report = DiagnosticReport()
    report.add("CFG-TYPE-002", Severity.ERROR, "x must be a number.", field_name="x")
    report.add("CFG-OTHER-001", Severity.ERROR, "x does not fit y.", field_name="x")
    report.add("CFG-OTHER-001", Severity.ERROR, "z does not fit y.", field_name="z")
    report.mark_consequences()
    assert sorted(d.field for d in errors(report)) == ["x", "z"]
    assert list(report.root_counts().values())[0] == 2
    assert report.has_errors()
    text = render_report(report)
    assert "2 errors" in text and "Follows from it: x does not fit y." in text


@pytest.mark.parametrize("key, value", [("mach", "abc"), ("bref", "0"), ("density", "-1"), ("nmodes", "-1")])
def test_one_wrong_value_is_one_problem(key, value):
    found = errors(check(GOLAND, **{key: value}))
    assert [d.field for d in found] == [key], [(d.code, d.field, d.message) for d in found]


@pytest.mark.parametrize("example, changed", [
    ("ase/ex7/config_goland_general_turbulence.txt", {"mach": "-1"}),
    ("ase/ex3/config_goland_gla.txt", {"tsd_mean_axes": "-1", "tsd_mean_file": "flow.q"}),
    ("flutter/ex13/config_goland_zona6.txt", {"bref": "0"}),
])
def test_wrong_values_that_ended_with_a_python_error(example, changed):
    assert errors(check(example, **changed))


@pytest.mark.parametrize("example, field, value, code", [
    ("trim/ex4/config_calculix_loads.txt", "structure", "calculix, calculix", "CFG-TYPE-001"),
    (GOLAND, "aero_method", "dlm, zona7", "CFG-TYPE-001"),
    (GOLAND, "mode", "pk, k", "CFG-ROUTE-002"),
    ("maneuver/ex7/config_level_flight.txt", "aero_deck", "missing.bdf", "CFG-PATH-001"),
    ("transient/ex7/config_goland_aileron_freeplay_pulse.txt", "hinge_frequency", "none", "CFG-HINGE-001"),
    ("trim/ex15/config_ha144a_deck.txt", "rigid_modes", "0", "CFG-STRUCT-006"),
    ("freeplay/ex4/config_section_bifurcation.txt", "freeplay_deg", "0", "CFG-NL-026"),
    ("transient/ex5/config_goland_tip_force_frequency.txt", "station1", "root, 0.0, 0.05, 0.05, 0.0, 0.0, 1.0, 0.0", "CFG-TYPE-002"),
    ("aero/ex1/config_plate_aileron_roll.txt", "deflections", "10.0", "CFG-TYPE-002"),
    ("aero/ex3/config_goland_planform_steady.txt", "airfoil", "flat, flat", "CFG-JIG-004"),
    ("uvlm/ex3/config_plunge_thrust.txt", "ncycles", "0.004", "CFG-RANGE-010"),
    ("ase/ex1/config_section_afs.txt", "feedback_gains", "1.6, 0.16, -18.0", "CFG-ASE-010"),
    ("aero/ex2/config_plate_aileron_steady.txt", "airfoil", "abc", "CFG-JIG-004"),
    ("maneuver/ex6/config_plate_aileron_net_loads.txt", "plate_tip_le", "0.35, 0.0", "CFG-PLATE-003"),
    ("aero/ex1/config_plate_aileron_roll.txt", "control1", "aileron, nosurface, 0.8, 0.5, 0.9", "CFG-VALUE-006"),
    ("modal/ex9/config_gmsh_plate.txt", "mesh_save", "wing", "CFG-PATH-002"),
    ("modal/ex4/config_ansys_modal.txt", "bulk_file", "missing.dat", "CFG-PATH-001"),
    ("ase/ex1/config_section_afs.txt", "sensors", "pitch, abc, plunge, plunge_rate", "CFG-ASE-007"),
    ("aero/ex9/config_elastica.txt", "surface1", "wing, 0, 0, 0, 0.25, 0, 1, 0.25, 0.25, 6, 18", "CFG-ELASTICA-007"),
    ("aero/ex9/config_elastica.txt", "mach", "1.1", "CFG-RANGE-002"),
    ("transient/ex7/config_goland_aileron_freeplay_pulse.txt", "control_mass", "none", "CFG-HINGE-002"),
])
def test_list_for_one_choice_and_missing_files(example, field, value, code):
    found = [d for d in errors(check(example, **{field: value})) if d.field == field]
    assert [d.code for d in found] == [code]


def test_lag_data_that_need_more_mass_than_the_blade_has():
    found = [d for d in errors(check("whirl/ex7/config_whirl_wing_proprotor.txt", rotor_radius="1.0", rotor_blade_mass="20")) if d.code == "CFG-WHIRL-045"]
    assert len(found) == 1 and "blade" in found[0].message


def test_an_error_flaap_raises_itself_is_an_input_error():
    import numpy as np
    from flaap.launcher.diagnostics import _setting_in, from_exception
    from flaap.launcher.flutter_ext import _matched_mach

    def record(call):
        with pytest.raises(ValueError) as e:
            call()
        return from_exception(e.value)
    rec = record(lambda: _matched_mach([], 0.0, 0.0, sound=-1.0))
    assert rec["message"] == "Positive finite sound speed required" and "field" not in rec
    assert record(lambda: np.zeros(3) + np.zeros(2)) is None                    # raised by numpy: a program error
    assert record(lambda: _matched_mach([], 0.0, 0.0, sound="fast")) is None    # a failed conversion inside FLAAP
    assert _setting_in("mode margins needs a control law (feedback_gains or elementN)") == "feedback_gains"
    assert _setting_in("give surface1 to re-orient it") == "surface1"


def test_none_for_a_list_of_numbers_means_not_given():
    path = ROOT / "freeplay/ex5/config_goland_aileron_freeplay_df.txt"
    text = path.read_text(encoding="utf-8")
    lines = [x for x in text.splitlines() if not x.startswith("tm_velocities")]
    values, report = resolve(parse_text("\n".join(lines + ["tm_velocities none"]), path))
    assert not errors(report) and "tm_velocities" not in values


def test_plain_run_errors_name_their_setting():
    from flaap.launcher.diagnostics import from_exception
    found = from_exception(ValueError("trim_free: 'abc' is not a trim variable of this model"))
    assert found["field"] == "trim_free" and not found["message"].startswith("trim_free")
    assert from_exception(ValueError("control_schedule1: 0 is not a control"))["field"] == "control_schedule1"
    assert from_exception(ValueError("control_limits tail: min 5 is above max 1"))["field"] == "control_limits"
    assert from_exception(ValueError("mode shapes are singular")) is None
    assert from_exception(ValueError("shapes: (2,) and (3,)")) is None


def test_rigid_modes_come_on_with_the_rigid_body_axes():
    rep = check("trim/ex20/config_ha144a_free.txt", rigid_modes=None)
    assert not errors(rep)
    assert [d.code for d in rep.diagnostics if d.field == "rigid_modes"] == ["CFG-DEFAULT-001"]


@pytest.mark.parametrize("changed, words, hint", [
    ({"aero_method": "strip"}, "the method here is strip", "aero_method dlm"),
    ({"aero_method": "dlm", "mach": "1.2"}, "the Mach number is 1.2", "remove the tsd_increment line"),
])
def test_tsd_increment_refusal_names_the_reason(changed, words, hint):
    found = [d for d in check(GOLAND, tsd_increment="goland", **changed).diagnostics if d.code == "CFG-TSD-011"]
    assert len(found) == 1 and words in found[0].message and found[0].hint == hint


def test_thickness_name_as_camber_line():
    example = next((ROOT / "tsd/ex10").glob("config_*.txt")).relative_to(ROOT).as_posix()
    found = [d for d in errors(check(example, tsd_camber="naca65a004")) if d.field == "tsd_camber"]
    assert len(found) == 1 and "tsd_thickness" in found[0].hint


def test_control_on_a_surface_of_a_preset_that_does_not_exist():
    """The surfaces of a preset are known only when it is built: the build names the control and the surfaces."""
    from flaap.errors import InputError
    from flaap.launcher import builder
    path = ROOT / GOLAND
    pc = parse_text(path.read_text(encoding="utf-8") + "\ncontrol1 aileron, wing, 0.75, 0.5, 0.9\n", path)
    with pytest.raises(InputError, match="no surface named wing. Surfaces of this model: goland") as e:
        builder.build_case(resolve(pc)[0], path.parent, log=lambda *a: None)
    assert e.value.field_name == "control1"


@pytest.mark.parametrize("example, changed, code, words", [
    ("modal/ex16", {"test_rotate": "0, 90"}, "CFG-VALUE-005", "test_rotate axis '0'"),
    ("maneuver/ex3", {"control": "elevator, elevator"}, "CFG-TYPE-001", "takes one choice"),
    ("ase/ex4", {"section_c": "500"}, "CFG-RANGE-010", "between -1"),
    ("ase/ex4", {"section_x_alpha": "2.15"}, "CFG-SECTION-003", "center of gravity"),
    ("ase/ex4", {"section_x_beta": "0.75"}, "CFG-SECTION-003", "static moment of the flap"),
])
def test_wrong_axis_and_a_list_of_controls(example, changed, code, words):
    path = next((ROOT / example).glob("config_*.txt"))
    found = errors(check(path.relative_to(ROOT), **changed))
    assert [d.code for d in found] == [code]
    assert words in found[0].message and found[0].field == next(iter(changed))


def test_a_wing_that_folds_is_an_input_error():
    from flaap.errors import InputError
    from flaap.geometry import Surface, build_mesh
    from flaap.structures.elastica import equilibrate
    mesh = build_mesh([Surface("wing", (0, 0, 0), 0.25, (0, 1, 0), 0.25, nchord=3, nspan=8)], "symmetric")
    with pytest.raises(InputError, match="past vertical") as err:
        equilibrate(mesh, 0.0, 5.0, [0.0] * mesh.n, 5000.0, 1.0)
    assert err.value.field_name == "elastica_ei" and "too soft" in err.value.hint
