"""Findings of a Studio review as a first-time loads engineer (trim / loads task on a Nastran deck): the speed and Mach
checks with the atmosphere the run uses, the speed from the Mach number, the names of the trim variables before the
run, the SPC sets of a half-model deck, the mass of a clamped bulk deck, and which station loads are the loads of the
nodal load set (grid loads) against the trim's own box sums."""
from pathlib import Path

import numpy as np
import pytest

from flaap import launcher
from flaap.io.results_txt import read_result
from flaap.launcher import specs, words_spec
from flaap.launcher.parser import parse_text

ROOT = Path(__file__).resolve().parents[1]
FSW = ROOT / "configs" / "trim" / "ex22" / "fsw_half.bdf"
WING = ROOT / "configs" / "flutter" / "ex36" / "wing_tiptank.bdf"
DEMO = "model trim\nmode static\nstructure demo_aircraft\n"


def diags(text, codes=("CFG-FLIGHT", "CFG-REQ", "CFG-VALUE-011")):
    vals, rep = specs.resolve(parse_text(text))
    return vals, [(d.code, d.severity.name, d.field, d.message, d.hint) for d in rep.diagnostics
                  if d.code.startswith(codes)]


# ------------------------------------------------------------------ speed and Mach number (finding 1)
def test_speed_against_mach_uses_the_default_atmosphere():
    """No altitude, no density: the run takes sea level, and the check compares the speed with that air (it did not)."""
    _, d = diags(DEMO + "mach 0.9\nvelocity 100\n")
    w = [x for x in d if x[0] == "CFG-FLIGHT-003"]
    assert w and w[0][1] == "WARNING" and "altitude 0" in w[0][3] and "M = 0.294" in w[0][3]
    _, d0 = diags(DEMO + "mach 0.9\nvelocity 100\naltitude 0\n")           # same answer as with altitude 0 typed
    assert [x[1] for x in d0 if x[0] == "CFG-FLIGHT-003"] == ["WARNING"]
    _, ok = diags(DEMO + "mach 0.9\nvelocity 306.26\n")
    assert not [x for x in ok if x[0] == "CFG-FLIGHT-003"]


def test_no_mach_at_high_subsonic_speed_is_a_warning():
    _, d = diags(DEMO + "velocity 306.278\n")
    w = [x for x in d if x[0] == "CFG-FLIGHT-004"]
    assert w and w[0][1] == "WARNING" and w[0][2] == "mach" and "M = 0.9" in w[0][3] and w[0][4].startswith("mach 0.9")
    _, slow = diags(DEMO + "velocity 60\n")                                 # M 0.18: incompressible is fine
    assert not [x for x in slow if x[0] == "CFG-FLIGHT-004"]


def test_velocity_from_mach_and_altitude():
    v, d = diags(DEMO + "mach 0.9\n")
    assert v["velocity"] == pytest.approx(0.9 * 340.294, rel=1e-4)
    assert [x[0] for x in d if x[0] in ("CFG-REQ-001", "CFG-FLIGHT-005")] == ["CFG-FLIGHT-005"]
    v, _ = diags(DEMO + "mach 0.8\naltitude 9000\n")
    from flaap.atmosphere import isa
    assert v["velocity"] == pytest.approx(0.8 * isa(9000.0).speed_of_sound, rel=1e-6)
    # a density alone has no known speed of sound (a wind tunnel): the speed stays required
    v, d = diags(DEMO + "mach 0.9\ndensity 0.04\n")
    assert "velocity" not in v and [x for x in d if x[0] == "CFG-REQ-001" and x[2] == "velocity"]
    # a given speed is never replaced
    v, d = diags(DEMO + "mach 0.9\nvelocity 250\n")
    assert v["velocity"] == 250 and not [x for x in d if x[0] == "CFG-FLIGHT-005"]


# ------------------------------------------------------------------ trim variable names (finding 8)
WING_CASE = ("model trim\nmode static\nstructure beam\nvelocity 50\nmach 0.1\n"
             "surface1 wing, 0,0,0,1, 0,5,0,1, 4, 8\ncontrol1 ail, wing, 0.75, 0.5, 1.0\n")


def test_trim_variable_names_are_checked_before_the_run():
    _, d = diags(WING_CASE + "trim_free ANGLEA, ail\n")
    e = [x for x in d if x[0] == "CFG-VALUE-011"]
    assert e and e[0][2] == "trim_free" and "ANGLEA is the Nastran name of alpha" in e[0][3] and e[0][4] == "trim_free alpha, ail"
    _, d = diags(WING_CASE + "trim_free alpha, elev\n")
    assert [x for x in d if x[0] == "CFG-VALUE-011" and "'elev' is not a trim variable" in x[3]]
    _, d = diags(WING_CASE + "trim_free alpha, ail\ntrim_fixed pitch_rate, 0\n")
    assert not [x for x in d if x[0] == "CFG-VALUE-011"]
    # controls of an aero deck are not known before the build: only a Nastran name is said
    _, d = diags("model trim\nmode static\nstructure nastran\nstructure_file x.bdf\naero_deck x.bdf\nvelocity 50\n"
                 "trim_free alpha, ELEV\n")
    assert not [x for x in d if x[0] == "CFG-VALUE-011" and x[2] == "trim_free"]


def test_trim_variables_are_offered_by_name_in_studio():
    w = words_spec.key_words("trim_free", "trim")
    assert (w["refers_to"], w["value_form"]) == ("trim_variables", "list")
    w = words_spec.key_words("trim_fixed", "trim")
    assert w["value_form"] == "pairs" and w["columns"][0]["refers_to"] == "trim_variables"


# ------------------------------------------------------------------ SPC sets of a half-model deck (finding 4)
def test_spc_sets_say_which_rigid_motions_they_leave_free():
    from flaap.io.nastran_fe import spc_set_freedom
    s = {x["sid"]: x for x in spc_set_freedom(str(FSW))}
    assert set(s) == {1, 2, 3} and s[1]["selected"] and not s[2]["selected"]
    assert s[1]["free"] == ["lateral", "roll", "yaw"]
    assert s[2]["free"] == ["plunge", "pitch"]
    assert s[3]["free"] == ["surge", "plunge", "pitch"]
    assert "grid 90 (components 135)" in s[1]["holds"]


def test_rigid_motion_error_names_the_constraint_set(tmp_path):
    from flaap.errors import InputError
    from flaap.launcher.builder import build_case
    text = (f"model trim\nmode static\nsymmetry symmetric\nrigid_body_axes plunge, pitch\ntrim_free alpha, ELEV\n"
            f"structure nastran\nstructure_file {FSW.as_posix()}\nunits ft_slug_s\naero_deck {FSW.as_posix()}\n"
            "rigid_modes true\nmach 0.9\nvelocity 306.3\n")
    vals, rep = specs.resolve(parse_text(text, tmp_path / "c.txt"))
    with pytest.raises(InputError) as ei:
        build_case(vals, tmp_path)
    e = ei.value
    assert e.field_name == "rigid_body_axes" and e.hint == "spc_set 2"
    assert "SPC 1 (case control)" in e.message and "SPC 2 holds" in e.message and "Choose SPC 2" in e.message


# ------------------------------------------------------------------ mass of a clamped bulk deck (finding 6)
def test_mass_of_a_clamped_bulk_deck_is_known(tmp_path):
    from flaap.launcher.builder import build_case, model_facts
    text = (f"model modal\nmode analysis\nstructure nastran\nstructure_file {WING.as_posix()}\nunits si\n")
    vals, _ = specs.resolve(parse_text(text, tmp_path / "c.txt"))
    f = model_facts(build_case(vals, tmp_path, need_aero=False))
    assert f["total_mass"]["value"] == pytest.approx(7.575, rel=1e-6)          # shell 6.075 + CONM2 1.5
    assert f["cg"]["value"] == pytest.approx([0.25, 0.89851, 0.0], abs=1e-4)


# ------------------------------------------------------------------ which station load is which (finding 2)
def _free_trim(tmp_path, mode="static", extra=""):
    cfg = tmp_path / f"config_{mode}.txt"
    cfg.write_text(f"model trim\nmode {mode}\nsymmetry symmetric\nspc_set 2\nrigid_body_axes plunge, pitch\n"
                   f"trim_free alpha, ELEV\nstructure nastran\nstructure_file {FSW.as_posix()}\nunits ft_slug_s\n"
                   f"aero_deck {FSW.as_posix()}\nrigid_modes true\nmach 0.9\nstation1 root, 9.144, 0, 0, 0, 1, 0, caero1100\n"
                   f"loads_output true\nplots false\n{extra}", encoding="utf-8")
    out = tmp_path / f"out_{mode}"
    launcher.run_config(str(cfg), output_dir=str(out), verbose=False)
    return out


def test_free_trim_station_loads_box_sum_and_grid_loads(tmp_path):
    out = _free_trim(tmp_path, extra="velocity 100\n")
    r = read_result(out / "results.txt", "results")
    sm = r["summary"]
    lt = read_result(out / "loads_trim.txt", "loads")
    net = {x["part"]: x for x in lt["stations"] if x["method"] == "fsm"}
    # the headline (grid loads) is the net station load of loads_trim.txt, the station of the load set file
    st = sm["loads_net"]["stations"]["root"]
    for c in ("Fz", "Mx", "My"):
        assert st[c] == pytest.approx(net["net"][c], rel=1e-6)
    assert sm["loads_net"]["load_set_file"] == "loads_set_net_static.bdf"
    # the trim's own station load sums the box forces beyond the cut, with the same grid inertia: it differs by the
    # air load that the beam spline puts on the grids lying on the cut plane y = 0 (they carry no bending Mx)
    box = sm["loads"]
    assert box["root.Mx"] == pytest.approx(st["Mx"], rel=1e-6)
    assert box["root.Fz"] < 0.9 * st["Fz"]
    # the wing root cut (span01) differs from the station only by the moment point: local quarter chord
    ref = sm["root_loads_ref"]
    assert sm["station_ref"]["root"] == [9.144, 0.0, 0.0] and ref["x"] < 9.144
    assert sm["root_loads"]["Fz"] == pytest.approx(box["root.Fz"], rel=1e-6)
    assert sm["root_loads"]["My"] == pytest.approx(box["root.My"] - box["root.Fz"] * (9.144 - ref["x"]), rel=1e-6)


def test_survey_has_the_grid_load_envelope_and_the_load_set_of_each_case(tmp_path):
    out = _free_trim(tmp_path, "survey", "altitude 0\nvn_vc 200\nvn_vd 250\nvn_cl_max 1.4\nvn_gusts false\n")
    sl = read_result(out / "survey_loads.txt", "survey_loads")
    net = {e["load"]: e for e in sl["net_envelope"]}
    box = {e["load"]: e for e in sl["envelope"]}
    assert set(net) == {"root.Fz", "root.Mx", "root.My"}
    for k, e in net.items():                                  # each extreme is that of the case's own load set
        lt = read_result(out / "cases" / e["max_case"] / "loads_trim.txt", "loads")
        row = next(x for x in lt["stations"] if x["part"] == "net" and x["method"] == "fsm")
        assert e["max"] == pytest.approx(row[k.split(".")[1]], rel=1e-6)
        res = read_result(out / "cases" / box[k]["max_case"] / "results.txt", "results")
        assert box[k]["max"] == pytest.approx(res["summary"]["loads"][k], rel=1e-6)     # the box sums as before
    cases = read_result(out / "survey_cases.txt", "survey_cases")["cases"]
    assert all(c["load_set"] == f"cases/{c['case']}/loads_set_net_static.bdf" for c in cases if c["status"] == "ok")
    assert all((out / c["load_set"]).is_file() for c in cases if c["status"] == "ok")


# ------------------------------------------------------------------ the switch of the load set (finding 5)
def test_loads_output_says_what_it_writes_in_a_trim():
    w = words_spec.key_words("loads_output", "trim")
    assert w["label_here"] == "Write the FE load set (net loads)"
    assert "loads_set_net_static" in w["tip_by_mode"]["static"] and "cases/<case>/" in w["tip_by_mode"]["survey"]
    assert words_spec.key_words("loads_output", "gust")["label_here"] is None
    assert "static trim" in words_spec.key_words("loads_method", "trim")["tip_by_mode"]["static"]
