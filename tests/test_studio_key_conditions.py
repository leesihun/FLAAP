"""Keys that a case does not read: preflight says so, and Studio's conditions follow the same rule (consistency checks)."""
from pathlib import Path

import pytest

from flaap.io.results_txt import read_result
from flaap.launcher import parse_text, resolve, run_config, specs, words_spec
from flaap.launcher.ase_spec import is_general
from flaap.launcher.flutter_spec import ALL_METHODS

ROOT = Path(__file__).resolve().parents[1]


def _diags(text):
    _, rep = resolve(parse_text(text))
    return [(d.code, d.severity.name, d.field) for d in rep.diagnostics]


def test_vn_keys_are_not_in_use_beside_flight_cases():
    """Flight case rows without a V-n speed are the cases of the load survey: the V-n settings are not read."""
    from flaap.launcher.study_spec import _in_use
    rows = {"mode": "survey", "flight_case1": ["velocity=100", "nz=2"]}
    assert not _in_use("vn_cl_max", rows, "trim")
    assert _in_use("vn_cl_max", dict(rows, vn_vc=60), "trim")
    assert _in_use("vn_cl_max", dict(rows, survey_source="both"), "trim")
    assert _in_use("vn_cl_max", {"mode": "survey"}, "trim")


def test_every_row_family_of_a_route_can_be_added_in_studio():
    """A family Studio does not know the modes of has no editor in an empty case: nobody could add its first row."""
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "studio"))
    import start_studio
    r = start_studio._indexed_routes()
    assert r["flight_case"] == {"trim": ["survey"]}
    assert set(r["applied_force"]["trim"]) == set(r["control_schedule"]["trim"]) == {"static", "survey"}
    # element_stress (a mode-limited option) does not limit the control-law rows elementN
    assert r["element"]["ase"] == r["sensor"]["ase"] == r["actuator"]["ase"]


def test_unknown_flutter_method_is_an_error():
    assert ("CFG-VALUE-001", "ERROR", "methods") in _diags("model flutter\nmode all\nstructure goland\nmethods pk, uq\n")
    ok = _diags(f"model flutter\nmode all\nstructure goland\nmethods {', '.join(ALL_METHODS)}\n")
    assert not [d for d in ok if d[2] == "methods"]


@pytest.mark.parametrize("model, mode", [("ase", "margins"), ("freeplay", "time")])
def test_flight_condition_on_a_builtin_plant_is_not_used(model, mode):
    d = _diags(f"model {model}\nmode {mode}\nstructure section\nvelocity 10\nmach 0.5\naltitude 1000\n")
    assert [x for x in d if x[0] == "CFG-NL-001" and x[1] == "WARNING"]
    assert not [x for x in d if x[0] == "CFG-FLIGHT-003"]           # no comparison of the speed with a Mach number not read


@pytest.mark.parametrize("key", ["methods", "weak_crossing_g"])
def test_freeplay_has_no_flutter_solution_keys(key):
    value = "pk" if key == "methods" else "0.01"
    assert any(d[0] == "CFG-KEY-003" and d[2] == key
               for d in _diags(f"model freeplay\nmode time\nstructure section\nvelocity 10\n{key} {value}\n"))


def test_builder_structures_of_the_conditions():
    assert set(words_spec._FE_STRUCTURES) == set(specs.STRUCTURES)
    for route in ("ase", "freeplay"):
        assert words_spec.shown_when("mach", route) == {"structure": words_spec._FE_STRUCTURES}


def test_condition_keys_exist():
    known = set().union(*(r.known_keys for r in specs.ROUTES.values()))
    for key, need in words_spec.SHOWN_WHEN_SET.items():
        assert {key, *need} <= known, key
    for key, need in words_spec.SHOWN_WHEN.items():
        assert {key, *need} <= known, key


def test_required_margins_are_applied_on_the_section_plant(tmp_path):
    base = {"model": "ase", "mode": "margins", "structure": "section"}
    assert not is_general(base)
    assert is_general({**base, "required_gm_db": 8.0}) and is_general({**base, "loop_cut": "beta_cmd"})
    text = (ROOT / "configs/ase/ex2").glob("config_*.txt").__next__().read_text(encoding="utf-8")
    lost = {}
    for pm in (45, 60):
        cfg = tmp_path / f"config_pm{pm}.txt"
        cfg.write_text("\n".join(x for x in text.splitlines() if not x.startswith("output_dir"))
                       + f"\nrequired_pm_deg {pm}\nplots false\n", encoding="utf-8")
        run_config(cfg, output_dir=tmp_path / f"o{pm}", verbose=False)
        r = read_result(tmp_path / f"o{pm}" / "results.txt")["summary"]
        assert r["required_pm_deg"] == pm
        lost[pm] = r["V_pm_lost"]
    assert lost[60] < lost[45] < r["V_f_closed"]


def test_tsd_correction_keys_follow_the_aero_method():
    base = "model flutter\nmode pk\nstructure goland\nsymmetry symmetric\nmach 0.7\nvelocities 60, 200, 15\n"
    inc = _diags(base + "aero_method dlm\ntsd_increment wing\ntsd_nx 20\ntsd_thickness naca0006\n")
    assert not [d for d in inc if d[0] == "CFG-KEY-003"]
    assert ("CFG-KEY-003", "WARNING", "tsd_nx") in _diags(base + "aero_method dlm\ntsd_nx 20\n")
    assert ("CFG-KEY-003", "WARNING", "tsd_panel_loads") in _diags(base + "aero_method dlm\ntsd_panel_loads true\n")
    assert ("CFG-KEY-003", "WARNING", "tsd_increment") not in _diags(base + "aero_method dlm\ntsd_increment wing\n")


def test_tips_are_plain_sentences_of_known_keys():
    """KEY_TIP is Studio's "?" text: its keys exist, and it names no config key, file card field or module."""
    import re

    known = set(specs.COMMON_KEYS)
    for spec in specs.ROUTES.values():
        for g in spec.key_groups:
            known |= set(g)
    assert not set(words_spec.KEY_TIP) - known
    for key, tip in words_spec.KEY_TIP.items():
        words = set(re.findall(r"[A-Za-z]\w*_\w+", tip)) - {"wing_1001"}
        assert not words, (key, words)
        assert "->" not in tip and "flaap." not in tip and len(tip) <= 330, key
        assert not tip or tip.endswith("."), key
    assert words_spec.key_words("gust_x0", "gust")["tip"] == words_spec.KEY_TIP["gust_x0"]
    assert words_spec.key_words("mach", "gust")["tip"] is None


def test_mode_tips_cover_every_mode_in_plain_words():
    """MODE_TIP is Studio's "About this method": every mode has one, and none names a config key or a result file."""
    import re

    assert {r: set(m) for r, m in words_spec.MODE_TIP.items()} == {r: set(s.modes) for r, s in specs.ROUTES.items()}
    for route, tips in words_spec.MODE_TIP.items():
        for mode, tip in tips.items():
            assert tip.endswith(".") and len(tip) <= 220, (route, mode)
            assert not re.search(r"[A-Za-z]\w*_\w+|\.txt|->|'", tip.replace("'s ", " ")), (route, mode)


def test_unset_choices_are_what_the_code_uses():
    """UNSET_CHOICE (Studio: "(default: ...)") names an allowed value, the one the code falls back to."""
    import re

    src = "\n".join(p.read_text(encoding="utf-8") for p in Path(specs.__file__).parent.glob("*.py")
                    if p.name != "words_spec.py")
    elsewhere = {"struct_mirror", "rotor_compressibility", "rotor_unsteady", "whirl_coupling", "tsd_coefficients"}
    for key, value in words_spec.UNSET_CHOICE.items():
        routes = [r for r in specs.ROUTES if key in specs.ROUTES[r].all_keys()] if hasattr(
            next(iter(specs.ROUTES.values())), "all_keys") else [None]
        assert value in words_spec.route_values(key, routes[0]), key
        got = set(re.findall(r"""get\(["']%s["'], ?["']([^"']+)["']\)""" % key, src))
        assert got <= {value}, (key, got)
        assert got or key in elsewhere or key == "turbulence_method", key
    for key, value in words_spec.SHOWN_UNSET.items():
        if key in words_spec.UNSET_CHOICE:
            assert words_spec.UNSET_CHOICE[key] == value, key
    from flaap.whirl import Rotor
    assert Rotor.__dataclass_fields__["compressibility"].default == words_spec.UNSET_CHOICE["rotor_compressibility"]
    assert Rotor.__dataclass_fields__["unsteady"].default == words_spec.UNSET_CHOICE["rotor_unsteady"]


@pytest.mark.parametrize("mode", ["static", "derivatives", "survey", "divergence", "control", "loads"])
def test_aero_deck_is_read_in_every_trim_mode(mode):
    """Every trim mode builds its case from the aero_deck (validation 116: trim divergence 502.08 m/s with the deck,
    476.64 m/s without), so CFG-KEY-003 must not call it unused."""
    d = _diags(f"model trim\nmode {mode}\nstructure nastran\nstructure_file x.bdf\naero_deck x.bdf\n")
    assert not [x for x in d if x[0] == "CFG-KEY-003" and x[2] == "aero_deck"]


@pytest.mark.parametrize("key", ["strip_theodorsen", "tsd_panel_loads", "tsd_increment", "tsd_interaction",
                                 "tsd_interaction_rank"])
def test_uvlm_route_does_not_read_keys_of_other_aero_methods(key):
    """The uvlm route has no aero_method key (it is fixed to uvlm), so the aero-method rule of these keys was dropped
    and Studio / --describe showed them for a UVLM flutter job (validation 119); no mode of the route reads them."""
    sp = specs.ROUTES["uvlm"]
    assert sp.mode_keys[key] == ()
    assert not any(specs.key_is_read(sp, mode, key, {}) for mode in sp.modes)
    assert any(d[0] == "CFG-KEY-003" and d[2] == key
               for d in _diags(f"model uvlm\nmode flutter\nstructure goland\n{key} 1\n"))

# ---------------------------------------------------------------- Control loop page / body section rows (validation 63)
def _studio_module():
    import importlib.util
    spec = importlib.util.spec_from_file_location("studio_server_keycond", ROOT / "studio" / "start_studio.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_studio_actuator_rows_are_read_by_every_ase_mode():
    """The actuator editor of the Control loop page needs `indexed_routes`: actuatorN is read by every ase mode, not
    only by the modes of actuator_limit (gla / response); before, a statespace job had no "+ Actuator" button."""
    r = _studio_module()._indexed_routes()
    assert set(r["actuator"]["ase"]) == set(specs.ROUTES["ase"].modes)
    assert "statespace" in r["actuator"]["ase"] and "flutter_freq" in r["actuator"]["ase"]


def test_studio_rotor_rows_belong_to_the_airframe_mode():
    """rotorN are the rotors on the elastic airframe; the pylon modes read the rotor_* keys. Before, the airframe job
    showed its own rotor rows as "not used by this method"."""
    r = _studio_module()._indexed_routes()
    assert r["rotor"]["whirl"] == ["airframe"]
    assert r["wing_mode"]["whirl"] == ["forward"]


def test_studio_preview_follows_body_sections():
    """The preview builds the body from body_sectionsN (profile table) like the run; without it, the ellipsoid."""
    s = _studio_module()
    base = "model flutter\nmode pk\nstructure goland\naero_method zona6\nmach 0.5\nbody1 fus, -1.0, 0, 0, 4.0, 0.25\n"
    plain = s.preview_text(base, None)
    prof = s.preview_text(base + "body_sections1 profile, 0, 0, 0.5, 0.25, 2.0, 0.25, 4.0, 0.25\n", None)
    assert plain["ok"] and prof["ok"]
    assert plain["aero"]["bodies"]["n"] != prof["aero"]["bodies"]["n"]


def test_studio_body_card_has_section_and_grid_fields():
    """model_tab.js: each body card edits body_sectionsN / body_gridsN (no other form control wrote them)."""
    js = (ROOT / "studio" / "web" / "js" / "model_tab.js").read_text(encoding="utf-8")
    assert "textKey('body_sections', 'sections'" in js and "textKey('body_grids', 'grids'" in js
    rows = (ROOT / "studio" / "web" / "js" / "rows.js").read_text(encoding="utf-8")
    assert "s.trim().replace(/^[+-]\\s*/, '')" in rows           # "+e4, -dpos" is two known signals


def test_settings_that_a_second_key_also_brings_in():
    """Found with the shipped examples: the settings that such a case reads are not called unused."""
    from flaap.launcher.words_spec import why_unused
    assert why_unused("loads_method", {"mode": "command", "loads_method": "all", "initial_trim": "a.txt"}, "maneuver") is None
    assert why_unused("loads_method", {"mode": "command", "loads_method": "all"}, "maneuver")[:2] == ("choice", "loads_output")
    assert why_unused("tsd_nx", {"mode": "pk", "tsd_nx": 20, "tsd_increment": "wing", "aero_method": "dlm"}, "flutter") is None
    assert why_unused("velocities", {"mode": "airframe", "velocities": [1, 2], "rpm_range": [1, 2, 3]}, "whirl") is None


@pytest.mark.parametrize("text, code, words", [
    ("model transient\nmode force\nstructure goland\nmach 0\nvelocity 50\n", "CFG-TRANS-003", "Nothing acts on the aircraft yet"),
    ("model transient\nmode force\nstructure goland\nmach 0\n", "CFG-TRANS-001", "flight speed is missing"),
    ("model transient\nmode eject\nstructure goland\nmach 0\nvelocity 50\n", "CFG-TRANS-006", "no store to release"),
    ("model transient\nmode frequency\nstructure goland\nmach 0\nvelocity 50\n", "CFG-TRANS-003", "Nothing excites the aircraft yet"),
    ("model whirl\nmode airframe\nstructure goland\n", "CFG-WHIRL-009", "no rotor yet"),
])
def test_an_empty_case_says_what_is_missing(text, code, words):
    """The message names what is missing in plain words; the config syntax stands only in the hint."""
    _, rep = resolve(parse_text(text))
    hits = [d for d in rep.diagnostics if d.code == code and words in d.message]
    assert hits, [(d.code, d.message) for d in rep.diagnostics]
    assert "(config line:" in (hits[0].hint or "")
    assert "=" not in hits[0].message


def test_rows_a_built_in_section_model_cannot_use():
    """Given derivatives were dropped without a word on the built-in ASE models; an own effector is refused at its row."""
    base = "model ase\nmode flutter_suppression\nstructure section\n"
    assert ("CFG-KEY-003", "WARNING", "aero_derivative1") in _diags(base + "aero_derivative1 variable=alpha, lift=5\n")
    assert ("CFG-ASE-002", "ERROR", "effector1") in _diags(base + "effector1 name=jet node=21 dof=fz\n")


def test_a_command_without_a_control_surface():
    """transient / force: the missing control surface is found before the run."""
    text = ("model transient\nmode force\nstructure goland\nmach 0\nvelocity 50\nactuator 394800, 12750, 188\n"
            "command1 control=ail shape=ramp amp=1 dur=0.1\n")
    assert ("CFG-REQ-002", "ERROR", "control1") in _diags(text)
    assert not [d for d in _diags(text + "control1 ail, goland, 0.75, 0.5, 0.8333\n") if d[1] == "ERROR"]


def test_an_open_cell_keeps_its_place():
    """An empty first cell must not move the later values one place to the left (launcher and Studio read it alike)."""
    import json
    import shutil
    import subprocess

    from flaap.launcher.ase_spec import _split
    with pytest.raises(ValueError, match="value 1 is empty"):
        _split(["", "v", 0, 1, 100, 1])
    assert _split(["mix", "v", 0, 1])[0] == ["mix", "v", "0", "1"]
    node = shutil.which("node")
    if not node:
        pytest.skip("node is not installed")
    src = (ROOT / "studio/web/js/rows.js").read_text(encoding="utf-8")
    code = src[src.index("export function splitRow"):src.index("const getF")].replace("export ", "")
    code += """
      const t = [', v, 0, 1', 'a, , 3', 'a b c', 's1, disp, at=1, 2, 3, dir=0 0 1', 'a, b, '];
      console.log(JSON.stringify(t.map((x) => [splitRow(x).pos, joinRow(splitRow(x))])));"""
    out = json.loads(subprocess.run([node, "-e", code], capture_output=True, text=True, check=True).stdout)
    assert out == [[["", "v", "0", "1"], ", v, 0, 1"], [["a", "", "3"], "a, , 3"], [["a", "b", "c"], "a, b, c"],
                   [["s1", "disp"], "s1, disp, at=1,2,3, dir=0,0,1"], [["a", "b"], "a, b"]]


def test_two_actuators_on_one_surface_names_the_second():
    text = (ROOT / "configs/ase/ex6/config_goland_mimo_margins.txt").read_text(encoding="utf-8")
    _, rep = resolve(parse_text(text + "\nactuator9 flap_in, 2\n", ROOT / "configs/ase/ex6/x.txt"))
    hit = [d for d in rep.diagnostics if d.code == "CFG-ASE-005" and "Two actuators" in d.message]
    assert [d.field for d in hit] == ["actuator9"]
