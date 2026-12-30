"""Regression tests of the Studio fixes found by the 2026-12-22 validation tutorials
(validation/research/run_2026-12-22/FIX_BRIEF.md)."""
import importlib.util
import json
import shutil
import subprocess
from pathlib import Path

import pytest

from flaap.launcher import parse_text, resolve

ROOT = Path(__file__).resolve().parents[1]
V = ROOT / "validation"
BAH = V / "118_unsteady_aero_gaf_bah_dlm" / "input" / "bah_plane_qhh.bdf"
HA145A = V / "117_flutter_3dof_airfoil_fuselage_ha145a" / "input" / "ha145a.bdf"


def _studio():
    spec = importlib.util.spec_from_file_location("studio_server", ROOT / "studio" / "start_studio.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _diags(text, path):
    pc = parse_text(text, path)
    _vals, rep = resolve(pc)
    return {d.code: d for d in rep.diagnostics if d.code.startswith("CFG-DEFAULT")}, rep


def _codes(rep, code):
    return [d for d in rep.diagnostics if d.code == code]


# ---------------------------------------------------------------- 1: aero model from a Nastran aero_deck
def test_deck_aero_cards_counts():
    from flaap.io.nastran_aero import deck_aero_cards
    d = deck_aero_cards(str(BAH))                    # CAERO1 / SPLINE2 in INCLUDE files
    assert d["cards"]["CAERO1"] == 2 and d["cards"]["SPLINE2"] == 2 and d["panels"] == 2
    assert d["unread"] == [] and d["refc"] == pytest.approx(4.0)
    a = deck_aero_cards(str(HA145A))                 # strip theory CAERO4: not read by aero_deck
    assert a["panels"] == 0 and a["unread"] == ["CAERO4"] and a["refc"] == pytest.approx(6.0)


def test_aero_deck_recognised_by_preflight():
    cfg = BAH.parent / "config_check.txt"
    base = (f"model flutter\nmode gaf\nstructure nastran\nstructure_file {BAH.name}\nunits si\nrigid_modes true\n"
            "nmodes 6\nunsupported_cards ignore\nk_list 0.1, 0.5\n")
    # with aero_deck: no "planform generated from the structural nodes", bref = REFC / 2 of the deck, no symmetry /
    # spline default notices (the deck's SYMXZ and SPLINE cards are used)
    _d, rep = _diags(base + f"aero_deck {BAH.name}\n", cfg)
    assert not _codes(rep, "CFG-DEFAULT-004")
    bref = _codes(rep, "CFG-DEFAULT-005")
    assert len(bref) == 1 and "REFC / 2" in bref[0].message and "REFC 4" in bref[0].message
    assert not [d for d in _codes(rep, "CFG-DEFAULT-001") if d.field in ("symmetry", "spline")]
    # without aero_deck: the planform notice says that the deck has panels of its own and how to use them
    _d, rep = _diags(base, cfg)
    n4 = _codes(rep, "CFG-DEFAULT-004")
    assert len(n4) == 1 and "aero panels of its own" in n4[0].message and "2 CAERO1" in n4[0].message
    assert n4[0].hint == f"aero_deck {BAH.name}"
    # a strip-theory deck (CAERO4): its panels are named, with how they are used (aero_method strip)
    _d, rep = _diags(f"model flutter\nmode pk\nstructure nastran\nstructure_file {HA145A.name}\nunits ft_slug_s\n"
                     "rigid_modes true\nnmodes 2\nunsupported_cards ignore\n", HA145A.parent / "config_check.txt")
    n4 = _codes(rep, "CFG-DEFAULT-004")
    assert len(n4) == 1 and "CAERO4" in n4[0].message and "aero_method strip" in n4[0].message


def test_preview_keeps_structure_when_only_the_aero_side_fails():
    s = _studio()
    deck = BAH.as_posix()
    text = (f"model flutter\nmode gaf\nstructure nastran\nstructure_file {deck}\nunits si\nrigid_modes true\nnmodes 6\n"
            "unsupported_cards ignore\n")
    r = s.preview_text(text, None)
    # the planform generated from the nodes cannot be splined (CFG-SPLINE-002): the structure is still previewed
    assert r["ok"] is True and r["structure"]["n_nodes"] > 0
    assert r["aero"] is None and r["spline"] is None
    assert r["aero_error"]["error_field"] == "spline_tol" and "Use the CAERO panels of bah_plane_qhh.bdf" in r["aero_error"]["error"]
    assert r["deck_aero"]["panels"] == 2
    r2 = s.preview_text(text + f"aero_deck {deck}\n", None)
    assert r2["ok"] is True and "aero_error" not in r2 and r2["aero"]["n"] == 228
    # a structure error is still an error of the whole preview
    r3 = s.preview_text(text.replace(deck, deck + "_missing.bdf"), None)
    assert r3["ok"] is False


# ---------------------------------------------------------------- JS helpers of Studio, run by node (skipped without it)
_NODE = shutil.which("node")
_JS = ROOT / "studio" / "web" / "js"


def _node(module: str, expr: str):
    """Evaluate ``expr`` (JSON-serialisable) with ``m`` = the imported Studio module ``module``."""
    if not _NODE:
        pytest.skip("node not installed")
    url = (_JS / module).as_uri()
    code = f"import({json.dumps(url)}).then((m) => {{ process.stdout.write(JSON.stringify({expr})); }});"
    out = subprocess.run([_NODE, "--input-type=module"], input=code, capture_output=True, text=True,
                         encoding="utf-8", timeout=60)
    assert out.returncode == 0, out.stderr
    return json.loads(out.stdout)


# ---------------------------------------------------------------- 2: GAF table settings
def test_gaf_table_reads_no_speed_of_sound_and_k_list_replaces_kmax_nk():
    from flaap.launcher import specs
    from flaap.launcher.words_spec import key_words
    cfg = ROOT / "configs" / "flutter" / "config_check.txt"
    base = "model flutter\nmode gaf\nstructure goland\nmach 0.5\n"
    _d, rep = _diags(base + "speed_of_sound 340\n", cfg)
    assert [d for d in _codes(rep, "CFG-KEY-003") if d.field == "speed_of_sound"]     # a GAF table has no flight speed
    _d, rep = _diags("model flutter\nmode pk\nstructure goland\nspeed_of_sound 340\n", cfg)
    assert not [d for d in _codes(rep, "CFG-KEY-003") if d.field == "speed_of_sound"]
    _d, rep = _diags(base + "k_list 0.1, 0.5\n", cfg)
    assert not [d for d in rep.diagnostics if d.code.startswith("CFG-DEFAULT") and d.field in ("kmax", "nk")]
    assert key_words("kmax")["hidden_when_set"] == ["k_list"] and key_words("nk")["hidden_when_set"] == ["k_list"]
    ess = specs.ROUTES["flutter"].essential["gaf"]
    assert "k_list" in ess and "speed_of_sound" not in ess
    off = _node("method_keys.js", "[m.choiceOff({key: 'kmax', hidden_when_set: ['k_list']}, {k_list: '0.1, 0.5'}), "
                "m.choiceOff({key: 'kmax', hidden_when_set: ['k_list']}, {})]")
    assert off[0][0] == "k_list" and off[0][2] == "replaced" and not off[1]


def test_section_thickness_is_kept_with_automatic_method():
    """aero_method auto reads the section thickness when a Mach number of the case is above 1 (specs.reads_zona7)."""
    use = "m.methodUsesKey({}, 'pk', 'thickness_section', %s, {thickness_section: ['piston', 'zona7']})"
    r = _node("method_keys.js", "[" + ", ".join(use % v for v in (
        "{mach: 0.6, mach_list: [0.6, 1.5]}", "{mach: 0.6, mach_list: '0.6, 1.5'}", "{mach: 1.5}",
        "{mach: 0.6, mach_list: [0.6, 0.9]}", "{mach: 0.6}", "{mach: 1.5, aero_method: 'dlm'}")) + "]")
    assert r == [True, True, True, False, False, False]


# ---------------------------------------------------------------- 3: Modes 3D opens the first elastic mode
def test_first_elastic_mode():
    r = _node("labels.js", "[m.firstElasticMode([0, 0.0001, 2.45, 5.1], ['rigid1', 'rigid2', 'mode3', 'mode4']),"
              " m.firstElasticMode([1.2, 3.4], []), m.firstElasticMode([0, 0], ['rigid1', 'rigid2'])]")
    assert r == [2, 0, 0]


# ---------------------------------------------------------------- 4: unit system from the deck's material density
def test_mach_statement_says_which_way_the_air_loads_go():
    """1 / sqrt|1 - M^2| grows with M below Mach 1 and falls above it."""
    def judge(aero, lo, hi, flutter=True):
        return _node("labels.js", f"m.machStatement({{aero: {aero}, lo: {lo}, hi: {hi}, flutter: {str(flutter).lower()}}}).judge")
    assert "lower the air loads by about 39 %" in judge(2, 3, 3)
    assert "raise the air loads by about 63 %" in judge(3, 2, 2)
    up = judge(0, 0.6, 0.6)
    assert "raise the air loads by about 25 %" in up and "lower the flutter speed" in up
    assert "flutter" not in judge(0, 0.6, 0.6, False) and "flutter" not in judge(0.9, 0.99, 0.99, False)
    sweep = judge(0.9, 0.68, 0.74)
    assert "41 % lower at M = 0.68" in sweep and "35 % lower at M = 0.74" in sweep
    assert "36 % higher at M = 0.68" in judge(0, 0.68, 0.74)
    assert "other side of M = 1" in judge(1.4, 0.8, 1.41)                      # the low end is subsonic


def test_material_density_tells_mm_kg_from_mm_tonne():
    from flaap.io.nastran_fe import scan_materials
    from flaap.launcher.builder import structure_density
    deck = V / "02_modal_pazy_gvt" / "input" / "delft_pazy" / "FEM_model.dat"
    sc = scan_materials(str(deck))
    assert {m["mid"] for m in sc["materials"]} == {1, 100004, 10002, 100003} and sc["wtmass"] == 1.0
    d = structure_density({"structure": "nastran", "structure_file": deck.name}, deck.parent)
    assert d["mid"] == 100003 and d["rho_solver"] == pytest.approx(2.795e-6) and d["E"] == pytest.approx(7.1e7)
    # read as mm-kg-s: 2795 kg/m3 (aluminium); as mm-tonne-s 2.8e6 kg/m3 (impossible)
    assert d["rho_solver"] * 1.0 / 1e-9 == pytest.approx(2795.0)
    assert structure_density({"structure": "goland"}, deck.parent) == {}


# ---------------------------------------------------------------- 5: mode-amplitude check per surface
def test_mode_amplitude_per_surface_t_tail_on_floor():
    s = _studio()
    cfg = V / "112_flutter_ttail_ifasd2013" / "input" / "config_floor_on.txt"
    text = cfg.read_text(encoding="utf-8").replace("decks/", (cfg.parent / "decks").as_posix() + "/")
    r = s.preview_text(text, None)
    sp, a = r["spline"], r["aero"]
    assert "mode_ref_s" in sp, sp.get("modes_error")
    js = (f"(() => {{ const h = {json.dumps(sp['mode_h'])}, sid = {json.dumps(a['surface_id'])}, R = {json.dumps(sp['mode_ref_s'])};"
          " return h.map((x, k) => m.surfaceAmplitudes(x, sid, R[k], [])); })()")
    per = _node("verify.js", js)
    qs = [row["q"] for p in per for row in p["rows"]]
    assert qs and all(0.5 <= q <= 1.5 for q in qs)          # was 0.522 .. 1610 with one plan-view beam axis
    assert any(p["quiet"] for p in per)                       # the fin of the tail-only mode is left out
    # a real failure is not hidden: panels that move over still nodes, still panels over moving nodes
    bad = _node("verify.js", "[m.surfaceAmplitudes([0.1, 0.2, 0.05, 0.02], [0, 0, 1, 1], [0.21, 0]),"
                " m.surfaceAmplitudes([0.1, 0.2, 0, 0], [0, 0, 1, 1], [0.21, 0.1])]")
    assert bad[0]["rows"][1]["q"] is None and bad[1]["rows"][1]["q"] == 0      # Infinity is JSON null


# ---------------------------------------------------------------- 9: Mach note before Flight conditions
def _panel_pv(method, mach=0.0, ymin=0.0):
    return {"aero": {"surface_names": ["panel"], "surface_id": [0], "corners": [[[0, ymin, 0], [1, ymin, 0], [1, 1, 0], [0, 1, 0]]],
                     "n": 1, "area": 1, "dihedral_deg": [0], "chord": {"max": 0.1, "min": 0.1, "mean": 0.1},
                     "width": {"max": 0.1}, "aspect": {"max": 1, "min": 1, "mean": 1}, "bref": 0.5, "mach": mach,
                     "aero_method": method, "symmetry": "none"}}


def test_mach_note_until_mach_is_set():
    js = ("[{}, {mach: '0.8'}, {mach: '3'}].map((v) => m.dlmChecks(PV, {model: 'flutter', aero_method: 'piston', ...v})"
          ".find((c) => c.title === 'Mach number vs. method').level)")
    for meth, mach_set in (("piston", 0.8), ("machbox", 0.8)):
        pv = _panel_pv(meth)
        lv = _node("verify.js", js.replace("PV", json.dumps(pv)).replace("'piston'", f"'{meth}'"))
        assert lv[0] == "info" and lv[1] == "err"           # neutral until set, red once Mach <= 1 is given


# ---------------------------------------------------------------- 6: whirl damping curves in two charts
def test_whirl_curves_split_into_damping_and_frequency():
    names = ["zeta flap_a (1)", "zeta q1", "zeta p", "freq/rev flap_a (1)", "freq/rev q1", "freq/rev p"]
    r = _node("labels.js", f"(() => {{ const g = m.whirlCurveGroups({json.dumps(names)}); const n = {json.dumps(names)};"
              " return [n.map(g.groupOf), n.map(g.labelOf), m.whirlCurveGroups(['CL', 'Cm'])]; })()")
    assert r[0] == ["zeta"] * 3 + ["freq"] * 3
    assert r[1][:3] == r[1][3:] == ["flap_a (1)", "q1", "p"]    # same mode names, same order: one colour per mode
    assert r[2] is None


# ---------------------------------------------------------------- 7 / 11: the form anchors Studio places rows by
def test_form_anchors_of_wing_mode_rows_and_machbox_nx():
    from flaap.launcher import specs
    # 7: the wing-mode rows go right after the Studio group of the wing_modes support keys, found by its name
    src = (ROOT / "studio" / "start_studio.py").read_text(encoding="utf-8")
    assert '("Wing-mode mount", S.WHIRL_WING_KEYS)' in src
    assert {"wing_pylon_mass", "wing_span"} <= set(specs.WHIRL_WING_KEYS)
    js = (_JS / "model_tab.js").read_text(encoding="utf-8")
    assert "kind === 'wing_mode'" in js and 'details.grp[data-group="Wing-mode mount"]' in js
    # 11: machbox_nx is read by the flutter route with aero_method machbox only, and shown with the method
    assert specs.AERO_METHOD_KEYS["machbox_nx"] == ("machbox",)
    kk = specs.ROUTES["flutter"].known_keys
    assert "machbox_nx" in (kk() if callable(kk) else kk)
    assert "curated(fa, ['machbox_nx'], 'Aerodynamics')" in js


# ---------------------------------------------------------------- 8: replay of wing_modeN rows
def test_replay_types_wing_mode_rows():
    import sys
    sys.path.insert(0, str(ROOT / "tools"))
    sys.path.insert(0, str(ROOT / "tools" / "gui_cases"))
    pytest.importorskip("playwright")
    import common
    assert common.ROW_KEYS.match("wing_mode3") and not common.ROW_KEYS.match("wing_modes")
    assert common._row_fields("name=q1 mass=858.39 translation=0,0,5.09206") == [
        ["name", "q1"], ["mass", "858.39"], ["translation", "0,0,5.09206"]]
    assert common._row_fields("q1, 858.39") is None


# ---------------------------------------------------------------- 10: half-model question for a panel held all round
def test_half_model_question_not_for_a_panel_held_on_its_edges():
    nodes = [[x, y, 0] for y in (0, 0.5, 1) for x in (0, 0.5, 1)]
    held_all = [[0, 0, 0, 0, 1, 0, 0, 0, 0]]              # only the centre moves: every edge held
    cantilever = [[0, 0, 0, 0.3, 0.3, 0.3, 1, 1, 1]]      # held at y = 0, the tip moves
    js = ("[HA, CA].map((mu) => { const pv = PV; pv.structure = {nodes: NODES, mode_uz: mu, freq_hz: [10]};"
          " return m.dlmChecks(pv, {model: 'flutter', mach: '3', aero_method: 'piston'}).find((c) => c.title === 'Half model without symmetry?'); })")
    js = (js.replace("HA", json.dumps(held_all)).replace("CA", json.dumps(cantilever))
          .replace("PV", json.dumps(_panel_pv("piston", mach=3.0))).replace("NODES", json.dumps(nodes)))
    held, cant = _node("verify.js", js)
    assert held["level"] == "info" and "fix" not in held and "far edge" in held["detail"]
    assert cant["level"] == "warn" and cant["fix"]["value"] == "symmetric"
