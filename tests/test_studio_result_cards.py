"""Results summary in Studio: names of the rotor motions, unsteady derivatives, aerodynamic heating."""
import re
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
WEB = ROOT / "studio" / "web" / "js"


def _src(name):
    return (WEB / name).read_text(encoding="utf-8")


@pytest.mark.parametrize("motion, module, a, b", [("flap", "whirl.py", "beta_a", "beta_b"),
                                                 ("lag", "whirl_coupled.py", "zeta_a", "zeta_b")])
def test_multiblade_names_follow_the_solver(motion, module, a, b):
    """The solver writes beta = beta_0 + beta_b cos psi + beta_a sin psi: a is the sine part, b the cosine part."""
    solver = (ROOT / "flaap" / module).read_text(encoding="utf-8")
    assert re.search(rf"{b} cos psi\w* \+ {a} sin psi", solver)
    js = _src("result_tiles.js")
    assert f"{motion}_a: '{motion}, sine'" in js and f"{motion}_b: '{motion}, cosine'" in js


def test_unsteady_derivatives_have_their_own_table():
    js = _src("result_tiles.js")
    i = js.index("function specialTables")
    assert "dynamicDerivatives(sm, out)" in js[i:]


def test_divergence_summary_draws_the_divergence_shape():
    js = _src("results_tab.js")
    i = js.index("function headlineOf")
    assert "title: 'Divergence mode shape'" in js[i:js.index("async function headlineCard")]
    assert "div && run.model === 'trim' ? nm0" in js        # the view opens on the appended divergence mode


def test_heating_summary_draws_the_map_and_states_the_limits():
    js = _src("results_tab.js")
    i = js.index("function headlineOf")
    assert "view: 'heating'" in js[i:js.index("async function headlineCard")]
    assert "heatRows(d)" in js and "heatNotes(d)" in js


@pytest.mark.skipif(shutil.which("node") is None, reason="node is not installed")
def test_heating_notes_and_rows(tmp_path):
    """A list on one line quotes the items that hold a comma; a part has one row per side and one per edge or nose."""
    src = _src("heat_results.js")
    i, j = src.index("export function heatNotes"), src.index("/** Choices of the view per run")
    script = tmp_path / "heat.mjs"
    script.write_text("const fmt = (x) => String(x);\n" + src[i:j].replace("export ", "") + """
const eq = (a, b) => { if (JSON.stringify(a) !== JSON.stringify(b)) { console.error(JSON.stringify(a)); process.exit(1); } };
eq(heatNotes({ notes: 'body: lee side; rough, "each part alone: no shock, no gap"' }), ['body: lee side; rough', 'each part alone: no shock, no gap']);
eq(heatNotes({ notes: ['a, b', 'c'] }), ['a, b', 'c']);
eq(heatNotes({}), []);
eq(heatNotes({ notes: 'none' }), []);
const d = { parts: [{ part: 'fin', side: 'upper', kind: 'surface', q_max: 2000, Tw_max: 700, x_max: 1, y_max: 2, z_max: 1e-12, heat_rate: 500, area: 0.3 }],
  stagnation: [{ part: 'fin', at: 'leading edge', q: 3000, Tw: 800, x: 0, y: 1, z: 0 }, { part: 'fin', at: 'leading edge', q: 4000, Tw: 810, x: 0, y: 2, z: 0 }] };
eq(heatRows(d), [['fin', 'upper side', 2, 700, '1, 2, 0', 0.5, 0.3], ['fin', 'leading edge', 4, 810, '0, 2, 0', null, null]]);
""", encoding="utf-8")
    r = subprocess.run(["node", str(script)], capture_output=True, text=True, timeout=60)
    assert r.returncode == 0, r.stderr


@pytest.mark.skipif(shutil.which("node") is None, reason="node is not installed")
def test_frequency_response_names_and_units(tmp_path):
    """The load methods share a chart, the nodes of one motion too; every axis has its unit, the phase is in degrees."""
    src = _src("results_tab.js")
    i, j = src.index("const LM_NAME ="), src.index("function groupedCharts(")
    lm = re.search(r"^const LM_RE = .*$", src, re.M).group(0)
    grp = re.search(r"^function groupOf\(name\).*$", src, re.M).group(0)
    script = tmp_path / "freq.mjs"
    script.write_text("const signalName = (n) => ({ name: `<${n}>` });\n" + lm + "\n" + grp + "\n" + src[i:j] + """
const eq = (a, b) => { if (JSON.stringify(a) !== JSON.stringify(b)) { console.error(JSON.stringify(a), JSON.stringify(b)); process.exit(1); } };
const names = ['root.Fz.fsm', 'root.Fz.mdm', 'disp:n21.uz', 'disp:n11.uz', 'acc:n21.ry', 'reaction11.my', 'force:n12.ry', 'eta:mode1'];
const h = freqHooks(names, false);
eq([...new Set(names.map(h.groupOf))], ['root.Fz', 'disp:uz', 'acc:ry', 'reaction11.my', 'force:ry', 'eta']);
eq(h.titleOf('root.Fz'), '<root.Fz>');
eq(h.titleOf('disp:uz'), 'Displacement uz');
eq(h.titleOf('acc:ry'), 'Acceleration ry of node 21');
eq(h.titleOf('reaction11.my'), 'Constraint moment My at node 11');
eq(['root.Fz', 'disp:uz', 'acc:ry', 'reaction11.my', 'force:ry'].map(h.ylabelOf), ['amplitude [N]', 'amplitude [m]', 'amplitude [rad/s²]', 'amplitude [N·m]', 'amplitude [N·m]']);
eq([h.labelOf('root.Fz.mdm'), h.labelOf('disp:n11.uz')], ['MDM, mode displacement', 'node 11']);
eq(h.styles, 'FSM solid, MDM dashed');
eq(freqHooks(names, true).ylabelOf('disp:uz'), 'phase [deg]');
eq(freqHooks(['root.Fz.fsm'], false).several, false);
""", encoding="utf-8")
    r = subprocess.run(["node", str(script)], capture_output=True, text=True, timeout=60)
    assert r.returncode == 0, r.stderr


@pytest.mark.parametrize("name, files", [("elastica", ["shape"]), ("flexible", ["shape", "twist", "tip_time"])])
def test_flexible_wing_writes_its_deflected_shape(tmp_path, name, files):
    """The curve the summary draws ends at the tip deflection of the summary, also with ``plots false``."""
    from flaap.io.results_txt import read_result
    from flaap.launcher import run_config
    run_config(str(ROOT / f"configs/aero/ex9/config_{name}.txt"), output_dir=str(tmp_path), verbose=False)
    e = read_result(tmp_path / "results.txt")["summary"]["elastica"]
    got = {f: read_result(tmp_path / f"curves_elastica_{f}.txt") for f in files}
    z = got["shape"]["curves"]["deformed wing"]
    assert z[0] == 0 and z[-1] == pytest.approx(e["tip_z_m"], rel=1e-4)
    if "twist" in got:
        assert got["twist"]["curves"]["twist"][-1] == pytest.approx(e["tip_twist_deg"], rel=1e-4)
        assert got["tip_time"]["curves"]["tip deflection"][-1] == pytest.approx(e["final_z_m"], rel=1e-4)


def test_the_mean_line_of_each_surface_is_named():
    from flaap.launcher.builder import airfoil_words
    assert airfoil_words({}) == "flat" and airfoil_words({"airfoil": "naca2412"}) == "naca2412"
    v = {"airfoil1": ["inner", "naca2412"], "airfoil2": ["outer", "naca2412", "naca0012"]}
    assert airfoil_words(v) == "inner naca2412, outer naca2412 to naca0012"
    assert airfoil_words({**v, "airfoil": "naca0008"}).endswith("others naca0008")
