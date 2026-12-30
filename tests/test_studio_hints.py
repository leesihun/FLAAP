"""Checker hints in Studio: a hint written as a config line is also said in the words of the forms.

Studio shows config lines only with "Config keys" on, so a hint that is nothing but a config line was invisible by
default.  hint_words.js names the field and the choice; this file sweeps every hint written in flaap/launcher."""
import ast
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
JS = ROOT / "studio" / "web" / "js"
NODE = shutil.which("node")
pytestmark = pytest.mark.skipif(not NODE, reason="node not installed")

_SCRIPT = """
const { root, models, hints } = JSON.parse(require('fs').readFileSync(0, 'utf8'));
(async () => {
  const L = await import(root + '/labels.js'), H = await import(root + '/hint_words.js');
  L.setSpecLabels(models);
  L.setStructWords({ nastran: 'Nastran', demo_aircraft: 'Demo aircraft (free-free)', gmsh: 'Gmsh', stl: 'STL surface',
    goland_flap: 'Goland wing with a flap' });
  process.stdout.write(JSON.stringify(hints.map((g) => { const h = H.splitHint(g); return [L.msgWords(h.plain), h.cfg]; })));
})();
"""


def _split(hints):
    sys.path.insert(0, str(ROOT / "studio"))
    try:
        import start_studio
        models = start_studio.models_payload()
    finally:
        sys.path.pop(0)
    data = json.dumps({"root": JS.as_uri(), "models": models, "hints": hints}, default=str)
    out = subprocess.run([NODE, "-e", _SCRIPT], input=data, capture_output=True, text=True, encoding="utf-8", timeout=60)
    assert out.returncode == 0, out.stderr
    return json.loads(out.stdout)


def _text(n):
    """The text of a hint in the source; an f-string value stands as the number 7 (a case value)."""
    if isinstance(n, ast.Constant) and isinstance(n.value, str):
        return n.value
    if isinstance(n, ast.JoinedStr):
        return "".join(v.value if isinstance(v, ast.Constant) else "7" for v in n.values)
    if isinstance(n, ast.BinOp):
        a, b = _text(n.left), _text(n.right)
        return None if a is None or b is None else a + b
    if isinstance(n, ast.IfExp):
        return _text(n.body)
    return None


def _source_hints():
    rows = []
    for f in sorted((ROOT / "flaap" / "launcher").glob("*.py")):
        for n in ast.walk(ast.parse(f.read_text(encoding="utf-8"))):
            for k in getattr(n, "keywords", []) if isinstance(n, ast.Call) else []:
                h = _text(k.value) if k.arg == "hint" else None
                if h:
                    rows.append((f"{f.name}:{n.lineno}", h))
    return rows


def test_config_lines_are_said_in_the_words_of_the_forms():
    cases = {
        "body_wake none": "Set “Wake behind a blunt base” = None",
        "gust_x0 0.0": "Set “Gust reference point x” = 0",
        "gust_shape 1-cos": "Set “Gust shape” = 1 − cos",
        "velocities 60, 260, 101": "Fill in “Velocity sweep”, e.g. from 60 to 260, 101 points",
        "spline_tol 0.3   # or: spline volume":
            "Fill in “Node distance to the panel”, e.g. 0.3, or “Structure to aero spline” = 3-D volume spline",
        "store_node 11 / store_mass 250": "Fill in “Attachment node”, e.g. 11, “Store mass”, e.g. 250",
        "remove the gaf_mach_interp line": "Clear “GAF Mach interpolation”",
        "bref 0.5   # semi-chord in metres": "Fill in “Reference semi-chord b (= MAC/2)”, e.g. 0.5 (semi-chord in metres)",
        # a row of the forms has no field to name: the message says what is missing
        "applied_force1 name=thrust node=12 dir=-1,0,0.05 amp=5000": "",
        # advice in words stays as written
        "Choose the automatic method. (config line: aero_method auto)": "Choose the automatic method.",
    }
    got = _split([{"hint": h} for h in cases])
    assert {h: g[0] for h, g in zip(cases, got)} == cases
    assert got[0][1] == "body_wake none" and got[-1][1] == "aero_method auto"


def test_no_hint_is_hidden_or_shows_config_grammar():
    rows = _source_hints()
    assert len(rows) > 400
    got = _split([{"hint": h} for _w, h in rows])
    hidden = [w for (w, h), (plain, _c) in zip(rows, got) if not plain and not re.match(r"config syntax:|[a-z_]+\d+ ", h, re.I)]
    assert not hidden
    # config keys and "a=b" pairs never appear in the shown text (file names such as wing_a.bdf may)
    raw = [(w, plain) for (w, _h), (plain, _c) in zip(rows, got)
           if re.search(r"““|””", plain)
           or re.search(r"(?<![.\w/])(aero|body|gust|tsd|spline|trim|rotor|plate|beam|hinge|store|freeplay|structure|mode)s?_[a-z_]+(?![\w.])", plain)]
    assert not raw


def test_several_settings_are_split_line_by_line():
    """A hint of two lines stopped the wording, and with it the whole list of diagnostics."""
    (plain, cfg), = _split([{"hint": "tsd_le_refine 4\ntsd_coefficients nlr", "field": "tsd_le_refine"}])
    assert plain == "Fill in “TSD leading-edge refinement”, e.g. 4; Set “TSD equation coefficients” = NLR"
    assert cfg == "tsd_le_refine 4\ntsd_coefficients nlr"
