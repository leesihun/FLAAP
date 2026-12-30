"""Studio: rows that name a lifting surface follow when it is renamed or deleted, and the motion of each surface
(attachN) reads and writes back (studio/web/js/surface_refs.js), with flaap's own table of references."""
import json
import shutil
import subprocess
from pathlib import Path

import pytest

from flaap.launcher.words_spec import ROW_REFS

ROOT = Path(__file__).resolve().parents[1]
NODE = shutil.which("node")
pytestmark = pytest.mark.skipif(not NODE, reason="node not installed")

_SCRIPT = """
const { url, refs, job, m, a, b } = JSON.parse(require('fs').readFileSync(0, 'utf8'));
(async () => {
  const R = await import(url);
  let out = null;
  if (job === 'rename') R.renameSurfaceRefs(m, a, b, refs);
  if (job === 'drop') out = R.dropSurfaceRefs(m, a, b, refs);
  if (job === 'motion') { out = R.readMotion(m.values, a); Object.assign(out.of, b); R.writeMotion(m, a, out); }
  process.stdout.write(JSON.stringify({ m, out }));
})();
"""


def _js(job, m, a, b):
    data = {"url": (ROOT / "studio/web/js/surface_refs.js").as_uri(), "refs": ROW_REFS, "job": job, "m": m, "a": a, "b": b}
    r = subprocess.run([NODE, "-e", _SCRIPT], input=json.dumps(data), capture_output=True, text=True, encoding="utf-8")
    assert r.returncode == 0, r.stderr
    r = json.loads(r.stdout)
    return r["m"], r["out"]


def _case():
    return {"controls": [{"name": "flap", "surface": "wing"}, {"name": "rud", "surface": "fin1"}],
            "stations": [{"name": "root", "on": ["wing"]}, {"name": "finroot", "on": ["fin1"]}, {"name": "all", "on": ["fin"]}],
            "comments": {"twist2": "washout", "attach1": "fins"},
            "values": {"twist1": "wing, 0, -2", "twist2": "fin1, 0, 1", "spline_axis1": "fin1, 1, 0, 0",
                       "thickness_section1": "fin1, naca0004", "attach1": "300, fin*", "attach2": "none, wing, fin1",
                       "chord_spacing3": "fin1, cosine", "tsd_increment": "wing+fin1, fin2:naca0006",
                       "leading_edge_radius": "wing, 0.01, fin1, 0.002", "actuator1": "fin1, 20"}}


def test_rename_reaches_every_row_that_names_the_surface():
    m, _ = _js("rename", _case(), "fin1", "tail")
    v = m["values"]
    assert [c["surface"] for c in m["controls"]] == ["wing", "tail"]
    assert [s["on"] for s in m["stations"]] == [["wing"], ["tail"], ["fin"]]
    assert v["twist2"] == "tail, 0, 1" and v["twist1"] == "wing, 0, -2"
    assert v["spline_axis1"] == "tail, 1, 0, 0" and v["thickness_section1"] == "tail, naca0004"
    assert v["chord_spacing3"] == "tail, cosine"
    assert v["attach1"] == "300, fin*, tail"                 # the pattern no longer holds the new name
    assert v["attach2"] == "none, wing, tail"
    assert v["tsd_increment"] == "wing+tail, fin2:naca0006"
    assert v["leading_edge_radius"] == "wing, 0.01, tail, 0.002"
    assert v["actuator1"] == "fin1, 20"                      # names a control, not a surface


def test_delete_leaves_no_row_that_names_the_surface():
    m, gone = _js("drop", _case(), "fin1", ["wing", "fin2"])
    v = m["values"]
    assert [c["name"] for c in m["controls"]] == ["flap"]
    assert [s["name"] for s in m["stations"]] == ["root", "all"]
    assert not {"twist2", "spline_axis1", "thickness_section1", "chord_spacing3"} & set(v)
    assert "twist2" not in m["comments"]
    assert v["attach1"] == "300, fin*" and v["attach2"] == "none, wing"
    assert v["tsd_increment"] == "wing, fin2:naca0006" and v["leading_edge_radius"] == "wing, 0.01"
    assert {"control", "station", "twist", "spline_axis", "attach", "tsd_increment"} <= set(gone)
    # a second surface of the same name keeps the rows
    m, gone = _js("drop", _case(), "fin1", ["wing", "fin1"])
    assert gone == [] and m == _case()


def test_motion_of_each_surface_reads_and_writes_back():
    m = {"controls": [], "stations": [], "comments": {"attach4": "old"},
         "values": {"attach4": "none, root", "attach7": "30007, fin?", "attach9": "auto, ghost"}}
    names = ["wing", "root", "fin1", "fin2"]
    m, out = _js("motion", m, names, {"wing": {"grid": "nearest"}})
    assert out["of"]["root"]["grid"] == "none" and out["of"]["fin2"]["grid"] == "30007"
    assert out["lost"] == [{"grid": "nearest", "name": "ghost", "key": "attach9"}]
    assert m["values"] == {"attach1": "nearest, wing, ghost", "attach2": "none, root", "attach3": "30007, fin1, fin2"}
    assert m["comments"] == {}
