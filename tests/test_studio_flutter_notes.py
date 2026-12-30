"""Studio, Summary of a flutter run: a warning is given once, and roots lost above the critical speed are only a note."""
import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from flaap.flutter import FlutterResult, tracking_warnings

ROOT = Path(__file__).resolve().parents[1]
JS = (ROOT / "studio" / "web" / "js" / "result_tiles.js").as_uri()
NOTE = "flutter at {} m/s is Mach {} in flight (speed of sound 340 m/s), but the aerodynamics were computed at Mach number 0"


def _alerts(summary, **opt):
    node = shutil.which("node")
    if not node:
        pytest.skip("node is not installed")
    code = (f"const m = await import({json.dumps(JS)});"
            f"console.log(JSON.stringify(m.noticeAlerts({json.dumps(summary)}, 'whirl', {json.dumps(opt)})));")
    r = subprocess.run([node, "--input-type=module", "-e", code], capture_output=True, text=True, encoding="utf-8")
    assert r.returncode == 0, r.stderr[-800:]
    return json.loads(r.stdout)


def _summary(lost):
    a, b = NOTE.format(178.6, 0.53), NOTE.format(171.4, 0.504)
    return {"flutter_whirl_rotor": dict(velocity=178.6, flight_mach=0.53, aero_mach=0.0, mach_note=a),
            "flutter_whirl_coupled": dict(velocity=171.4, flight_mach=0.504, aero_mach=0.0, mach_note=b, unconverged_from=lost),
            "flutter_whirl_coupled_converged": False,
            "notices": [f"Rotor aerodynamics only: {a}", f"Wing and rotor aerodynamics: {b}"],
            "warnings": ["3 PK roots did not converge (V = 252 to 256 m/s); excluded from crossing identification."]}


def test_the_mach_of_several_solutions_is_said_once():
    al = [x for x in _alerts(_summary(252.0)) if "Mach" in x["text"]]
    assert len(al) == 1 and "0.5 to 0.53" in al[0]["text"]
    assert "178.6" in al[0]["details"] and "171.4" in al[0]["details"]


def test_roots_lost_above_the_flutter_speed_are_a_note():
    (hi,) = [x for x in _alerts(_summary(252.0)) if "converge" in x["text"]]
    assert hi["info"] and "not affected" in hi["text"]
    (lo,) = [x for x in _alerts(_summary(100.0)) if "converge" in x["text"]]
    assert not lo.get("info") and "not affected" not in lo["text"]
    assert not [x for x in _alerts(_summary(100.0), unconv=True) if "converge" in x["text"]]     # the speed tile says it


def test_the_warning_names_the_speeds():
    V = np.tile(np.linspace(10.0, 50.0, 5)[:, None], (1, 2))
    ok = np.ones((5, 2), bool)
    ok[3:, 1] = False
    f = np.where(ok, 5.0, np.nan) * [1.0, 2.0]
    r = FlutterResult("pk-method", V, f, np.where(ok, -0.1, np.nan), f * 0.01, 1.2, 1.0, ["a", "b"], converged=ok)
    assert any(w.startswith("2 PK roots did not converge (V = 40 to 50 m/s)") for w in tracking_warnings(r))
