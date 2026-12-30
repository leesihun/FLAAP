"""A branch that turns unstable on extrapolated GAFs (k above the table) and is still unstable where it enters the
table is not a flutter point, but the result says so: ``flutter.unstable_entries``, the results.txt entry
``summary.flutter_<method>_unstable_entry``, the margin API's ``unstable_entry`` and the Studio flutter tile.
The crossings and the critical point themselves do not change."""
import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from flaap.flutter import FlutterResult, identify, unstable_entries
from flaap.launcher.study_routes import BELOW, flatten

ROOT = Path(__file__).resolve().parents[1]
GOLAND = ROOT / "configs" / "flutter" / "ex1" / "config_goland_pk.txt"
JS = (ROOT / "studio" / "web" / "js" / "result_tiles.js").as_uri()
KMAX = 0.5
B = 1.0


def _result(g_hidden, g_other=None):
    """Two PK branches over V = 20 .. 200 m/s (step 5), table up to k = 0.5 (b = 1 m).  Branch 1: 8 Hz, so
    k = 2 pi 8 / V is beyond the table below 100.5 m/s (first sample inside: 105 m/s), g = ``g_hidden(V)``.
    Branch 2: 3 Hz, inside the table from 37.7 m/s on, g = ``g_other(V)``."""
    V = np.linspace(20.0, 200.0, 37)
    f = np.column_stack([np.full_like(V, 8.0), np.full_like(V, 3.0)])
    k = 2 * np.pi * f * B / V[:, None]
    g = np.column_stack([g_hidden(V), (g_other or (lambda v: -0.05 + 0.0 * v))(V)])
    r = FlutterResult("pk-method", np.repeat(V[:, None], 2, 1), f, g, k, 1.225, B, ["bending", "torsion"],
                      k_valid=KMAX, converged=np.ones((V.size, 2), bool))
    identify(r)
    return r


def test_hidden_branch_is_flagged_and_the_answer_is_unchanged():
    # unstable from 60 m/s on extrapolated GAFs, g = 0.2 where it enters the table at ~100 m/s; the other branch
    # crosses at 150 m/s inside the table
    r = _result(lambda v: 0.005 * (v - 60.0), lambda v: 0.002 * (v - 150.0))
    c = r.critical()
    assert c.kind == "flutter" and c.branch == 1 and c.velocity == pytest.approx(150.0)
    assert [p.branch for p in r.points] == [1]                       # no new point
    (e,) = unstable_entries(r)
    assert e["branch"] == 0 and e["name"] == "bending" and e["kmax"] == KMAX
    assert e["entry_velocity"] == pytest.approx(105.0) and e["entry_k"] <= KMAX
    assert e["entry_g"] == pytest.approx(0.225) and e["onset_velocity_extrapolated"] == pytest.approx(60.0)
    assert "unstable where it enters the GAF table" in r.summary()


def test_no_flag_for_neutral_or_recovering_branches_or_a_lower_critical_point():
    # neutral: g only flickers above 0 (below ENTRY_G) where it enters the table
    assert not unstable_entries(_result(lambda v: 0.00002 * (v - 60.0)))
    # unstable on extrapolated GAFs only: stable again where it enters the table
    assert not unstable_entries(_result(lambda v: 0.05 - 0.001 * v))
    # the critical point (40 m/s) lies below the extrapolated onset (60 m/s): nothing hidden below it
    r = _result(lambda v: 0.005 * (v - 60.0), lambda v: 0.002 * (v - 40.0))
    assert r.critical().velocity == pytest.approx(40.0) and not unstable_entries(r)
    assert r.unstable_entry and r.unstable_entry[0]["branch"] == 0          # recorded, but not a flag


def _result_lost(g_hidden, lost, g_other=None):
    """``_result`` with the PK roots of branch 1 not converged at the speeds ``lost`` (g / f / k NaN there, as
    ``pk_method`` writes them)."""
    V = np.linspace(20.0, 200.0, 37)
    f = np.column_stack([np.full_like(V, 8.0), np.full_like(V, 3.0)])
    k = 2 * np.pi * f * B / V[:, None]
    g = np.column_stack([g_hidden(V), (g_other or (lambda v: -0.05 + 0.0 * v))(V)])
    conv = np.ones((V.size, 2), bool)
    for v in lost:
        i = int(np.argmin(np.abs(V - v)))
        conv[i, 0] = False
        f[i, 0] = g[i, 0] = k[i, 0] = np.nan
    r = FlutterResult("pk-method", np.repeat(V[:, None], 2, 1), f, g, k, 1.225, B, ["bending", "torsion"],
                      k_valid=KMAX, converged=conv)
    identify(r)
    return r


def test_unconverged_root_where_the_branch_enters_the_table_is_flagged():
    # unstable from 60 m/s on extrapolated GAFs (g = 0.2 at 100 m/s, the last root beyond the table), the root at
    # 105 m/s (the first speed inside the table) did not converge, stable from 110 m/s on: whether the branch is still
    # unstable where it enters the table is not known.  The other branch crosses at 150 m/s.
    hid = lambda v: np.where(v <= 100.0, 0.005 * (v - 60.0), -0.05)           # noqa: E731
    other = lambda v: 0.002 * (v - 150.0)                                      # noqa: E731
    ref = _result(hid, other)
    assert not unstable_entries(ref)              # converged at 105 m/s: stable where it enters, no flag (as before)
    r = _result_lost(hid, [105.0], other)
    c = r.critical()
    assert c.kind == "flutter" and c.branch == 1 and c.velocity == pytest.approx(150.0)      # answer unchanged
    assert [(p.kind, p.branch, p.velocity) for p in r.points] == [(p.kind, p.branch, p.velocity) for p in ref.points]
    (e,) = unstable_entries(r)
    assert e["branch"] == 0 and e["entry_converged"] is False and e["entry_velocity"] == pytest.approx(105.0)
    assert np.isnan(e["entry_g"]) and e["last_velocity"] == pytest.approx(100.0) and e["last_g"] == pytest.approx(0.2)
    assert e["onset_velocity_extrapolated"] == pytest.approx(60.0)
    s = r.summary()
    assert "did not converge where it enters the GAF table" in s and "stable where it enters the table" not in s
    # no root converges after the last one beyond the table: flagged the same way
    (e,) = unstable_entries(_result_lost(hid, np.arange(105.0, 201.0, 5.0), other))
    assert e["entry_converged"] is False and e["entry_velocity"] == pytest.approx(105.0)
    # a neutral branch (g only flickers above 0 beyond the table) is not flagged for a lost root
    assert not unstable_entries(_result_lost(lambda v: np.where(v <= 100.0, 0.00002 * (v - 60.0), -0.05), [105.0], other))


def test_goland_with_a_short_gaf_table(tmp_path):
    """Goland PK with kmax 0.3: the flutter crossing (k = 0.42) lies beyond the table and the run finds no flutter;
    the torsion branch is unstable (g = 0.31) where it enters the table at 200 m/s.  With the shipped kmax 2 the
    pin holds and there is no flag."""
    from flaap.launcher import run_config
    from flaap.io.results_txt import read_result
    run_config(str(GOLAND), output_dir=str(tmp_path / "short"), verbose=False, overrides={"kmax": 0.3, "plots": False})
    s = read_result(str(tmp_path / "short" / "results.txt"))["summary"]
    assert s["flutter_pk"] is None
    e = s["flutter_pk_unstable_entry"]
    assert e["mode"] == 2 and e["entry_velocity"] == pytest.approx(200.0) and e["entry_g"] > 0.25
    assert e["onset_velocity_extrapolated"] == pytest.approx(153.6, abs=0.5) and e["critical_velocity"] is None
    assert "Raise kmax" in e["note"]
    assert any("enters the GAF table" in w for w in s["warnings"])
    run_config(str(GOLAND), output_dir=str(tmp_path / "ref"), verbose=False, overrides={"plots": False})
    s = read_result(str(tmp_path / "ref" / "results.txt"))["summary"]
    assert s["flutter_pk"]["velocity"] == pytest.approx(153.2855, abs=2e-3)
    assert s["flutter_pk"]["freq_hz"] == pytest.approx(11.24785, abs=2e-4)
    assert "flutter_pk_unstable_entry" not in s


def test_k_method_unstable_at_the_largest_k(tmp_path):
    """The K method starts at the largest k of the table: with kmax 0.3 the torsion branch is already unstable there
    (V = 193 m/s) and the run reports only the static divergence at 298 m/s.  The flag says so; kmax 0.6 finds the
    flutter at 153 m/s."""
    from flaap.launcher import run_config
    from flaap.io.results_txt import read_result
    run_config(str(GOLAND), output_dir=str(tmp_path / "k"), verbose=False,
               overrides={"kmax": 0.3, "plots": False, "mode": "k"})
    s = read_result(str(tmp_path / "k" / "results.txt"))["summary"]
    assert s["flutter_k"]["kind"] == "divergence" and s["flutter_k"]["velocity"] == pytest.approx(298.05, abs=0.1)
    e = s["flutter_k_unstable_entry"]
    assert e["mode"] == 2 and e["entry_k"] == pytest.approx(0.3) and e["entry_velocity"] < s["flutter_k"]["velocity"]
    assert e["onset_velocity_extrapolated"] is None and "first reduced frequency of the K method" in e["note"]


def test_margin_api_names_the_point():
    from flaap.margin import FlutterMarginAnalyzer
    an = FlutterMarginAnalyzer.from_config(str(GOLAND), log=lambda *_: None, kmax=0.3)
    r = an.evaluate([(0.0, 0.0, 150.0)], npts=41)
    assert r["unstable_entry_points"] == [0]
    u = r["per_point"][0]["unstable_entry"]
    assert u["mode"] == 2 and u["k_entry"] <= 0.3 and u["g_entry"] > 0.1 and "Raise kmax" in u["note"]
    r2 = FlutterMarginAnalyzer.from_config(str(GOLAND), log=lambda *_: None).evaluate([(0.0, 0.0, 150.0)], npts=41)
    assert r2["unstable_entry_points"] == [] and r2["per_point"][0]["unstable_entry"] is None


def _tiles(summary):
    node = shutil.which("node")
    if not node:
        pytest.skip("node is not installed")
    code = (f"const m = await import({json.dumps(JS)});"
            f"const r = m.summaryTiles({json.dumps({'model': 'flutter', 'mode': 'pk', 'summary': summary})});"
            "console.log(JSON.stringify(r.tiles));"
            f"console.log(JSON.stringify(m.noticeAlerts({json.dumps(summary)}, 'flutter', {{tiles: true}})));")
    r = subprocess.run([node, "--input-type=module", "-e", code], capture_output=True, text=True, encoding="utf-8")
    assert r.returncode == 0, r.stderr[-800:]
    tiles, alerts = (json.loads(x) for x in r.stdout.strip().splitlines())
    return tiles, alerts


ENTRY = {"mode": 2, "name": "mode 2", "entry_velocity": 200.0, "entry_k": 0.298, "entry_freq_hz": 10.37, "entry_g": 0.308,
         "onset_velocity_extrapolated": 153.6, "onset_k_extrapolated": 0.419, "kmax": 0.3, "critical_velocity": None,
         "note": "mode 2 is already unstable (g = 0.308) where it enters the GAF table at V = 200 m/s ..."}


def test_studio_flutter_tile_says_an_instability_may_lie_below():
    w = ["pk: " + ENTRY["note"]]
    tiles, alerts = _tiles({"flutter_pk": None, "flutter_pk_unstable_entry": ENTRY, "warnings": w})
    (t,) = [x for x in tiles if x.get("hl")]
    assert t["warn"] and "unstable at 200 m/s" in t["value"] and "No flutter" not in t["value"]
    assert t["alert"]["fix"]["key"] == "kmax" and "start the speed sweep" in t["alert"]["hint"]
    assert not [a for a in alerts if "enters the GAF table" in a["text"]]          # said once, by the tile
    tiles, _ = _tiles({"flutter_pk": {"kind": "flutter", "velocity": 260.0, "freq_hz": 30.0, "mode": 3, "name": "mode 3"},
                       "flutter_pk_unstable_entry": {**ENTRY, "critical_velocity": 260.0}})
    (t,) = [x for x in tiles if x.get("label") == "flutter speed"]
    assert t["value"].startswith("260") and t["warn"] and "an instability may lie below" in t["sub"]
    assert "below the flutter speed 260 m/s" in t["alert"]["text"]
    assert not [x for x in tiles if "root from mode" in (x.get("sub") or "")]     # the entry is not a flutter solution
    tiles, _ = _tiles({"flutter_pk": {"kind": "flutter", "velocity": 153.29, "freq_hz": 11.25, "mode": 2}})
    (t,) = [x for x in tiles if x.get("label") == "flutter speed"]
    assert not t.get("warn") and "instability" not in (t.get("sub") or "")


def test_studio_tile_for_an_unconverged_entry():
    unk = {**ENTRY, "entry_k": None, "entry_freq_hz": None, "entry_g": None, "entry_converged": False,
           "last_velocity": 195.0, "last_k": 0.31, "last_g": 0.29,
           "note": "mode 2 is unstable (g = 0.29) at V = 195 m/s on extrapolated GAFs (k = 0.31 > kmax = 0.3; it turns "
                   "unstable near 153.6 m/s, not a result) and its PK root did not converge where it enters the GAF "
                   "table (from V = 200 m/s): ..."}
    tiles, alerts = _tiles({"flutter_pk": None, "flutter_pk_converged": False, "flutter_pk_unstable_entry": unk,
                            "warnings": ["pk: " + unk["note"]]})
    (t,) = [x for x in tiles if x.get("hl")]
    assert t["warn"] and t["value"].startswith("not determined") and "already unstable" not in t["alert"]["text"]
    assert "did not converge where it enters the table" in t["alert"]["text"]
    assert not [a for a in alerts if "enters the GAF table" in a["text"]]          # said once, by the tile
    # a flutter speed below the lost roots: the lost roots are not "above the speed, not affecting it"
    tiles, alerts = _tiles({"flutter_pk": {"kind": "flutter", "velocity": 180.0, "freq_hz": 9.0, "mode": 1,
                                           "unconverged_from": 200.0},
                            "flutter_pk_converged": False, "flutter_pk_unstable_entry": {**unk, "critical_velocity": 180.0},
                            "warnings": ["3 PK roots did not converge (V = 200 m/s); excluded from crossing identification"]})
    (t,) = [x for x in tiles if x.get("label") == "flutter speed"]
    assert t["warn"] and "did not converge where it enters" in t["sub"]
    assert not [a for a in alerts if "not affected" in a["text"]]
    assert [a for a in alerts if "PK roots did not converge" in a["text"]]


def test_study_table_notes_an_entry_beside_the_flutter_speed():
    flat, notes = flatten({"flutter_pk": {"kind": "flutter", "velocity": 260.0, "freq_hz": 30.0},
                           "flutter_pk_unstable_entry": ENTRY})
    assert flat["flutter_pk.velocity"] == 260.0 and notes["flutter_pk.velocity"] == BELOW
    flat, notes = flatten({"flutter_pk": None, "flutter_pk_unstable_entry": ENTRY})
    assert flat["flutter_pk.velocity"] is None
    assert notes["flutter_pk.velocity"] == f"no flutter in the speed range; {BELOW}"
    _, notes = flatten({"flutter_pk": {"kind": "flutter", "velocity": 153.29, "freq_hz": 11.25}})
    assert "flutter_pk.velocity" not in notes
