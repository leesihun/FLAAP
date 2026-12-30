import json
import sqlite3
from contextlib import closing

import numpy as np
import pytest

from flaap import load_database as db
from flaap.load_cases import digest, load_records
from flaap.loads_net import _motion_columns, _save_history, peaks_correlated
from flaap.loads import MonitorStation


def _run(path, speed=70, normal=(0, 1, 0)):
    from types import SimpleNamespace
    path.mkdir()
    st = MonitorStation("root", [0, 0, 0], normal)
    t = np.arange(6.)
    y = np.zeros((6, 8))
    y[:, 6:] = [[0,0], [0,1], [0.8,0.8], [1,0], [0.3,0.3], [0,0]]
    y[:, 3:5] = y[:, 6:]
    y[:, 2] = np.arange(6.)
    series = {"root": y}
    data = dict(peaks=peaks_correlated(t, series, method="fsm"), V=speed, H=15.,
                incremental="increments", meta=dict(station_axes={"root":"xy"}, net=True,
                                                      half_model="full model"))
    out = SimpleNamespace(dir=path, load_histories={}, file=lambda *a: None)
    _save_history(out, "loads_gust", t, {"fsm":series}, [st])
    info = out.load_histories["loads_gust.txt"]
    source = path/"loads_gust.txt"
    source.write_text("result")
    deck = path/"hull.inp"
    deck.write_bytes(b"*CLOAD\n1,3,2\n")
    info.update(sha256=digest(path/info["file"]), source_sha256=digest(source),
                hull_decks=[dict(file=deck.name, sha256=digest(deck), sample=2, t=2.)])
    config = path/"config_resolved.txt"
    config.write_text(f"structure goland\nvelocity {speed}")
    manifest = dict(schema=1, model="gust", mode="discrete", status="ok", config_sha256=digest(config),
                    convergence={}, structure="goland", inputs={}, conditions={"velocity":speed},
                    histories=out.load_histories, records=list(load_records(data,"loads_gust")))
    (path/"case_manifest.json").write_text(json.dumps(manifest))
    return path


def test_combined_hull_and_restore(tmp_path):
    runs = [_run(tmp_path/"a"), _run(tmp_path/"b", 90), _run(tmp_path/"c", 90, (1.e-9,1,0))]
    path = tmp_path/"test.sqlite"
    assert db.build(path, runs) == 18
    rows = list(db.hulls(path))
    assert len(rows) == 8 and len({r["family"] for r in rows}) == 2
    a = max(rows, key=lambda r:r["Mb"]+r["Mt"])
    assert a["sample"] == a["Fz"] == a["t"] == 2
    assert json.loads(a["decks"]) == ["hull.inp"]
    (runs[0]/"hull.inp").write_bytes(b"modified")
    db.extract_deck(path, a["id"], 2, tmp_path/"recovered.inp")
    assert (tmp_path/"recovered.inp").read_bytes() == b"*CLOAD\n1,3,2\n"
    with pytest.raises(ValueError, match="no nodal"):
        db.extract_deck(path, a["id"], 4, tmp_path/"bad.inp")
    with pytest.raises(FileExistsError):
        db.build(path, runs)
    with closing(sqlite3.connect(path)) as con:
        con.execute("UPDATE decks SET content=x'42'")
        con.commit()
    with pytest.raises(ValueError, match="checksum"):
        db.extract_deck(path, a["id"], 2, tmp_path/"bad.inp")


@pytest.mark.parametrize("changed", ["history","peaks","deck","source","convergence"])
def test_reject_mixed_results(tmp_path, changed):
    root = _run(tmp_path/"a")
    path = tmp_path/"test.sqlite"
    mf = root/"case_manifest.json"
    data = json.loads(mf.read_text())
    if changed == "peaks":
        data["records"][0]["Mt"] = 1.
    elif changed == "convergence":
        data["convergence"]["ok"] = False
    else:
        (root/{"history":"vectors_loads_gust.npz", "deck":"hull.inp",
               "source":"loads_gust.txt"}[changed]).write_bytes(b"changed")
    mf.write_text(json.dumps(data))
    with pytest.raises(ValueError):
        db.build(path, [root])
    assert not path.exists()


def test_degenerate_hulls_and_directions():
    assert db._vertices([(1.,2.)]*5) == [0]
    assert db._vertices([(3.,2.),(1.,2.),(2.,2.)]) == [1,0]
    y = np.random.default_rng(181).normal(size=(400,2))
    angles = np.arange(360)*np.pi/180
    w = np.stack([np.cos(angles), np.sin(angles)])
    i = db._vertices(list(map(tuple,y)))
    np.testing.assert_allclose((y[i]@w).max(0), (y@w).max(0))


def test_partial_projection():
    a = MonitorStation("a", [0,0,0], [1,1,0])
    b = MonitorStation("b", [0,0,0], [0,1,0])
    for station in (a,b):
        z = _motion_columns(station, [0], {"Mx":np.array([3.])})
        assert np.isnan(z[0,7])
        assert np.isnan(z[0,6]) if station is a else z[0,6] == 3.


def test_spline_that_reaches_across_the_cut_is_reported():
    """HA144A type spline: the wing SET1 holds the fuselage grids 99 and 100 at y = 0, so part of the wing load is not
    in the elastic force of the wing root; a cut without such grids reports nothing."""
    from pathlib import Path

    from flaap.launcher import parse_config
    from flaap.launcher.builder import build_case
    from flaap.launcher.runner import _stations
    from flaap.launcher.specs import resolve
    from flaap.loads_net import spline_across_cut

    pc = parse_config(Path(__file__).resolve().parents[1] / "configs/maneuver/ex7/config_total_loads_pull_up.txt")
    v, _ = resolve(pc)
    case = build_case(v, pc.base_dir, with_controls=True)
    st = _stations(v)[0]
    r = spline_across_cut(case, st)
    assert r["nodes"] == [99, 100] and 0.02 < r["share"] < 0.5
    st.point = st.point - [0.0, 1e-3, 0.0]              # the fuselage grids are now outboard of the cut as well
    assert spline_across_cut(case, st) is None
