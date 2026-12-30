"""initial_trim: total station loads of a time response = trimmed flight before it + increments (gust, maneuver,
transient).  Consistency checks: a held control must end in the trim of that load factor, for every load method."""
import math
from pathlib import Path

import numpy as np
import pytest

from flaap.io.results_txt import read_result
from flaap.launcher import parse_text, resolve, run_config
from flaap.load_database import build

EX = Path(__file__).resolve().parents[1] / "configs/maneuver/ex7"
DECK = (EX / "../../trim/ex22/fsw_half.bdf").resolve().as_posix()
LEVEL, PULL, GUST = (EX / f"config_{n}.txt" for n in ("level_flight", "total_loads_pull_up", "total_loads_gust"))
V = 306.27801


def _write(folder, name, src, **kw):
    kw = {"structure_file": DECK, "aero_deck": DECK, "output_dir": None, "plots": "false", **kw}
    out = []
    for ln in src.read_text(encoding="utf-8").splitlines():
        k = ln.split()[0] if ln.split() else ""
        if k in kw:
            val = kw.pop(k)
            if val is None:
                continue
            ln = f"{k} {val}"
        out.append(ln)
    p = folder / name
    p.write_text("\n".join(out + [f"{k} {x}" for k, x in kw.items() if x is not None]) + "\n", encoding="utf-8")
    return p


def _run(p):
    return run_config(p, output_dir=str(p.parent / p.stem), verbose=False), p.parent / p.stem


@pytest.fixture(scope="module")
def step(tmp_path_factory):
    d = tmp_path_factory.mktemp("step")
    _write(d, "level.txt", LEVEL)
    p = _write(d, "step.txt", PULL, mode="abrupt", command_table=None, amplitude_deg=1.0, t_end=3.0, damping=0.3,
               initial_trim="level.txt")
    r, o = _run(p)
    assert r["status"] == "ok", r["error"]
    return d, o


def test_zero_command_is_the_trim(tmp_path):
    _write(tmp_path, "level.txt", LEVEL)
    r, o = _run(_write(tmp_path, "zero.txt", PULL, command_table="0, 0, 1, 0", t_end=0.5, initial_trim="level.txt"))
    assert r["status"] == "ok", r["error"]
    L = read_result(o / "loads_total_maneuver.txt")
    for e in L["envelope"]:
        assert e["max"] == pytest.approx(e["trim"], abs=1e-6) and e["min"] == pytest.approx(e["trim"], abs=1e-6)
    # half the weight less the canard and less the wing's own weight: the trim's own force summation, on the boxes
    trim = [x for x in read_result(o / "cases/initial_trim/loads_trim.txt")["stations"] if x["part"] in ("net", "elastic")]
    tot = {x["method"]: x for x in L["trim"]}
    for x in trim:
        if x["method"] in ("mam", "mdm"):
            assert tot[x["method"]]["Mb"] == pytest.approx(x["Mb"], rel=1e-6)


def test_methods_agree_in_the_trim(step):
    """Mode acceleration of a station that names one surface: the relief needs the loads of the whole airplane."""
    L = {x["method"]: x for x in read_result(step[1] / "loads_total_maneuver.txt")["trim"]}
    for c in ("Mb",):
        assert L["mam"][c] == pytest.approx(L["fsm"][c], rel=2e-3)
        assert L["mdm"][c] == pytest.approx(L["fsm"][c], rel=2e-3)


def test_held_control_ends_in_the_trim_of_that_load_factor(step):
    d, o = step
    h = read_result(o / "timehist_loads_total_maneuver.txt")
    s, nz = h["series"], h["series"]["n_z"][-1]
    assert abs(nz - s["n_z"][len(s["n_z"]) * 2 // 3]) < 5e-3
    _write(d, "held.txt", LEVEL, nz=nz, trim_fixed=f"pitch_rate, {math.degrees(9.80665 * (nz - 1) / V)}")
    r, z = _run(_write(d, "held_zero.txt", PULL, command_table="0, 0, 1, 0", t_end=0.2, initial_trim="held.txt"))
    assert r["status"] == "ok", r["error"]
    level = {x["method"]: x for x in read_result(o / "loads_total_maneuver.txt")["trim"]}
    held = read_result(z / "loads_total_maneuver.txt")["trim"]
    assert {x["method"] for x in held} == {"fsm", "mam", "mdm"}
    for x in held:
        for c in ("Fz", "Mb", "Mt"):
            change = level[x["method"]][c] - x[c]
            assert abs(s[f"root.{c}.{x['method']}"][-1] - x[c]) < 0.005 * abs(change)


def test_gust_envelope_holds_both_signs(tmp_path):
    _write(tmp_path, "level.txt", LEVEL)
    r, o = _run(_write(tmp_path, "g.txt", GUST, gust_gradients="30, 60, 2", initial_trim="level.txt"))
    assert build(tmp_path / "loads.db", [o]) > 0          # the Loads page of Studio reads the run through this archive
    assert r["status"] == "ok", r["error"]
    inc = {(e["method"], e["station"], e["component"]): e for e in read_result(o / "loads_gust.txt")["envelope"]}
    for e in read_result(o / "loads_total_gust.txt")["envelope"]:
        a = inc[(e["method"], e["station"], e["component"])]
        big = max(abs(a["max"]), abs(a["min"]))
        assert e["max"] == pytest.approx(e["trim"] + big, rel=1e-6, abs=1e-6)
        assert e["min"] == pytest.approx(e["trim"] - big, rel=1e-6, abs=1e-6)
    assert "root_Mb" in r["summary"]["loads_total"]["gust"]["peaks"]


def test_transient_adds_the_trim(tmp_path):
    _write(tmp_path, "level.txt", LEVEL)
    r, o = _run(_write(tmp_path, "f.txt", PULL, model="transient", mode="force", control=None, command_table=None,
                       load1="node=120 dof=fz shape=half_sine amp=5000 t0=0.0 dur=0.1", t_end=0.6,
                       initial_trim="level.txt"))
    assert r["status"] == "ok", r["error"]
    f = next(o.glob("loads_total_*.txt"))
    L = read_result(f)
    e = next(x for x in L["envelope"] if x["component"] == "Mb" and x["method"] == "fsm")
    i = next(x for x in read_result(o / f.name.replace("total_", ""))["envelope"]
             if x["component"] == "Mb" and x["method"] == "fsm")
    assert e["max"] == pytest.approx(e["trim"] + i["max"], rel=1e-6)


@pytest.mark.parametrize("level, case, word", [
    ({"velocity": 300.0}, {}, "speed"), ({"density": 1.0}, {}, "density"), ({"mach": 0.8}, {}, "Mach"),
    ({"nz": 2.0}, {"mode": "checked", "command_table": None}, "n_z = 1")])
def test_another_flight_is_refused(tmp_path, level, case, word):
    _write(tmp_path, "level.txt", LEVEL, **level)
    p = _write(tmp_path, "m.txt", PULL, initial_trim="level.txt", **case)
    try:
        r, _ = _run(p)
        msg = str(r["error"])
        assert r["status"] != "ok"
    except ValueError as e:
        msg = str(e)
    assert word in msg


def test_refused_settings():
    base = PULL.read_text(encoding="utf-8").replace("../../trim/ex22/fsw_half.bdf", DECK)
    def errs(t):
        return [x.message for x in resolve(parse_text(t))[1].diagnostics
                if x.code in ("CFG-LOADS-011", "CFG-PATH-001") and x.field == "initial_trim"]
    ok = base.replace("config_level_flight.txt", LEVEL.as_posix())
    assert not errs(ok)
    assert errs(ok.replace(LEVEL.as_posix(), (EX / "no_such_file.txt").as_posix()))
    assert errs(ok.replace(LEVEL.as_posix(), PULL.as_posix()))                         # not a static trim
    assert errs("\n".join(x for x in ok.splitlines() if not x.startswith("station1")))   # no station


def test_transient_of_a_nastran_deck_has_net_loads(tmp_path):
    """The mass and stiffness of the deck's grids give the net station loads: in vacuo the force summation, the mode
    displacement (all modes) and the mode acceleration of a free body are one load."""
    r, o = _run(_write(tmp_path, "f.txt", PULL, model="transient", mode="force", control=None, command_table=None,
                       load1="node=120 dof=fz shape=half_sine amp=5000 t0=0.0 dur=0.1", t_end=0.4, in_vacuo="true",
                       initial_trim=None, loads_output="true", nmodes=21, aero_deck=None, station1="root, 9.144, 2.0, 0, 0, 1, 0"))
    assert r["status"] == "ok", r["error"]
    e = {x["method"]: x for x in read_result(o / "loads_transient.txt")["envelope"] if x["component"] == "Mx"}
    assert set(e) == {"fsm", "mdm", "mam"}
    assert e["fsm"]["max"] > 1000.0
    for m in ("mdm", "mam"):
        assert e[m]["max"] == pytest.approx(e["fsm"]["max"], rel=5e-3)
