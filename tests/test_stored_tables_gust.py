"""Stored GAF tables (gaf_save / gaf_file) in gust runs: the loads need the panel pressures stored with the tables."""
from pathlib import Path

import numpy as np
import pytest

from flaap.aero.gaf_io import load_gaf, pressure_file, save_gaf
from flaap.io.results_txt import parse_txt, read_result
from flaap.launcher import parse_text, resolve, run_config

BASE = """model gust
mode discrete
structure goland
symmetry symmetric
nmodes 3
damping 0.02
nchord 4
nspan 6
velocity 80
altitude 0
gust_gradients 9, 60, 3
plots false
animation false
"""
GRID = "mach {m}\nkmax 1.2\nnk 6\n"
STATION = "station1 root, 0.0, 0.05, 0.0, 0.0, 1.0, 0.0\n"


def _run(folder, name, text):
    cfg = folder / f"{name}.txt"
    cfg.write_text(text, encoding="utf-8")
    run_config(cfg, output_dir=folder / name, verbose=False)
    return read_result(folder / name / "results.txt")


def _tables(folder):
    return {f.name: parse_txt(f.read_text(encoding="utf-8"))["tables"]
            for f in sorted(Path(folder).glob("*.txt")) if f.name.startswith(("timehist", "curves", "loads"))}


def _errors(folder, text):
    pc = parse_text(text, (folder / "check.txt").resolve())
    return [(d.code, d.field, d.severity.name) for d in resolve(pc)[1].diagnostics if d.code == "CFG-AERODB-032"]


@pytest.fixture(scope="module")
def stored(tmp_path_factory):
    d = tmp_path_factory.mktemp("gaf")
    for ext in ("txt", "npz"):
        assert _run(d, f"save_{ext}", BASE + GRID.format(m=0.0) + STATION + f"gaf_save g.{ext}\n")["error"] is None
    return d


@pytest.mark.parametrize("ext", ["txt", "npz"])
def test_the_loads_from_a_stored_table_are_those_of_the_run_that_wrote_it(stored, ext):
    r = _run(stored, f"use_{ext}", BASE + "mach 0\n" + STATION + f"gaf_file g.{ext}\n")
    assert r["error"] is None
    a, b = _tables(stored / f"save_{ext}"), _tables(stored / f"use_{ext}")
    assert a and a == b
    assert pressure_file(stored / "g.txt").is_file() and not (stored / "g_pressures.npz.npz").exists()


def test_a_table_without_pressures_is_reported_before_the_run(stored):
    (tab, meta), = load_gaf(stored / "g.txt")
    tab.cp = tab.cpg = None
    save_gaf(stored / "bare.txt", [(tab, meta)])
    text = BASE + "mach 0\ngaf_file bare.txt\n"
    assert _errors(stored, text + STATION) == [("CFG-AERODB-032", "gaf_file", "ERROR")]
    assert _errors(stored, text) == [("CFG-AERODB-032", "gaf_file", "WARNING")]
    assert _errors(stored, BASE + "mach 0\ngaf_file g.txt\n" + STATION) == []
    r = _run(stored, "bare_run", text)                    # the motion alone
    assert r["error"] is None and "no panel pressures" in str(r["summary"]["warnings"])


def test_pressures_of_another_table_are_not_used(stored):
    (tab, meta), = load_gaf(stored / "g.txt")
    assert tab.cp.shape == (len(tab.k), 24, 3) and tab.cpg.shape == (len(tab.k), 24)
    tab.Q, tab.cp = tab.Q * 1.01, None
    save_gaf(stored / "other.txt", [(tab, meta)])
    pressure_file(stored / "other.txt").write_bytes(pressure_file(stored / "g.txt").read_bytes())
    (got, m), = load_gaf(stored / "other.txt")
    assert got.cp is None and "another table" in m["pressures_note"]
    pressure_file(stored / "other.txt").write_bytes(b"PK damaged")
    (got, m), = load_gaf(stored / "other.txt")
    assert got.cp is None and "cannot be read" in m["pressures_note"]


def test_pressures_between_two_stored_mach_numbers(stored):
    sets = []
    for m in (0.2, 0.4):
        _run(stored, f"m{m}", BASE + GRID.format(m=m) + STATION + f"gaf_save m{m}.npz\n")
        sets += load_gaf(stored / f"m{m}.npz")
    save_gaf(stored / "two.npz", sets)
    from flaap.launcher.aero_db import mach_interp
    tab, _ = mach_interp(sets, 0.25, "x")
    assert np.allclose(tab.cp, 0.75 * sets[0][0].cp + 0.25 * sets[1][0].cp)
    r = _run(stored, "between", BASE + "mach 0.25\n" + STATION + "gaf_file two.npz\ngaf_mach_interp linear\n")
    assert r["error"] is None
