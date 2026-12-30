"""bodyN from Mach 1 up through the launcher: preflight rules, flutter over a Mach list, gust, trim, stored tables."""
from pathlib import Path

import numpy as np
import pytest

from flaap.io.results_txt import parse_txt, read_result
from flaap.launcher import run_config
from flaap.launcher.parser import parse_text
from flaap.launcher.specs import resolve

BODY = "body1 tiptank, -0.2, 1.5, 0.0, 0.9, 0.06, ellipsoid, nearest\nbody_n_axial 12\nbody_n_circ 8\n"
DECK = (Path(__file__).parents[1] / "configs/flutter/ex36/wing_tiptank.bdf").as_posix()
WING = f"""structure nastran
structure_file {DECK}
units si
symmetry symmetric
surface1 wing, 0.0, 0.0, 0.0, 0.5, 0.0, 1.5, 0.0, 0.5, 5, 8
bref 0.25
nmodes 3
plots false
""" + BODY
FLUTTER = WING + "model flutter\nmode pk\nk_list 0.001, 0.03, 0.1, 0.4, 1.0\ndensity 0.0184\nvelocities 50, 700, 131\n"


def _codes(text):
    return {d.code: d.severity.name for d in resolve(parse_text(text))[1].diagnostics}


def _run(tmp_path, name, text):
    cfg = tmp_path / f"{name}.txt"
    cfg.write_text(text + f"output_dir {(tmp_path / name).as_posix()}\n")
    run_config(str(cfg))
    return read_result(tmp_path / name / "results.txt")["summary"]


def test_rules():
    for mach, method, code in ((1.5, "auto", None), (1.5, "zona7", None), (1.0, "sonic", None),
                               (1.5, "zona6", "CFG-BODY-002"), (1.5, "machbox", "CFG-BODY-001")):
        codes = _codes(FLUTTER + f"mach {mach}\naero_method {method}\n")
        body = {c for c in codes if c.startswith("CFG-BODY-0") and codes[c] in ("ERROR", "WARNING")}
        assert body == ({code} if code else set()), (mach, method, codes)
    codes = _codes(FLUTTER + "mach 1.5\nthickness_section bevel, 0.02, 0.1\n")   # section thickness with a body
    assert "ERROR" not in codes.values(), codes


def _list_speeds(folder):
    rows = (folder / "curves_machlist_pk.txt").read_text(encoding="utf-8").splitlines()
    i = next(j for j, s in enumerate(rows) if s.split()[:2] == ["mach", "density"])
    col, out = rows[i].split().index("V_f"), {}
    for s in rows[i + 1:]:
        p = s.split()
        if not p or p[0] == "end":
            break
        out[round(float(p[0]), 4)] = float(p[col])
    return out


def test_mach_list_carries_the_body_through_mach_one(tmp_path):
    """Every Mach number of the list has the body, and gives the flutter speed of its own single run."""
    _run(tmp_path, "list", FLUTTER + "mach 0.8\nmach_list 0.8, 1.0, 1.3\n")
    speeds = _list_speeds(tmp_path / "list")
    assert sorted(speeds) == [0.8, 1.0, 1.3]
    for M in (1.0, 1.3):
        one = _run(tmp_path, f"m{M}", FLUTTER + f"mach {M}\n")
        assert one["zona6_body_panels"] > 0 and one["body_method"] == "axis doublets"
        assert abs(one["flutter_pk_boundary"]["V_tas"] / speeds[M] - 1) < 1e-3
    bare = _run(tmp_path, "bare", FLUTTER.replace(BODY, "") + "mach 1.3\n")
    thin = _run(tmp_path, "thin", FLUTTER.replace("0.9, 0.06", "0.9, 0.02") + "mach 1.3\n")
    V0, V1 = (s["flutter_pk_boundary"]["V_tas"] for s in (bare, thin))
    # the tank lowers the speed (17 % here, 13 % with 8 x 16 boxes); a tank of a third of the radius changes little
    assert 0.02 < 1 - speeds[1.3] / V0 < 0.25
    assert abs(V1 / V0 - 1) < 0.03


CROP = Path(__file__).parents[1] / "validation/17_flutter_supersonic_complex_crop/input"


@pytest.mark.skipif(not (CROP / "reference_crop_zaero_vgf.txt").exists(), reason="validation case 17 is not in this tree")
def test_wing_body_against_zaero(tmp_path):
    """g and f of 5 modes at V = M a, M 1.2, swept wing on a body at rest, the grid of the ZAERO run (crop.out).
    The body brings the frequencies closer to ZAERO than the wing alone."""
    drop = ("mach ", "velocities ", "aero_method ", "output_dir ", "body_carry ", "structure_file ", "spline_bulk ", "k_list ")
    lines = (CROP / "config_crop_zona6_M0p95.txt").read_text(encoding="utf-8").splitlines()
    text = "\n".join(l for l in lines if not l.startswith(drop)) + f"""
structure_file {(CROP / "zaero/crop.f06").as_posix()}
spline_bulk {(CROP / "spline.bdf").as_posix()}
mach 1.2
aero_method zona7
velocities 375.6677, 441.0012, 9
k_list 0.0, 0.1, 0.2, 0.3, 0.5, 0.8, 1.5, 3.0
"""
    tables = lambda p: parse_txt(p.read_text(encoding="utf-8"))["tables"]
    ref = {int(r[1]): (r[2], r[3]) for r in tables(CROP / "reference_crop_zaero_vgf.txt")["vgf"]["rows"]
           if r[0] == 1.2}
    bare = "\n".join(l for l in text.splitlines() if not l.startswith("body"))
    err = {}
    for name, cfg in (("body", text), ("bare", bare)):
        _run(tmp_path, name, cfg + "\n")
        got = tables(tmp_path / name / "flutter_pk.txt")
        dg, df = [], []
        for m, (g, f) in ref.items():
            t = got[f"branch.{m}"]
            V, G, F = (np.array([r[t["columns"].index(c)] for r in t["rows"]], float) for c in ("V", "g", "freq_hz"))
            at = 1.2 * 340.27872
            assert np.sign(np.interp(at, V, G)) == np.sign(g)
            dg.append(abs(np.interp(at, V, G) - g))
            df.append(abs(np.interp(at, V, F) / f - 1))
        err[name] = (np.mean(dg), np.mean(df))
    assert err["body"][0] < 0.055 and err["body"][1] < 0.02
    assert err["bare"][0] > 1.5 * err["body"][0] and err["bare"][1] > 2 * err["body"][1]


def test_stored_table_belongs_to_the_body_theory(tmp_path):
    """gaf_save / gaf_file: reused for the same bodies, refused for the other body theory."""
    gaf = (tmp_path / "q.txt").as_posix()
    a = _run(tmp_path, "save", FLUTTER + f"mach 1.3\ngaf_save {gaf}\n")
    b = _run(tmp_path, "load", FLUTTER + f"mach 1.3\ngaf_file {gaf}\n")
    assert abs(a["flutter_pk_boundary"]["V_tas"] / b["flutter_pk_boundary"]["V_tas"] - 1) < 1e-9
    other = tmp_path / "other.txt"
    other.write_text(FLUTTER + f"mach 1.3\nbody_method slender\ngaf_file {gaf}\noutput_dir {(tmp_path / 'other').as_posix()}\n")
    run_config(str(other))
    assert "bodies and body method" in (tmp_path / "other" / "results.txt").read_text(encoding="utf-8")
