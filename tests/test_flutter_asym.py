"""Store on one side of a half model (``asym_massN``): against the model of both sides, and the limits."""
from pathlib import Path

import numpy as np
import pytest

from flaap.io.results_txt import read_result
from flaap.launcher import run_config
from flaap.launcher.parser import parse_text
from flaap.launcher.specs import resolve

ROOT = Path(__file__).resolve().parents[1]
PLATE = (ROOT / "configs/flutter/ex5/plate_free_free.bdf").as_posix()
FREE = f"""model flutter
mode all
methods pk, p, g, k
structure nastran
structure_file {PLATE}
units si
nmodes 10
rigid_modes true
bref 0.0762
mach 0.0
k_list 0.001, 0.05, 0.15, 0.35, 0.6, 1.0
density 1.225
velocities 20, 90, 36
nlag 4
plots false
"""
HALF = "surface1 plate, -0.1524, 0.0, 0.0, 0.1524, -0.1524, 0.1524, 0.0, 0.1524, 4, 4\nsymmetry symmetric\n"
WHOLE = "surface1 plate, -0.1524, -0.1524, 0.0, 0.1524, -0.1524, 0.1524, 0.0, 0.1524, 4, 8\nsymmetry none\n"
GOLAND = """model flutter
mode pk
structure goland
nmodes 6
symmetry symmetric
mach 0.0
aero_nchord 4
aero_nspan 6
k_list 0.001, 0.05, 0.2, 0.5, 1.0
density 1.225
velocities 60, 220, 41
plots false
"""


def run(tmp_path, name, text):
    p = tmp_path / f"{name}.txt"
    p.write_text(text)
    r = run_config(p, output_dir=str(tmp_path / name), verbose=False)
    assert r["status"] == "ok", r.get("error")
    return r["summary"]


def errors(text):
    _, rep = resolve(parse_text(text))
    return [(d.code, d.field) for d in rep.diagnostics if d.severity.name == "ERROR"]


def test_equals_the_model_of_both_sides(tmp_path):
    """Half model with the store = panels of both sides with the same point mass, every method; left = right."""
    a = run(tmp_path, "half", FREE + HALF + "asym_mass1 0.05, 0.1524, 0.0, 0.05\n")
    b = run(tmp_path, "left", FREE + HALF + "asym_mass1 0.05, -0.1524, 0.0, 0.05\n")
    run(tmp_path, "whole", FREE + WHOLE + "variation1 point_mass, 0.05, 0.1524, 0.0, 0, 0.05\n")
    for m in ("pk", "p", "k"):
        v = a[f"flutter_{m}_boundary"]
        t = read_result(tmp_path / "whole" / f"curves_variation_{m}.txt")["curves"]
        # the p method fits rational functions to Q(k), here to one symmetry at a time
        assert v["V_tas"] == pytest.approx(t["V_f"][1], rel=3e-3 if m == "p" else 2e-5)
        assert v["f_hz"] == pytest.approx(t["f_f"][1], rel=3e-3 if m == "p" else 2e-5)
        assert b[f"flutter_{m}_boundary"]["V_tas"] == pytest.approx(v["V_tas"], rel=1e-5)
        assert abs(t["V_f"][1] / t["V_f"][0] - 1) > 0.03                   # the store matters
    # the g method also has the slow rigid-body root of the free plate, so it states no boundary; its flutter crossing
    g = [c["velocity"] for c in a["flutter_g_crossings"] if c["kind"] == "flutter"]
    assert min(g, key=lambda x: abs(x - a["flutter_pk"]["velocity"])) == pytest.approx(a["flutter_pk"]["velocity"], rel=0.02)
    assert a["asym_mass_coupling"] > 0.3


def test_against_a_store_in_the_deck(tmp_path):
    """The same store as a CONM2 of the full-span deck: its own modes, nothing of this method. The half model gets
    there with the number of modes (its modes are those without the store)."""
    src = Path(PLATE).read_text()
    i = src.rfind("ENDDATA")
    (tmp_path / "store.bdf").write_text(src[:i] + "CONM2,90001,91,,0.05\n" + src[i:])      # grid 91: (0, 0.1524, 0)
    base = FREE.replace("mode all\nmethods pk, p, g, k", "mode pk")
    ref = run(tmp_path, "deck", base.replace(PLATE, "store.bdf") + WHOLE)["flutter_pk"]
    gap = [abs(run(tmp_path, f"n{n}", base.replace("nmodes 10", f"nmodes {n}") + HALF
                   + "asym_mass1 0.0, 0.1524, 0.0, 0.05\n")["flutter_pk"]["velocity"] / ref["velocity"] - 1)
           for n in (10, 20)]
    assert gap[1] < 0.004 and gap[1] < 0.5 * gap[0]


def test_clamped_half_wing_same_store_on_both_sides(tmp_path):
    """Goland half wing: equal stores left and right leave nothing between the two symmetries, and the symmetric
    part is the half model with the mass; one store alone lies elsewhere and is the same left and right."""
    s = "1.2, 5.0, -0.2, 30, 5, 8, 10"
    both = run(tmp_path, "both", GOLAND + f"asym_mass1 {s}\nasym_mass2 {s.replace('5.0', '-5.0', 1)}\n")
    assert both["asym_mass_coupling"] == pytest.approx(0.0, abs=1e-12)
    one = {k: run(tmp_path, k, GOLAND + f"asym_mass1 {x}\n") for k, x in
           (("right", s), ("left", s.replace("5.0", "-5.0", 1)))}
    vr, vl = one["right"]["flutter_pk_boundary"]["V_tas"], one["left"]["flutter_pk_boundary"]["V_tas"]
    assert vr == pytest.approx(vl, rel=1e-9)
    assert one["right"]["asym_mass_coupling"] > 0.05
    m = "1.2, 5.0, -0.2, 30"
    sym = run(tmp_path, "sym", GOLAND + f"modes_select 1, 2, 3, 4, 5, 6\nasym_mass1 {m}\nasym_mass2 {m.replace('5.0', '-5.0', 1)}\n")
    run(tmp_path, "var", GOLAND + f"variation1 point_mass, {m}, 0\n".replace(", 30, 0", ", 0, 30"))
    t = read_result(tmp_path / "var" / "curves_variation_pk.txt")["curves"]
    assert sym["flutter_pk_boundary"]["V_tas"] == pytest.approx(t["V_f"][1], rel=1e-6)


def test_mass_matrix_of_a_rigid_body():
    """Rigid plunge / roll of a half structure: 1/2 m [1, y; y, y^2 + Ixx/m] for either side, mirrored for y < 0."""
    from flaap.launcher.flutter_asym import mass_matrix
    from flaap.structures.modal import ModalModel
    nodes = np.array([[0.0, 0, 0], [0, 2, 0], [0, 4, 0]])
    s, a = np.zeros((3, 6, 1)), np.zeros((3, 6, 1))
    s[:, 2, 0] = 1.0                                       # plunge
    a[:, 2, 0], a[:, 3, 0] = nodes[:, 1], 1.0              # roll about x, right side up
    ms, ma = (ModalModel(nodes, x, np.zeros(1), np.ones(1)) for x in (s, a))
    for y in (3.0, -3.0):
        D, info = mass_matrix(ms, ma, [[0, y, 0, 10.0, 7.0, 1.0, 1.0]], full=False)
        assert D == pytest.approx(0.5 * np.array([[10.0, 10 * y], [10 * y, 10 * y * y + 7.0]]))
        assert info[0]["distance"] == pytest.approx(1.0)


def test_free_half_structure_needs_the_other_half(tmp_path):
    """A half structure that can move says nothing about the other symmetry: refused with the key to give."""
    from flaap.launcher import flutter_asym as A
    from flaap.structures.modal import ModalModel
    import types
    nodes = np.array([[0.0, 0, 0], [0, 2, 0], [0, 4, 0], [1, 0, 0]])
    modal = ModalModel(nodes, np.zeros((4, 6, 2)), np.array([0.0, 50.0]), np.ones(2))
    case = types.SimpleNamespace(modal=modal, mesh=types.SimpleNamespace(symmetry="symmetric"), extra={})
    old, A.build_case = A.build_case, lambda v, base: case
    try:
        with pytest.raises(A.InputError, match="free to move") as e:
            A.build(types.SimpleNamespace(log=lambda *_: None), {"asym_mass1": [0, 3, 0, 5], "symmetry": "symmetric"}, tmp_path)
    finally:
        A.build_case = old
    assert e.value.field_name == "asym_other_half"


@pytest.mark.parametrize("extra, field", [
    ("symmetry none\nasym_mass1 1, 2, 0, 5\n", "asym_mass1"),
    ("asym_mass1 1, 2, 0\n", "asym_mass1"),
    ("asym_mass1 1, 2, 0, -5\n", "asym_mass1"),
    ("asym_mass1 1, 2, 0, 5\nmach_list 0, 0.3\n", "mach_list"),
    ("asym_mass1 1, 2, 0, 5\nmode_symmetry all\n", "mode_symmetry"),
    ("asym_mass1 1, 2, 0, 5\nvariation1 point_mass, 1, 2, 0, 5, 9\n", "variation1"),
    ("asym_mass1 1, 2, 0, 5\nasym_other_half nowhere.txt\n", "asym_other_half"),
])
def test_refused_settings(extra, field):
    text = GOLAND.replace("symmetry symmetric\n", "") + extra if "symmetry none" in extra else GOLAND + extra
    assert field in [f for _, f in errors(text)], errors(text)


def test_not_read_outside_flutter():
    text = GOLAND.replace("model flutter\nmode pk", "model flutter\nmode gaf") + "asym_mass1 1, 2, 0, 5\n"
    _, rep = resolve(parse_text(text))
    assert any(d.code == "CFG-KEY-003" and d.field == "asym_mass1" for d in rep.diagnostics)
