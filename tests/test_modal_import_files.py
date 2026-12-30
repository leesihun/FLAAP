"""Files next to imported modes: mass matrix (mass_matrix_file), generalized matrices (modal_matrices_file) and element
stresses of the modes (mode_stress_file), against the finite element model that the modes come from."""
from pathlib import Path

import numpy as np
import pytest

from flaap import launcher
from flaap.errors import InputError
from flaap.io.modal_matrices import apply_modal_matrices
from flaap.io.mode_stress import read_dmi_stress, read_text_stress
from flaap.io.op4 import write_op4
from flaap.io.results_txt import read_result
from flaap.launcher.builder import build_case
from flaap.launcher.parser import parse_text
from flaap.launcher.specs import resolve
from flaap.structures.modal import ModalModel

ROOT = Path(__file__).resolve().parents[1]
DECK = ROOT / "configs" / "flutter" / "ex36" / "wing_tiptank.bdf"
GUST = ROOT / "configs" / "gust" / "ex10"
WING = """units si
surface1 wing, 0.0, 0.0, 0.0, 0.5, 0.0, 1.5, 0.0, 0.5, 6, 10
symmetry symmetric
mach 0.0
density 1.225
velocity 20.0
"""
TRIM = WING + "model trim\nmode loads\nnz 1.0\nlift_mass 10.0\nflexible true\nelement_stress true\n"
QUIET = dict(log=lambda *a: None)


def model(n=3, omega=(0.0, 10.0, 25.0), mass=(2.0, 1.0, 0.5)):
    rng = np.random.default_rng(1)
    return ModalModel(np.zeros((4, 3)), rng.normal(size=(4, 6, n)), np.array(omega[:n]), np.array(mass[:n]))


def codes(text):
    return {d.code: d for d in resolve(parse_text(text))[1].diagnostics}


# ------------------------------------------------------------------ generalized matrices
def test_modes_that_are_not_eigenvectors_give_the_same_model(tmp_path):
    true = model()
    R = np.array([[1.0, 0.3, -0.2], [0.0, 1.0, 0.4], [0.0, -0.5, 1.0]])      # rigid mode kept, elastic ones mixed
    given = ModalModel(true.nodes, true.shapes @ R, np.array([0.0, 11.0, 20.0]), np.ones(3))
    B = np.array([[0.2, 0.1, 0.0], [0.1, 0.3, 0.0], [0.0, 0.0, 0.1]])
    write_op4(tmp_path / "m.op4", {"SMHH": R.T @ true.M @ R, "SKHH": R.T @ true.K @ R, "SBHH": R.T @ B @ R})
    got = apply_modal_matrices(tmp_path / "m.op4", given, **QUIET)
    np.testing.assert_allclose(got.omega, true.omega, rtol=1e-10, atol=1e-12)
    s = np.linalg.lstsq(true.dof_vectors(), got.dof_vectors(), rcond=None)[0]
    np.testing.assert_allclose(s, np.diag(np.diag(s)), atol=1e-10)            # the same modes, other lengths
    np.testing.assert_allclose(got.M, s.T @ true.M @ s, atol=1e-10)
    np.testing.assert_allclose(got.viscous, s.T @ B @ s, atol=1e-10)


def test_diagonal_matrices_keep_the_shapes(tmp_path):
    mm = model()
    write_op4(tmp_path / "k.op4", {"KHH": np.diag([0.0, 400.0, 50.0])})
    got = apply_modal_matrices(tmp_path / "k.op4", mm, **QUIET)
    np.testing.assert_array_equal(got.shapes, mm.shapes)
    np.testing.assert_allclose(got.omega, [0.0, 20.0, 10.0])
    np.testing.assert_allclose(got.gen_mass, mm.gen_mass)


def test_units_dmi_and_modes_in_use(tmp_path):
    mm = model(2)
    mm.file_modes = [1, 3]
    (tmp_path / "m.dat").write_text("DMI,MHH,0,6,1,0,,3,3\nDMI,MHH,1,1,4.0\nDMI,MHH,2,2,9.0\nDMI,MHH,3,3,5.0\n")
    got = apply_modal_matrices(tmp_path / "m.dat", mm, length_scale=0.1, mass_scale=10.0, **QUIET)
    np.testing.assert_allclose(got.gen_mass, [0.4, 0.5])


@pytest.mark.parametrize("mats, word", [
    ({"MHH": np.eye(2)}, "2 rows"),
    ({"MHH": -np.eye(3)}, "positive definite"),
    ({"MHH": np.eye(3), "KHH": -np.eye(3)}, "negative stiffness"),
    ({"MHH": np.triu(np.ones((3, 3)))}, "not symmetric"),
    ({"KHH": (1 + 0.02j) * np.eye(3)}, "complex"),
    ({"XYZ": np.eye(3)}, "none is a generalized"),
])
def test_wrong_matrices_are_named(tmp_path, mats, word):
    write_op4(tmp_path / "m.op4", mats)
    with pytest.raises(InputError, match=word) as e:
        apply_modal_matrices(tmp_path / "m.op4", model(), **QUIET)
    assert e.value.field_name == "modal_matrices_file"


def test_lighter_tank_against_the_deck(tmp_path):
    """configs/flutter/ex54: the coupled matrices give the frequencies of the deck with the lighter tank."""
    d = ROOT / "configs" / "flutter" / "ex54"
    v, _ = resolve(parse_text((d / "config_wing_tiptank_fuel_burnt.txt").read_text(encoding="utf-8")))
    got = build_case(v, d, **QUIET).modal.freq_hz
    s = DECK.read_text().replace("336       0     1.5", "336       0     1.0").replace(
        "0.0027       0 0.10125       0       0 0.10125", "0.0018       0  0.0675       0       0  0.0675")
    (tmp_path / "w.bdf").write_text(s)
    v, _ = resolve(parse_text(WING + "model flutter\nstructure nastran\nstructure_file w.bdf\nnmodes 6\nvelocities 5, 10, 2\n"))
    ref = build_case(v, tmp_path, **QUIET).modal.freq_hz
    np.testing.assert_allclose(got, ref, rtol=1e-3)
    assert ref[0] > 1.05 * 0.7967                                             # full tank


# ------------------------------------------------------------------ files of a deck's own modes
@pytest.fixture(scope="module")
def files(tmp_path_factory):
    """Modes, mass matrix and mode stresses of the tip-tank wing, 16 modes, written from its finite element model."""
    from flaap.io.nastran_pch import write_pch
    from flaap.loads_net import nodal_mass_model
    from flaap.stress import element_groups, recover
    from flaap.stress_history import _tables
    d = tmp_path_factory.mktemp("modes")
    v, _ = resolve(parse_text(TRIM + f"structure nastran\nstructure_file {DECK.as_posix()}\nnmodes 16\n"))
    case = build_case(v, d, **QUIET)
    nm, _ = nodal_mass_model(case)
    g, sec, nodes, unit = element_groups(case)
    o = np.argsort(nm.node_ids)
    MP = nm.mul_M(nm.Phi)
    s = 1.0 / np.sqrt(np.einsum("ij,ij->j", nm.Phi, MP))
    w = np.sqrt(np.einsum("ij,ij->j", nm.Phi, nm.mul_K(nm.Phi))) * s
    write_pch(ModalModel(nm.nodes[o], nm.Phi.reshape(nm.nn, 6, -1)[o] * s, w, np.ones(16), node_ids=nm.node_ids[o]),
              str(d / "w.pch"))
    dof = (6 * o[:, None] + np.arange(6)).ravel()
    write_op4(d / "mgg.op4", {"MGG": case.extra["nastran_fe"].M.toarray()[np.ix_(dof, dof)]})
    write_op4(d / "mgh.op4", {"MGH": (MP * s)[dof]})
    sol = [recover(g, sec, nodes, nm.Phi[:, k].reshape(-1, 6) * s[k], (1.0,) * 4) for k in range(16)]
    lines = [f"element{e}.{key} " + " ".join(f"{x:.9e}" for x in t.C[:, j, i]) for t in _tables(sol).values()
             for j, e in enumerate(t.ids) for i, key in enumerate(t.keys)]
    (d / "s.txt").write_text("\n".join(lines))
    (d / "imp.txt").write_text(f"structure nastran_pch\nstructure_file w.pch\nbulk_file {DECK.as_posix()}\nmodal_mass unit\n"
                               "nmodes 16\n")
    return d


def run(d, name, text):
    (d / f"{name}.txt").write_text(text, encoding="utf-8")
    launcher.run_config(str(d / f"{name}.txt"), output_dir=str(d / name), verbose=False)
    assert read_result(str(d / name / "results.txt"))["status"] == "ok"
    return d / name


def test_trim_stresses_and_station_loads_against_the_deck(files):
    sta = "station1 root, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0\n"
    imp = (files / "imp.txt").read_text()
    a = run(files, "deck", TRIM + sta + f"structure nastran\nstructure_file {DECK.as_posix()}\nnmodes 16\n")
    b = run(files, "gg", TRIM + sta + imp + "mass_matrix_file mgg.op4\nmode_stress_file s.txt\n")
    x, y = (read_result(str(q / "element_stress.txt")) for q in (a, b))
    ref, got = ({r["element"]: r["von_mises"] for r in q["shells"]} for q in (x, y))
    assert ref.keys() == got.keys()
    assert max(abs(got[e] - ref[e]) for e in ref) < 0.04 * max(ref.values())  # 16 modes; the rest is truncation
    assert "imported modes" in y["solution"]


def test_the_weight_needs_the_whole_mass_matrix(files):
    """M Phi says nothing about the inertia of a motion that is not one of the modes (1 g on a clamped wing)."""
    text = TRIM + (files / "imp.txt").read_text() + "mass_matrix_file mgh.op4\nmode_stress_file s.txt\n"
    (files / "gh.txt").write_text(text)
    launcher.run_config(str(files / "gh.txt"), output_dir=str(files / "gh"), verbose=False)
    res = read_result(str(files / "gh" / "results.txt"))
    assert res["status"] == "error" and "M Phi" in res["error"] and res["error_field"] == "mass_matrix_file"


def test_mass_matrix_gives_the_inertia_of_the_deck(files):
    from flaap.loads_net import nodal_mass_model
    head = TRIM.replace("element_stress true\n", "")
    v, _ = resolve(parse_text(head + f"structure nastran\nstructure_file {DECK.as_posix()}\nnmodes 16\n"))
    a = nodal_mass_model(build_case(v, files, **QUIET))[0]
    for f in ("mgg.op4", "mgh.op4"):
        v, _ = resolve(parse_text(head + (files / "imp.txt").read_text() + f"mass_matrix_file {f}\n"))
        case = build_case(v, files, **QUIET)
        b = nodal_mass_model(case)[0]
        assert case.extra["imported_mass"].residual < 1e-5
        mb = np.diag(b.Phi.T @ b.mul_M(b.Phi))
        np.testing.assert_allclose(mb, case.modal.gen_mass, rtol=1e-5)
        if f == "mgh.op4":
            continue
        ga, gb = np.zeros(6 * a.nn), np.zeros(6 * b.nn)
        ga[2::6], gb[2::6] = 1.0, 1.0
        assert gb @ b.mul_M(gb) == pytest.approx(ga @ a.mul_M(ga), rel=1e-6)
        pa = np.abs(a.Phi.T @ a.mul_M(ga)) / np.sqrt(np.diag(a.Phi.T @ a.mul_M(a.Phi)))
        pb = np.abs(b.Phi.T @ b.mul_M(gb)) / np.sqrt(np.diag(b.Phi.T @ b.mul_M(b.Phi)))
        np.testing.assert_allclose(pb, pa, atol=1e-5 * pa.max())


def test_a_mass_matrix_of_another_model_is_refused(files):
    write_op4(files / "small.op4", {"MGG": np.eye(12)})
    v, _ = resolve(parse_text(TRIM + (files / "imp.txt").read_text() + "mass_matrix_file small.op4\n"))
    with pytest.raises(InputError) as e:
        build_case(v, files, **QUIET)
    assert e.value.field_name == "mass_matrix_file"


# ------------------------------------------------------------------ readers of the stresses
def test_text_table_and_dmi_cards(tmp_path):
    (tmp_path / "s.txt").write_text("% comment\nmodes 1 3\nelement7.sx_top 1.0 -2.0\nroot_bolt force 5.0 6.0\n")
    named, _ = read_text_stress(tmp_path / "s.txt")
    assert named["element7.sx_top"][1] == {1: 1.0, 3: -2.0}
    assert named["root_bolt"][0] == "force" and named["root_bolt"][1][3] == 6.0
    (tmp_path / "s.dat").write_text("DMI,SMAT,0,2,1,0,,3,2\nDMI,SMAT,1,1,1.5,2.5\nDMI,SMAT,2,3,-4.0\n")
    named, _ = read_dmi_stress(tmp_path / "s.dat")
    assert [t[1] for t in named.values()] == [{1: 1.5, 2: 2.5}, {3: -4.0}]


def test_tables_of_two_files_are_joined():
    from flaap.stress_history import _Table, joined_tables
    def tab(ids, x):
        return {"shells": _Table("shells", np.array(ids), ["sx_top"], np.full((2, len(ids), 1), x), None, None,
                                 [{} for _ in ids])}
    t = joined_tables(tab([1, 2, 3], 1.0), tab([3, 2], 5.0))["shells"]
    assert list(t.ids) == [2, 3] and t.C.shape == (4, 2, 1)
    np.testing.assert_array_equal(t.C[:, 0, 0], [1.0, 1.0, 5.0, 5.0])


# ------------------------------------------------------------------ checks before the run
def test_config_checks(tmp_path):
    imp = f"structure nastran_pch\nstructure_file {(GUST / 'tank_modes.pch').as_posix()}\nbulk_file {DECK.as_posix()}\n"
    got = codes(TRIM + imp + "mass_matrix_file no.op4\nmodal_matrices_file no.op4\nmode_stress_file no.txt\n")
    assert {"CFG-MASS-002", "CFG-MASS-005", "CFG-STRESS-005"} <= got.keys()
    ok = f"mode_stress_file {(GUST / 'tank_mode_stress.txt').as_posix()}\n"
    assert not {c for c in codes(TRIM + imp + ok) if c.startswith("CFG-STRESS")}
    assert "CFG-STRESS-006" in codes(TRIM.replace("element_stress true\n", "") + imp + ok)
    assert "CFG-MASS-003" in codes(TRIM + imp + "mass_matrix_name MGG\n")
    deck = f"structure nastran\nstructure_file {DECK.as_posix()}\n"
    got = codes(TRIM + deck + "mass_matrix_file a\nmodal_matrices_file a\nmode_stress_file a\n")
    assert {"CFG-MASS-001", "CFG-MASS-004", "CFG-STRESS-004"} <= got.keys()
