"""ZAERO-style aero input (fix group zaero_input, 2026-12-14): .fre modal reader, density beyond ISA, spline sets
with box regions / ATTACH, 3-grid surface splines, beam spline along a given axis, body section tables, attachN,
box spacing keys, body_carry, the aero method of a stored GAF table and the modes.txt header."""
from pathlib import Path

import numpy as np
import pytest

from flaap.launcher import parse_text, resolve
from flaap.launcher.diagnostics import Severity


def _errors(rep):
    return [d for d in rep.diagnostics if d.severity is Severity.ERROR]

ROOT = Path(__file__).resolve().parents[1]
F16_FRE = ROOT / "validation/research/benchmark_search_2026-12-13/1X_flutter/ZAERO_F16_MA41_antisym/files/f16anti.fre"
F16_TXT = ROOT / "validation/research/run_2026-12-14/f16/inputs/f16anti_modes.txt"


# ------------------------------------------------------------------------------------------------ .fre reader
def _write_fre(path):
    lines = ["$ tiny test file", "3   2", "  1  0.0 0.0 0.0", "  2  10.0 0.0 0.0", "  3  0.0 20.0 1.0",
             "$ MODE 1: RIGID PLUNGE", "  0.0  2.0"]
    lines += [f"  {g}  0.0 0.0 1.0 0.0 0.0 0.0" for g in (1, 2, 3)]
    lines += ["$ MODE 2: WING BENDING.", "  0.31416E+02  0.5"]
    lines += ["  3  0.0 0.0 2.0 0.01 0.0 0.0", "  1  0.0 0.0 0.0 0.0 0.0 0.0", "  2  0.0 0.0 0.5 0.0 -0.02 0.0"]
    path.write_text("\n".join(lines) + "\n")


def test_fre_reader_units_and_modes(tmp_path):
    from flaap.io.zaero_fre import read_fre, read_zaero_fre
    p = tmp_path / "t.fre"
    _write_fre(p)
    d = read_fre(str(p))
    assert list(d["ids"]) == [1, 2, 3] and d["shapes"][2, 2, 1] == 2.0      # rows by grid id, any order
    mm = read_zaero_fre(str(p), length_scale=0.0254, mass_scale=175.126835)
    assert mm.omega.size == 1                                               # rigid mode dropped by default
    assert mm.freq_hz[0] == pytest.approx(31.416 / (2 * np.pi))
    assert mm.gen_mass[0] == pytest.approx(0.5 * 175.126835 * 0.0254 ** 2)
    assert mm.nodes[2] == pytest.approx([0.0, 20 * 0.0254, 0.0254])
    assert mm.shapes[2, 2, 0] == pytest.approx(2.0 * 0.0254) and mm.shapes[2, 3, 0] == pytest.approx(0.01)
    assert mm.labels == ["wing_bending"]
    mm2 = read_zaero_fre(str(p), rigid=True)
    assert mm2.omega.size == 2 and mm2.omega[0] == 0.0


def test_fre_structure_route(tmp_path):
    p = tmp_path / "t.fre"
    _write_fre(p)
    cfg = tmp_path / "c.txt"
    cfg.write_text(f"model modal\nstructure zaero_fre\nstructure_file {p.name}\nunits in_lbf_s\nplots false\n"
                   f"output_dir {tmp_path / 'out'}\n")
    from flaap.launcher import parse_config
    from flaap.launcher.builder import build_structure
    v, rep = resolve(parse_config(cfg))
    assert not _errors(rep), [d.message for d in _errors(rep)]
    modal = build_structure(v, tmp_path, log=lambda *a: None)[0]
    assert modal.nodes[1, 0] == pytest.approx(0.254)


@pytest.mark.skipif(not (F16_FRE.is_file() and F16_TXT.is_file()), reason="F-16 research files not present")
def test_fre_f16_against_roundtrip():
    from flaap.io.modal_txt import read_modal_txt
    from flaap.io.zaero_fre import read_zaero_fre
    mm = read_zaero_fre(str(F16_FRE), None, length_scale=0.0254, mass_scale=175.126835, rigid=True)
    ref = read_modal_txt(str(F16_TXT), None, rigid=True)
    assert mm.omega.size == 15 and mm.nodes.shape == (744, 3)
    assert np.allclose(mm.omega, ref.omega) and np.allclose(mm.gen_mass, ref.gen_mass)
    assert np.allclose(mm.shapes, ref.shapes)
    # f16ma41.out modal table: mode 4 (missile pitch) 5.4756 Hz, mode 5 5.7154 Hz (roundtrip.log: max 0.0004 Hz)
    assert mm.freq_hz[3:5] == pytest.approx([5.4756, 5.7154], abs=5e-4)


# ------------------------------------------------------------------------------------------------ flight columns
def test_flight_columns_density_beyond_isa():
    from flaap.flutter_param import flight_columns
    c = flight_columns(np.array([300.0, 300.0]), np.array([1.225, 3.85]))
    assert np.isfinite(c["altitude"][0]) and np.isnan(c["altitude"][1])
    assert c["q"][1] == pytest.approx(0.5 * 3.85 * 300.0 ** 2)


# ------------------------------------------------------------------------------------------------ spline sets
ZDECK = """$ ZAERO-style spline cards
CAERO7,101,WING,0,3,5
SET1,7,1,2,3
SET1,7,4
SET1,8,5,6,7
PANLST1,11,101,101,102
PANLST1,12,101,103,104
PANLST1,13,101,105,108
SPLINE1,1,IPS,,11,7
SPLINE1,2,IPS,,12,8
ATTACH,3,FIN,13,99
"""


def test_read_spline_sets_regions(tmp_path):
    from flaap.io.nastran import read_spline_sets
    p = tmp_path / "z.inp"
    p.write_text(ZDECK)
    s = read_spline_sets(str(p))
    assert s.layout[101] == (2, 4)                                   # NSPAN 3 / NCHORD 5 division lines
    assert list(s[101]) == [1, 2, 3, 4, 5, 6, 7]                     # union; repeated SET1 7 accumulates
    pcs = s.pieces[101]
    assert [p_["kind"] for p_ in pcs] == ["spline", "spline", "attach"]
    assert pcs[0]["boxes"] == [(0, 0), (0, 1)] and list(pcs[0]["grids"]) == [1, 2, 3, 4]
    assert pcs[1]["boxes"] == [(0, 2), (0, 3)]
    assert pcs[2]["grid"] == 99 and pcs[2]["boxes"] == [(1, 0), (1, 1), (1, 2), (1, 3)]


def test_spline_set_id():
    from flaap.launcher.builder import spline_set_id
    assert spline_set_id("caero1001") == 1001 and spline_set_id("1001") == 1001
    assert spline_set_id("bl15_78001") == 78001 and spline_set_id("MAINWING_s0_1_c0_4_101") == 101
    assert spline_set_id("wing_left") is None and spline_set_id("wing") is None


def _flat_mesh(nc=4, ns=2):
    from flaap.geometry import Surface, build_mesh
    return build_mesh([Surface("wing_101", (0, 0, 0), 1.0, (0, 1.0, 0), 1.0, nchord=nc, nspan=ns)], "none")


def test_surface_scope_regions_and_attach(tmp_path):
    """Box regions of the deck splines: chord boxes 0-1 on grids 1-4 (w = 1), 2-3 on grids 5-7 (w = 3, three
    grids), the outer strip rigid with grid 99 (w = 5)."""
    from flaap.io.nastran import read_spline_sets
    from flaap.launcher.builder import _surface_scope_modes
    from flaap.structures.modal import ModalModel
    p = tmp_path / "z.inp"
    p.write_text(ZDECK)
    sets = read_spline_sets(str(p))
    mesh = _flat_mesh()
    nodes = np.array([[0.0, 0.0, 0], [0.5, 0.0, 0], [0.0, 0.5, 0], [0.5, 0.5, 0],
                      [0.6, 0.0, 0], [1.0, 0.0, 0], [0.8, 0.5, 0], [0.5, 1.0, 0]])
    ids = np.array([1, 2, 3, 4, 5, 6, 7, 99])
    sh = np.zeros((8, 6, 1))
    sh[:4, 2, 0], sh[4:7, 2, 0], sh[7, 2, 0] = 1.0, 3.0, 5.0
    mm = ModalModel(nodes, sh, np.array([10.0]), np.array([1.0]), node_ids=ids)
    md = _surface_scope_modes(mesh, mm, "ips", {}, ["m1"], log=lambda *a: None, sets=sets, extra={})
    h = md.h_c[:, 0].reshape(2, 4)                                  # (strip, chord)
    assert h[0, :2] == pytest.approx([1.0, 1.0]) and h[0, 2:] == pytest.approx([3.0, 3.0])   # 3-grid IPS: plane
    assert h[1] == pytest.approx([5.0] * 4)
    assert np.allclose(md.hx_c[:, 0], 0.0, atol=1e-9)


def test_attach_key_on_plate_case(tmp_path):
    """attachN: a fin with no structural node near it moves rigidly with one plate node (spline_scope surface)."""
    from flaap.launcher.builder import build_case
    cfg = ("model flutter\nmode pk\nstructure plate\nplate_root_le 0, 0, 0\nplate_root_chord 0.5\n"
           "plate_tip_le 0, 1.0, 0\nplate_tip_chord 0.5\nplate_nchord 4\nplate_nspan 8\nthickness 0.003\n"
           "nmodes 4\nmach 0.0\nspline_scope surface\n"
           "surface1 wing, 0, 0, 0, 0.5, 0, 1.0, 0, 0.5, 4, 6\n"
           "surface2 fin, 0.3, 1.0, 0.0, 0.2, 0.4, 1.0, 0.3, 0.1, 2, 2\n"
           "attach1 nearest, fin\nplots false\n")
    v, rep = resolve(parse_text(cfg))
    assert not _errors(rep), [d.message for d in _errors(rep)]
    case = build_case(v, tmp_path, log=lambda *a: None)
    m, mo, md = case.mesh, case.modal, case.modes
    fin = m.surface_id == 1
    j = int(case.mesh.spline_nodes[1][0])
    t, th = mo.shapes[j, :3, :], mo.shapes[j, 3:, :]
    P = m.colloc[fin] - mo.nodes[j]
    u = t.T[None] + np.cross(th.T[None], P[:, None, :])
    assert np.allclose(md.h_c[fin, :mo.omega.size], np.einsum("bmi,bi->bm", u, m.normal[fin]))
    assert np.allclose(md.hx_c[fin, :mo.omega.size], m.normal[fin] @ np.cross(th.T, [1.0, 0, 0]).T)


def test_beam_spline_along_given_axis():
    from flaap.geometry import Surface, build_mesh
    from flaap.structures.spline import line_beam_spline
    m = build_mesh([Surface("rail", (0, 0, 0), 1.0, (0, 0.1, 0), 1.0, nchord=8, nspan=1)], "none")
    nodes = np.c_[np.linspace(0, 1, 5), np.full(5, 0.05), np.zeros(5)]
    op = line_beam_spline(m, nodes, axis=(1.0, 0.0, 0.0))        # a chordwise line: refused without the axis
    c = 0.1
    sh = np.zeros((5, 6, 2))
    sh[:, 2, 0], sh[:, 4, 0] = c * nodes[:, 0] ** 2, -2 * c * nodes[:, 0]      # bending w = c x^2 along the rail
    sh[:, 3, 1] = 0.02
    sh[:, 2, 1] = 0.02 * nodes[:, 1]                                         # roll about the rail
    hc, hx, _ = op.modal(sh)
    assert hc[:, 0] == pytest.approx(c * m.colloc[:, 0] ** 2, abs=1e-12)
    assert hx[:, 0] == pytest.approx(2 * c * m.colloc[:, 0], abs=1e-9)
    assert hc[:, 1] == pytest.approx(0.02 * m.colloc[:, 1], abs=1e-12)
    with pytest.raises(ValueError):
        line_beam_spline(m, nodes)


# ------------------------------------------------------------------------------------------------ bodies
def test_body_section_tables():
    from flaap.aero.zona6 import body_from_sections, body_from_table
    T = np.array([[0.0, 0.0], [0.5, 0.2], [1.0, 0.2]])
    b = body_from_table("s", (1.0, 2.0, 0.5), "circle", T, 1.0, n_circ=8)
    ref = body_from_sections("s", 1.0 + T[:, 0], np.full(3, 2.0), np.full(3, 0.5), T[:, 1], T[:, 1], 8, cap=False)
    assert np.allclose(b.corners, ref.corners) and b.n == 16                  # open ends: no cap panels
    bc = body_from_table("s", (1.0, 2.0, 0.5), "circle", T, 1.0, n_circ=8, cap=True)
    assert bc.n == 24
    E = np.array([[0.0, 0, 0, 0.0, 0.0], [1.0, 0.0, 0.1, 0.3, 0.2], [2.0, 0.0, 0.1, 0.3, 0.2]])
    be = body_from_table("e", (0, 0, 0), "ellipse", E, 2.0, n_circ=4, half=True)
    assert be.centroid[:, 1].min() >= 0 and be.volume == pytest.approx(np.pi * 0.3 * 0.2 * 1.0 + 0, rel=0.4)
    # points: half section (y >= 0, bottom -> top) of a fuselage
    Pt = np.array([[0.0] + [0, 0, 0] + [0, 0, 0], [1.0, 0, 0.2, 0, -0.2, 0, 0.2], [2.0, 0, 0.2, 0, -0.2, 0, 0.2]])
    bp = body_from_table("f", (0, 0, 0), "points", Pt, 2.0, half=True)
    rad = bp.centroid * [0, 1, 1]
    assert bp.n == 4 and np.all(np.einsum("ij,ij->i", rad, bp.normal)[2:] > 0)          # 2 panels per ring, outward


def test_body_sections_key_and_profile(tmp_path):
    from flaap.launcher.builder import body_panels, body_section_table
    (tmp_path / "sec.txt").write_text("% table\ncircle\n0 0\n0.5 0.2\n1.0, 0.2\n")
    kind, T = body_section_table("sec.txt", tmp_path)
    assert kind == "circle" and T.shape == (3, 2)
    v = {"body1": ["store", 0.0, 1.0, 0.0, 1.0, 0.2, "ellipsoid"], "body_sections1": ["profile", 0, 0, 0.5, 0.2, 1, 0.2]}
    b, what = body_panels(v, "body1", 10, 8, False, 0)
    assert "profile" in what and "closed" in what
    v["body_caps"] = "no"
    b2, _ = body_panels(v, "body1", 10, 8, False, 0)
    assert b2.n == b.n - 8
    with pytest.raises(ValueError):
        body_section_table(["ellipse", 0, 0, 0, 1], None)


def test_body_rules_and_carry_warning():
    base = ("model flutter\nmode pk\nstructure goland\nmach 0.5\naero_method zona6\nsymmetry symmetric\n"
            "surface1 wing, 0.0, 0.762, 0.0, 2.54, 1.27, 2.54, 0.0, 1.27, 5, 5\n"
            "body1 fuselage, -2.54, 0.0, 0.0, 5.08, 0.762, ellipsoid\n")
    _, rep = resolve(parse_text(base))
    sev = {d.code: d.severity.name for d in rep.diagnostics}
    assert sev.get("CFG-BODY-007") == "WARNING"
    _, rep = resolve(parse_text(base + "body_carry auto\n"))
    assert {d.code: d.severity.name for d in rep.diagnostics}.get("CFG-BODY-007") == "NOTICE"
    _, rep = resolve(parse_text(base + "body_carry maybe\nattach1 12, nofin\nbody_sections2 circle, 0, 0, 1, 1\n"))
    codes = {d.code for d in _errors(rep)}
    assert {"CFG-VALUE-001", "CFG-GEOM-001", "CFG-BODY-009"} <= codes


def test_carry_through_surface():
    from flaap.launcher.builder import carry_through_surfaces, surfaces_from_values
    v = {"surface1": ["wing", 0.0, 0.762, 0.0, 2.54, 1.27, 2.54, 0.0, 1.27, 5, 5],
         "body1": ["fuselage", -2.54, 0.0, 0.0, 5.08, 0.762, "ellipsoid", 20000]}
    s = surfaces_from_values(v)
    assert carry_through_surfaces(s, v, log=lambda *a: None) == s                  # default none
    v["body_carry"] = "auto"
    out = carry_through_surfaces(s, v, log=lambda *a: None)
    c = out[-1]
    assert len(out) == 2 and c.name == "wing_carry" and c.carry_of == "wing"
    assert list(c.root_le) == [0.0, 0.0, 0.0] and list(c.tip_le) == [0.0, 0.762, 0.0]
    assert c.root_chord == 2.54 and (c.nchord, c.nspan) == (5, 2)                 # strip 0.356 m -> 2 strips
    assert len(carry_through_surfaces(out, v, log=lambda *a: None)) == 2           # already covered: no second


# ------------------------------------------------------------------------------------------------ box spacing
def test_chord_span_spacing_keys():
    from flaap.launcher.builder import surfaces_from_values
    v = {"surface1": ["w", 0, 0, 0, 1.0, 0, 1, 0, 2.0, 4, 2],
         "chord_spacing1": ["w", 0, 10, 30, 60, 100, "tip", 0, 0.4, 0.6, 0.8, 1.0],
         "span_spacing1": ["w", "cosine"]}
    sf = surfaces_from_values(v)[0]
    g = sf.corner_grid()
    assert g[0, :, 0] == pytest.approx([0, 0.1, 0.3, 0.6, 1.0])
    assert g[-1, :, 0] == pytest.approx([0, 0.8, 1.2, 1.6, 2.0])
    assert g[1, 2, 0] == pytest.approx(0.5 * 0.3 + 0.5 * 1.2) and g[:, 0, 1] == pytest.approx([0, 0.5, 1])
    plain = surfaces_from_values({"surface1": v["surface1"]})[0]
    assert type(plain).__name__ == "Surface"                                       # unchanged without the keys
    _, rep = resolve(parse_text("model aero\nmode steady\nsurface1 w, 0, 0, 0, 1, 0, 1, 0, 1, 4, 2\n"
                                "chord_spacing1 w, 0, 0.5, 1\n"))
    assert "CFG-GEOM-002" in {d.code for d in _errors(rep)}


# ------------------------------------------------------------------------------------------------ GAF meta, modes.txt
def test_gaf_npz_keeps_method(tmp_path):
    from flaap.aero.gaf import GAFTable
    from flaap.aero.gaf_io import load_gaf, save_table_npz
    tab = GAFTable(np.array([0.0, 0.1]), np.zeros((2, 2, 2), complex), None, 0.9, 0.3, ["a", "b"])
    save_table_npz(tmp_path / "g.npz", tab, "zona6")
    assert load_gaf(tmp_path / "g.npz")[0][1]["method"] == "zona6"
    tab.save(str(tmp_path / "old.npz"))                                           # older file: method unknown
    assert load_gaf(tmp_path / "old.npz")[0][1]["method"] is None


def test_modes_txt_header_units_and_scaling(tmp_path):
    from flaap.io.modal_txt import write_modal_txt
    from flaap.structures.modal import ModalModel
    mm = ModalModel(np.zeros((2, 3)), np.ones((2, 6, 1)), np.array([5.0]), np.array([1.0]))
    write_modal_txt(mm, tmp_path / "a.txt", units="in_lbf_s")
    t = (tmp_path / "a.txt").read_text()
    assert "coordinates [in]" in t and "not normalised" in t
    write_modal_txt(mm, tmp_path / "b.txt", normalise=True)
    t = (tmp_path / "b.txt").read_text()
    assert "coordinates [m]" in t and "normalised to max |u| = 1" in t
