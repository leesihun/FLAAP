"""Nastran aero deck: SPLINE3 constraint equations, CAERO2 / PAERO2 slender bodies -> zona6 source-panel bodies, and
the body spline of a stick fuselage (grids on one line).  Analytic displacement fields and the same body given by
bodyN rows are the references (consistency checks; no Nastran run with a CAERO2 is in the repository)."""
from types import SimpleNamespace

import numpy as np
import pytest

from flaap.geometry import build_mesh
from flaap.io.nastran_aero import STOP_CARDS, AeroDeckError, body_keys, deck_spline_modes, read_aero_deck, scaled_surfaces
from flaap.io.results_txt import read_result
from flaap.launcher import parse_text, run_config
from flaap.launcher.builder import body_mode_shapes, body_panels
from test_nastran_aero_spline4 import _card, _cfg, _deck, _write

XS, YS = [0.0, 0.15, 0.3], [0.0, 0.25, 0.5, 0.75, 1.0]


def _gid(i, j):
    return 100 + 10 * j + i


def _spline3(cards_for_box):
    """The plate deck with SPLINE3 cards in place of its SPLINE1."""
    base = [ln for ln in _deck("SPLINE1").splitlines() if not ln.startswith("SPLINE1") and ln != "ENDDATA"]
    eid = 500
    for j in range(4):
        for i in range(2):
            for comp, terms in cards_for_box(i, j):
                eid += 1
                f = [eid, 1000, 1000 + 2 * j + i, comp, *terms[0], "BOTH"]
                for t in terms[1:]:
                    f += [*t, ""]
                base += _card("SPLINE3", *f)
    return "\n".join(base + ["ENDDATA"]) + "\n"


def _translation_terms(i, j):
    """h at the box centre = mean of its 4 corner grids; pitch = (front - rear) / chord."""
    c = [_gid(i, j), _gid(i, j + 1), _gid(i + 1, j), _gid(i + 1, j + 1)]
    k = 0.5 / 0.15
    return [(3, [(g, 3, 0.25) for g in c]), (5, [(c[0], 3, k), (c[1], 3, k), (c[2], 3, -k), (c[3], 3, -k)])]


def _modes(deck, field, ls=1.0):
    """deck_spline_modes of the analytic nodal field(x, y) -> 6 dof (SI lengths)."""
    mesh = build_mesh(scaled_surfaces(deck, ls), "none")
    ids = [_gid(i, j) for j in range(5) for i in range(3)]
    nodes = ls * np.array([[XS[i], YS[j], 0.0] for j in range(5) for i in range(3)])
    sh = np.array([field(*p[:2]) for p in nodes])[:, :, None]
    modal = SimpleNamespace(node_ids=np.array(ids), nodes=nodes, shapes=sh)
    return mesh, deck_spline_modes(mesh, modal, deck, ["m"], ls, {}, lambda *a: None)


@pytest.mark.parametrize("ls", [1.0, 0.001])
def test_spline3_linear_field_exact(tmp_path, ls):
    deck = read_aero_deck(str(_write(tmp_path, "s3.bdf", _spline3(_translation_terms))))
    assert "SPLINE3" not in STOP_CARDS and not deck.unsupported
    assert len(deck.splines) == 8 and all(sorted(s["eqs"]) == [3, 5] and len(s["grids"]) == 4 for s in deck.splines)
    h = lambda x, y: 0.2 * ls + 0.7 * x - 0.4 * y                                          # noqa: E731
    mesh, md = _modes(deck, lambda x, y: [0, 0, h(x, y), -0.4, -0.7, 0], ls)
    for arr, p in ((md.h_c, mesh.colloc), (md.h_f, mesh.force_point)):
        assert np.allclose(arr[:, 0], h(p[:, 0], p[:, 1]), atol=1e-12 * ls)
    assert np.allclose(md.hx_c[:, 0], 0.7)


@pytest.mark.parametrize("ls", [1.0, 0.001])
def test_spline3_rotation_terms_keep_the_units(tmp_path, ls):
    """h = u_z(g) - (x_c - x_g) ry(g) + (y_c - y_g) rx(g), pitch = ry(g): one grid moves the box rigidly."""
    def eq(i, j):
        g, dx, dy = _gid(i, j), 0.075, 0.125
        return [(3, [(g, 3, 1.0), (g, 5, -dx), (g, 4, dy)]), (5, [(g, 5, 1.0)])]
    deck = read_aero_deck(str(_write(tmp_path, "s3r.bdf", _spline3(eq))))
    mesh, md = _modes(deck, lambda x, y: [0, 0, 0.3 * ls - 0.2 * x + 0.5 * y, 0.5, 0.2, 0], ls)
    p = mesh.colloc
    assert np.allclose(md.h_c[:, 0], 0.3 * ls - 0.2 * p[:, 0] + 0.5 * p[:, 1], atol=1e-12 * ls)
    assert np.allclose(md.hx_c[:, 0], -0.2)


def test_spline3_uses_the_grid_output_frame(tmp_path):
    """CD frame with z along basic -z: component 3 of the grid is minus the basic z translation."""
    txt = _spline3(lambda i, j: [(3, [(_gid(i, j), 3, -1.0)])])
    out = []
    for ln in txt.splitlines():
        out.append(ln[:48].ljust(48) + "7".ljust(8) if ln.startswith("GRID") else ln)
    out[-1:] = [*_card("CORD2R", 7, 0, 0.0, 0.0, 0.0, 0.0, 0.0, -1.0, 1.0, 0.0, 0.0), "ENDDATA"]
    deck = read_aero_deck(str(_write(tmp_path, "s3cd.bdf", "\n".join(out) + "\n")))
    _, md = _modes(deck, lambda x, y: [0, 0, 0.6, 0, 0, 0])
    assert np.allclose(md.h_c, 0.6) and np.allclose(md.hx_c, 0.0)


def test_spline3_input_errors(tmp_path):
    bad = _spline3(_translation_terms).replace("ENDDATA", "\n".join(_card(
        "SPLINE3", 900, 1000, 1000, 3, 100, 3, 1.0)) + "\nENDDATA")
    with pytest.raises(AeroDeckError, match="already given"):
        read_aero_deck(str(_write(tmp_path, "dup.bdf", bad)))
    bad = _spline3(lambda i, j: [(6, [(_gid(i, j), 3, 1.0)])])
    assert read_aero_deck(str(_write(tmp_path, "c6.bdf", bad))).unsupported == {"SPLINE3 COMP 6": 8}


# ------------------------------------------------------------------------------------------------ CAERO2
def _body_deck(ar=1.0, lsb=False, spline=True):
    """The plate deck with a tip tank: CAERO2 from x = -0.1, 0.5 long, at the plate tip."""
    L = [ln for ln in _deck("SPLINE1").splitlines() if not ln.startswith("PAERO1") and ln != "ENDDATA"]
    L += _card("PAERO1", 1000, 3000)
    L += _card("AEFACT", 80, 0.0, 0.03, 0.04, 0.03, 0.0)
    L += _card("AEFACT", 81, 0.0, 0.25, 0.5, 0.75, 1.0)
    L += _card("PAERO2", 3001, "ZY", 0.04, ar, 80, "", "", "", 1, 1)
    L += _card("CAERO2", 3000, 3001, 0, "" if lsb else 4, 1, 81 if lsb else "", "", 1, -0.1, 1.0, 0.0, 0.5)
    if spline:
        L += _card("SET1", 51, *[_gid(i, 4) for i in range(3)])
        L += _card("SPLINE2", 71, 3000, 3000, 3003, 51, 0.0, 1.0, 0, 1.0, -1.0)
    return "\n".join(L + ["ENDDATA"]) + "\n"


@pytest.mark.parametrize("lsb", [False, True])
def test_caero2_becomes_a_body(tmp_path, lsb):
    deck = read_aero_deck(str(_write(tmp_path, "b.bdf", _body_deck(lsb=lsb))))
    assert not deck.unsupported
    (b,) = deck.bodies
    assert b["eid"] == 3000 and b["grids"] == [140, 141, 142] and np.allclose(b["nose"], [-0.1, 1.0, 0.0])
    assert np.allclose(b["x"], [0, 0.125, 0.25, 0.375, 0.5]) and np.allclose(b["r"], [0, .03, .04, .03, 0])
    assert [s["type"] for s in deck.splines] == ["SPLINE1"]          # the wing spline only
    k = body_keys(deck, 2.0, start=3)
    assert k["body3"] == ["caero3000", -0.2, 2.0, 0.0, 1.0, 0.08] and k["body_grids3"] == [140, 141, 142]
    bp, _ = body_panels({**k}, "body3", 16, 12, False, 0)
    # cone frustums of the half-width table (0.25, 0.25, ... stations): volume by the prismoid formula
    r, dx = 2.0 * b["r"], 2.0 * np.diff(b["x"])
    cone = float(np.sum(dx / 3.0 * (r[:-1] ** 2 + r[:-1] * r[1:] + r[1:] ** 2)))
    assert bp.volume == pytest.approx(cone * 6.0 * np.sin(np.pi / 6.0), rel=1e-6)          # 12-sided sections


def test_caero2_aspect_ratio_gives_ellipses(tmp_path):
    deck = read_aero_deck(str(_write(tmp_path, "e.bdf", _body_deck(ar=1.5))))
    k = body_keys(deck, 1.0)
    bp, _ = body_panels(k, "body1", 16, 24, False, 0)
    assert k["body_sections1"][0] == "ellipse" and k["body1"][5] == pytest.approx(0.06)
    assert np.ptp(bp.centroid[:, 2]) / np.ptp(bp.centroid[:, 1]) == pytest.approx(1.5, rel=0.02)


def _run(tmp_path, name, text):
    cfg = _write(tmp_path, f"{name}.txt", text)
    run_config(cfg, output_dir=tmp_path / name, verbose=False)
    r = read_result(tmp_path / name / "results.txt")
    assert r["status"] == "ok", r.get("error")
    return r["summary"], read_result(tmp_path / name / "flutter_pk.txt")


def test_caero2_flutter_equals_the_same_body_rows(tmp_path):
    deck = _write(tmp_path, "b.bdf", _body_deck())
    _, a = _run(tmp_path, "deck", _cfg(deck))
    k = body_keys(read_aero_deck(str(deck)), 1.0)
    rows = "".join(f"{n} {', '.join(str(x) for x in val)}\n" for n, val in k.items())
    wing = _write(tmp_path, "w.bdf", _deck("SPLINE1"))
    _, b = _run(tmp_path, "rows", _cfg(wing, extra=rows))
    _, c = _run(tmp_path, "clean", _cfg(wing))
    for key in ("V", "freq", "g"):
        assert np.allclose(np.asarray(a[key], float), np.asarray(b[key], float), rtol=1e-9, atol=1e-11,
                           equal_nan=True), key
    assert not np.allclose(np.asarray(a["g"], float), np.asarray(c["g"], float), rtol=1e-3, equal_nan=True)


def test_caero2_left_out_with_dlm_is_said(tmp_path):
    deck = _write(tmp_path, "b.bdf", _body_deck())
    _run(tmp_path, "dlm", _cfg(deck, extra="aero_method dlm\n"))
    assert "CAERO2 3000 left out" in (tmp_path / "dlm" / "results.txt").read_text(encoding="utf-8")


def test_stop_message_names_the_flaap_keys(tmp_path):
    txt = _deck("SPLINE1").replace("ENDDATA", "\n".join(_card("AEPARM", 5, "THRUST", "N")) + "\nENDDATA")
    deck = _write(tmp_path, "p.bdf", txt)
    cfg = _write(tmp_path, "p.txt", _cfg(deck))
    run_config(cfg, output_dir=tmp_path / "p", verbose=False)
    r = read_result(tmp_path / "p" / "results.txt")
    assert r["status"] != "ok" and "applied_forceN" in r["error"]


# ------------------------------------------------------------------------------------------------ stick fuselage
def test_line_body_shapes_rigid_and_bending():
    """Grids on one line: the 6 rigid motions of the body are exact, a parabolic bending tilts the sections."""
    from flaap.aero.zona6 import body_of_revolution
    bp = body_of_revolution("b", (0, 0.2, 0.1), 2.0, 0.2, 16, 12)
    x = np.linspace(0.1, 1.9, 13)
    nodes = np.column_stack([x, 0 * x + 0.2, 0 * x + 0.1])
    sh = np.zeros((13, 6, 7))
    for m in range(3):
        sh[:, m, m] = 1.0
        th = np.eye(3)[m]
        sh[:, :3, 3 + m], sh[:, 3 + m, 3 + m] = np.cross(th, nodes), 1.0
    sh[:, 2, 6], sh[:, 4, 6] = 0.05 * x ** 2, -0.1 * x
    bm, n, _ = body_mode_shapes(bp, nodes, sh)
    p = bp.centroid
    assert n == 13
    for m in range(3):
        assert np.allclose(bm.d[:, :, m], np.eye(3)[m], atol=1e-12)
        assert np.allclose(bm.d[:, :, 3 + m], np.cross(np.eye(3)[m], p), atol=1e-10)
        assert np.allclose(bm.dx[:, :, 3 + m], np.cross(np.eye(3)[m], [1.0, 0, 0]), atol=1e-9)
    mid = np.abs(p[:, 0] - 1.0) < 0.4
    assert np.allclose(bm.d[mid, 2, 6], 0.05 * p[mid, 0] ** 2, atol=2e-5)
    assert np.allclose(bm.d[mid, 0, 6], -0.1 * p[mid, 0] * (p[mid, 2] - 0.1), atol=2e-5)
