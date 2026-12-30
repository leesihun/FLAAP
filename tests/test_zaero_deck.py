"""ZAERO input deck read by aero_deck (flaap.io.zaero_deck): geometry, box and grid sets, splines, controls, camber,
bodies, trim cards and complete flutter runs.  The references are analytic fields and the same model written with
Nastran cards (consistency checks, not a validation; the comparison with ZAERO results is validation case 17)."""
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from flaap.geometry import build_mesh
from flaap.io.nastran_aero import (AeroDeckError, apply_to_mesh, body_keys, deck_aero_cards, deck_spline_modes,
                                   read_aero_deck, scaled_surfaces, trim_equivalents)
from flaap.io.results_txt import read_result
from flaap.launcher import parse_text, resolve, run_config
from test_nastran_aero_spline4 import _card, _cfg, _deck, _write

ROOT = Path(__file__).resolve().parents[1]
CROP = ROOT / "validation/17_flutter_supersonic_complex_crop/input/zaero/crop.inp"
QUIET = lambda *a: None                                                                    # noqa: E731
WING = (0.0, 0.0, 0.0, 0.3, "", "", "", "", 0.0, 1.0, 0.0, 0.3)
XS, YS = [0.0, 0.15, 0.3], [0.0, 0.25, 0.5, 0.75, 1.0]
IDS = [100 + 10 * j + i for j in range(5) for i in range(3)]


def _z(*cards, aeroz=(0, "YES", "NO", "KG", "M", 0.3, 1.0, 0.3)):
    out = _card("AEROZ", *aeroz)
    for c in cards:
        out += _card(*c)
    return "\n".join(out + ["ENDDATA"]) + "\n"


def _c7(wid=1000, label="WING", ac="", ns=5, nc=3, lspan="", foil="", geo=WING, lr="", lt="", att=""):
    g = list(geo)
    g[4], g[5], g[12:] = lr, att, []
    return ("CAERO7", wid, label, ac, ns, nc, lspan, "", foil, *g, lt)


def _read(tmp_path, *cards, **kw):
    return read_aero_deck(str(_write(tmp_path, "z.inp", _z(*cards, **kw))))


def _mesh(deck, ls=1.0):
    mesh = build_mesh(scaled_surfaces(deck, ls), "none")
    apply_to_mesh(deck, mesh, ls, QUIET)
    return mesh


def _modes(deck, mesh, field):
    nodes = np.array([[x, y, 0.0] for y in YS for x in XS])
    sh = np.array([field(x, y) for x, y, _ in nodes])[:, :, None]
    modal = SimpleNamespace(node_ids=np.array(IDS), nodes=nodes, shapes=sh)
    return deck_spline_modes(mesh, modal, deck, ["m"], 1.0, {}, QUIET)


def _run(tmp_path, name, structure, aero, extra=""):
    out = tmp_path / f"out_{name}"
    text = _cfg(structure, extra=extra).replace(f"aero_deck {structure.as_posix()}", f"aero_deck {aero.as_posix()}")
    run_config(_write(tmp_path, f"config_{name}.txt", text), output_dir=out, verbose=False)
    r = read_result(out / "results.txt")
    assert r["status"] == "ok", r.get("error")
    return np.load(out / "gaf_table.npz")["Q"], r["summary"]


SPLINE = [("PANLST1", 60, 1000, 1000, 1007), ("SET1", 50, *[g for g in IDS if g >= 110]), ("SPLINE1", 70, "", "", 60, 50)]


# ------------------------------------------------------------------------------------------------ geometry
def test_caero7_is_the_caero1_panel(tmp_path):
    """Swept tapered panel, NSPAN / NCHORD division counts and percent lists against CAERO1 and its fraction lists."""
    geo = (0.1, 0.2, 0.0, 1.0, "", "", "", "", 0.8, 2.2, 0.3, 0.4)
    z = _read(tmp_path, _c7(ns=4, nc=3, lspan=11, lr=12, geo=geo),
              ("AEFACT", 11, 0.0, 20.0, 70.0, 100.0), ("AEFACT", 12, 0.0, 35.0, 100.0))
    nas = _card("AERO", 0, "", 0.3, 1.225) + _card("PAERO1", 1) \
        + _card("CAERO1", 1000, 1, 0, "", "", 11, 12, 1, 0.1, 0.2, 0.0, 1.0, 0.8, 2.2, 0.3, 0.4) \
        + _card("AEFACT", 11, 0.0, 0.2, 0.7, 1.0) + _card("AEFACT", 12, 0.0, 0.35, 1.0) + ["ENDDATA"]
    n = read_aero_deck(str(_write(tmp_path, "n.bdf", "\n".join(nas) + "\n")))
    mz, mn = _mesh(z), _mesh(n)
    assert mz.n == mn.n == 6
    np.testing.assert_allclose(mz.corners, mn.corners, atol=1e-12)
    assert z.box_index == n.box_index and z.symmetry == "symmetric" and z.zaero and not n.zaero


def test_two_chord_lists(tmp_path):
    d = _read(tmp_path, _c7(ns=3, nc=3, lr=12, lt=13), ("AEFACT", 12, 0.0, 20.0, 100.0), ("AEFACT", 13, 0.0, 60.0, 100.0))
    x = _mesh(d).corners[..., 0].reshape(2, 2, 4)                      # span strip, chord box, corner
    inner = np.unique(np.round(x[:, 0], 6))
    np.testing.assert_allclose(inner, [0.0, 0.06, 0.12, 0.18], atol=1e-9)   # 20 %, 40 % (middle) and 60 % of 0.3


def test_acoord_theta_is_a_dihedral_rotation(tmp_path):
    d = _read(tmp_path, ("ACOORD", 5, 1.0, 0.2, 0.1, 0.0, 30.0), _c7(ac=5))
    s, = d.surfaces
    np.testing.assert_allclose(s.root_le, [1.0, 0.2, 0.1], atol=1e-12)
    np.testing.assert_allclose(s.tip_le, [1.0, 0.2 + np.cos(np.pi / 6), 0.1 + 0.5], atol=1e-12)


def test_delta_is_reported_not_applied(tmp_path):
    d = _read(tmp_path, ("ACOORD", 5, 0.0, 0.0, 0.0, 3.0, 0.0), _c7(ac=5))
    assert any("DELTA 3" in n for n in d.notes) and d.static_only
    assert not d.unsupported                                           # flutter runs; a static route stops
    from flaap.io.nastran_aero import _instead
    assert "PAFOIL7 mean line" in _instead(next(iter(d.static_only)))


def test_incidence_as_a_straight_mean_line(tmp_path):
    """The way out that the DELTA message names: 3 deg nose up on every box."""
    z = -100.0 * np.tan(np.radians(3.0))
    d = _read(tmp_path, _c7(foil=8), ("PAFOIL7", 8, 21, 22, 23, 0.0, 22, 23, 0.0), ("AEFACT", 21, 0.0, 50.0, 100.0),
              ("AEFACT", 22, 0.0, 0.0, 0.0), ("AEFACT", 23, 0.0, round(z / 2, 4), round(z, 4)))
    np.testing.assert_allclose(_mesh(d).jig_slope, np.tan(np.radians(3.0)), atol=1e-5)


# ------------------------------------------------------------------------------------------------ sets and splines
def test_panel_lists_and_grid_sets(tmp_path):
    base = [_c7(), ("SET1", 1, 110, 111), ("SET1", 2, 120, "THRU", 122), ("SETADD", 3, 1, 2)]
    a = _read(tmp_path, *base, ("PANLST1", 60, 1000, 1002, 1005), ("SPLINE1", 70, "", "", 60, 3))
    s, = a.splines
    assert sorted(s["boxes"]) == [2, 3, 4, 5] and s["grids"] == [110, 111, 120, 121, 122]
    # opposite corners of a patch that is one box wide: strips 0..3, second chord box only
    b = _read(tmp_path, *base, ("PANLST1", 60, 1000, 1001, 1007), ("SPLINE3", 70, "", "", 60, 1))
    assert sorted(b.splines[0]["boxes"]) == [1, 3, 5, 7] and b.splines[0]["method"] == "tps"
    c = _read(tmp_path, *base, ("PANLST2", 60, 1000, 1000, "THRU", 1002, 1007), ("SPLINE1", 70, "", "", 60, 1))
    assert sorted(c.splines[0]["boxes"]) == [0, 1, 2, 7]
    d = _read(tmp_path, *base, ("PANLST3", 60, "WING"), ("SPLINE1", 70, "", "", 60, 1))
    assert sorted(d.splines[0]["boxes"]) == list(range(8))
    with pytest.raises(AeroDeckError, match="1009"):
        _read(tmp_path, *base, ("PANLST2", 60, 1000, 1009), ("SPLINE1", 70, "", "", 60, 1))
    with pytest.raises(AeroDeckError, match="PANLST"):
        _read(tmp_path, *base, ("SPLINE1", 70, "", "", 99, 1))


@pytest.mark.parametrize("card", ["SPLINE1", "SPLINE3"])
def test_surface_splines_linear_field(tmp_path, card):
    d = _read(tmp_path, _c7(), SPLINE[0], ("SET1", 50, *IDS), (card, 70, "", "", 60, 50))
    mesh = _mesh(d)
    am = _modes(d, mesh, lambda x, y: [0, 0, 0.2 + 0.7 * x - 0.4 * y, 0, 0, 0])
    np.testing.assert_allclose(am.h_c[:, 0], 0.2 + 0.7 * mesh.colloc[:, 0] - 0.4 * mesh.colloc[:, 1], atol=1e-8)
    np.testing.assert_allclose(am.hx_c[:, 0], 0.7, atol=1e-8)


def test_beam_spline_without_cp_follows_its_grids(tmp_path):
    """Grids on the mid chord line: bending h(y) with its slope and a linear twist reach the boxes."""
    mid = [101 + 10 * j for j in range(5)]
    d = _read(tmp_path, _c7(), SPLINE[0], ("SET1", 50, *mid), ("SPLINE2", 70, "", 60, 50))
    mesh = _mesh(d)
    tw = 0.3                                                           # r_y = tw y (nose up): h = -(x - 0.15) r_y
    am = _modes(d, mesh, lambda x, y: [0, 0, 0.5 * y - (x - 0.15) * tw * y, 0.5, tw * y, 0])
    x, y = mesh.colloc[:, 0], mesh.colloc[:, 1]
    np.testing.assert_allclose(am.h_c[:, 0], 0.5 * y - (x - 0.15) * tw * y, atol=1e-6)
    np.testing.assert_allclose(am.hx_c[:, 0], -tw * y, atol=1e-6)


def test_attach_and_spline0(tmp_path):
    d = _read(tmp_path, _c7(), ("PANLST1", 60, 1000, 1000, 1003), ("PANLST1", 61, 1000, 1004, 1007),
              ("ATTACH", 70, "", 60, 111), ("SPLINE0", 71, "", "", 61))
    assert [s["kind"] for s in d.splines] == ["rigid", "rest"]
    mesh = _mesh(d)
    am = _modes(d, mesh, lambda x, y: [0, 0, 0.1, 0.2, 0.3, 0])        # the same motion at every grid
    b = np.arange(4)
    x, y = mesh.colloc[b, 0] - 0.15, mesh.colloc[b, 1] - 0.25          # arm from grid 111
    np.testing.assert_allclose(am.h_c[b, 0], 0.1 + 0.2 * y - 0.3 * x, atol=1e-10)
    np.testing.assert_allclose(am.hx_c[b, 0], -0.3, atol=1e-10)
    assert np.all(am.h_c[4:] == 0.0) and np.all(am.hx_c[4:] == 0.0)


# ------------------------------------------------------------------------------------------------ controls, camber
def test_controls_and_combined_control(tmp_path):
    hinge = [("CORD2R", 9, 0, 0.15, 0.0, 0.0, 0.15, 0.0, 1.0, 1.0, 0.0, 0.0)]
    d = _read(tmp_path, _c7(), *hinge, ("PANLST2", 61, 1000, 1005, 1007), ("PANLST2", 62, 1000, 1001, 1003),
              ("AESURFZ", "AILO", "SYM", 9, 61), ("AESURFZ", "AILI", "SYM", 9, 62),
              ("AESLINK", "MIX", "SYM", "", "", "", "", "", "", 1.0, "AILO", -0.5, "AILI"))
    mesh = _mesh(d)
    on = {k: sorted(np.where(np.isfinite(v))[0]) for k, v in mesh.control.items()}
    assert on == {"ailo": [5, 7], "aili": [1, 3], "mix": [1, 3, 5, 7]}
    g = mesh.control_gain
    np.testing.assert_allclose(g["mix"][[5, 7]], g["ailo"][[5, 7]])
    np.testing.assert_allclose(g["mix"][[1, 3]], -0.5 * g["aili"][[1, 3]])


def test_parabolic_camber_becomes_the_incidence(tmp_path):
    x = [0.0, 20.0, 40.0, 60.0, 80.0, 100.0]
    z = [4 * 2.0 * a / 100 * (1 - a / 100) for a in x]                 # 2 % camber, in percent of the chord
    d = _read(tmp_path, _c7(foil=8), ("PAFOIL7", 8, 21, 22, 23, 0.0, 22, 23, 0.0), ("AEFACT", 21, *x),
              ("AEFACT", 22, *[0.0] * 6), ("AEFACT", 23, *z))
    mesh = _mesh(d)
    xc = mesh.colloc[:, 0] / 0.3
    np.testing.assert_allclose(mesh.jig_slope, -0.08 * (1 - 2 * xc), atol=1e-4)     # the camber table has 4 decimals


# ------------------------------------------------------------------------------------------------ bodies
def _body(*stations, nrad=5, y=0.0, bid=3000):
    seg = ["SEGMESH", 300, len(stations), nrad, "", "", "", "", ""]
    for s in stations:
        seg += [*s, *[""] * (8 - len(s))]
    while seg[-1] == "":
        seg.pop()
    return [("ACOORD", 20, -0.5, y, 0.0, 0.0, 0.0), ("BODY7", bid, "TANK", "", 20, 1, 300), tuple(seg)]


def test_body7_sections(tmp_path):
    d = _read(tmp_path, _c7(), *_body((1, 0.0, 0.0, 0.0), (1, 0.4, 0.0, 0.1), (1, 1.2, 0.0, 0.05)),
              ("PANLST3", 61, "TANK"), ("ATTACH", 71, "", 61, 111))
    b, = d.bodies
    kind, table = b["sections"]
    assert kind == "circle" and b["grids"] == [111]
    np.testing.assert_allclose(table, [[0, 0], [0.4, 0.1], [1.2, 0.05]])
    keys = body_keys(d, 0.0254)
    row = keys["body1"]
    row = [t.strip() for t in row.split(",")] if isinstance(row, str) else list(row)
    assert float(row[1]) == pytest.approx(-0.5 * 0.0254) and float(row[4]) == pytest.approx(1.2 * 0.0254)
    e = _read(tmp_path, _c7(), *_body((2, 0.0, 0.0, 0.05, 0.03), (2, 1.0, 0.0, 0.10, 0.04)))
    kind, table = e.bodies[0]["sections"]
    assert kind == "ellipse"
    np.testing.assert_allclose(table[:, 3:5], [[0.05, 0.03], [0.10, 0.04]])
    with pytest.raises(AeroDeckError, match="increase"):
        _read(tmp_path, _c7(), *_body((1, 0.0, 0.0, 0.0), (1, 0.4, 0.0, 0.1), (1, 0.2, 0.0, 0.05)))


def test_body_at_rest(tmp_path):
    d = _read(tmp_path, _c7(), *_body((1, 0.0, 0.0, 0.02), (1, 1.0, 0.0, 0.02)), ("PANLST3", 61, "TANK"),
              ("SPLINE0", 71, "", "", 61))
    assert d.bodies[0]["rest"]
    v = body_keys(d, 1.0)["body_grids1"]
    assert "none" in str(v)


def test_left_panels(tmp_path):
    left = _c7(2000, "LEFT", geo=(0.0, 0.0, 0.0, 0.3, "", "", "", "", 0.0, -1.0, 0.0, 0.3))
    h2f = _read(tmp_path, _c7(), left, aeroz=(0, "H2F", "NO", "KG", "M", 0.3, 1.0, 0.3))
    assert len(h2f.surfaces) == 1 and h2f.symmetry == "symmetric" and any("2000" in n for n in h2f.notes)
    full = _read(tmp_path, _c7(), left, aeroz=(0, "NO", "NO", "KG", "M", 0.3, 1.0, 0.3))
    assert len(full.surfaces) == 2 and full.symmetry == "none"
    with pytest.raises(AeroDeckError, match="y < 0"):
        _read(tmp_path, _c7(), left)


# ------------------------------------------------------------------------------------------------ trim cards
def test_trim_cards(tmp_path):
    d = _read(tmp_path, _c7(), ("MKAEROZ", 10, 0.5), ("CORD2R", 9, 0, 0.15, 0.0, 0.0, 0.15, 0.0, 1.0, 1.0, 0.0, 0.0),
              ("PANLST2", 61, 1000, 1001, 1003), ("AESURFZ", "ELEV", "SYM", 9, 61),
              ("TRIMVAR", 1, "ALPHA"), ("TRIMVAR", 2, "ELEV"), ("TRIMVAR", 3, "QRATE"),
              ("TRIM", 100, 10, 1000.0, *[""] * 7, 50.0, *[""] * 5, "G", "NONE", "NONE", 1.0,
               "NONE", 0.0, "NONE", "", 1, "FREE", 2, "FREE", 3, 0.0))
    t, = trim_equivalents(d)
    assert t["trim"] == 100 and t["keys"]["mach"] == 0.5 and t["keys"]["q_pa"] == 1000.0
    assert t["keys"]["nz"] == 1.0 and t["keys"]["pitch_accel"] == 0.0
    assert t["keys"]["trim_free"] == "alpha, elev" and t["keys"]["trim_fixed"] == "pitch_rate 0" and not t["unmapped"]


def test_trim_values(tmp_path):
    """ALPHA in degrees, QRATE = q c / 2V; BETA belongs to the antisymmetric half of this half model."""
    d = _read(tmp_path, _c7(), ("MKAEROZ", 10, 0.5),
              ("TRIMVAR", 1, "ALPHA"), ("TRIMVAR", 2, "BETA"), ("TRIMVAR", 3, "QRATE"),
              ("TRIM", 100, 10, 1000.0, *[""] * 7, 50.0, *[""] * 5, "G", "NONE", "NONE", "FREE",
               "NONE", "FREE", "NONE", "", 1, 2.5, 2, 1.0, 3, 0.002))
    t, = trim_equivalents(d, velocity=100.0)
    alpha, rate = t["keys"]["trim_fixed"].split(", ")
    assert alpha == "alpha 2.5"
    assert float(rate.split()[1]) == pytest.approx(np.degrees(0.002 * 2 * 100.0 / d.refs["refc"]), rel=1e-6)
    assert not t["unmapped"] and t["away"] == ["BETA = 1"] and any("BETA = 1" in n for n in t["notes"])
    t, = trim_equivalents(d)
    assert t["keys"]["trim_fixed"] == "alpha 2.5" and any("2V / REFC" in u for u in t["unmapped"])


LATERAL = [("CORD2R", 9, 0, 0.15, 0.0, 0.0, 0.15, 0.0, 1.0, 1.0, 0.0, 0.0), ("PANLST2", 61, 1000, 1001, 1003),
           ("PANLST2", 62, 1000, 1006, 1006), ("MKAEROZ", 10, 0.5),
           *((("TRIMVAR", i, n) for i, n in enumerate(("ALPHA", "BETA", "PRATE", "RRATE", "ELEV", "AIL", "THKCAM"), 1)))]


def _lateral(tmp_path, aeroz, ail="ANTISYM"):
    """All six rigid equations: NY free, NZ 2 g, PDOT 0.5 (TRUE: rad/s^2), QDOT 0, RDOT free."""
    return _read(tmp_path, _c7(), *LATERAL, ("AESURFZ", "ELEV", "SYM", 9, 61), ("AESURFZ", "AIL", ail, 9, 62),
                 ("TRIM", 100, 10, 1000.0, *[""] * 7, 50.0, *[""] * 5, "TRUE", "NONE", "FREE", 2.0,
                  0.5, 0.0, "FREE", "", 1, "FREE", 2, 1.5, 3, 0.01, 4, 0.02, 5, "FREE", 6, 3.0, 7, 0.0), aeroz=aeroz)


def test_trim_values_of_a_full_model(tmp_path):
    """BETA and the controls keep their sign, PRATE and RRATE change it (ZAERO 9.2 Applications Manual, chapter 4)."""
    d = _lateral(tmp_path, (0, "NO", "NO", "KG", "M", 0.3, 2.0, 0.3))
    t, = trim_equivalents(d, velocity=100.0)
    fixed = {k: float(x) for k, x in (p.split() for p in t["keys"]["trim_fixed"].split(", "))}
    assert fixed["beta"] == 1.5 and fixed["ail"] == 3.0
    assert fixed["roll_rate"] == pytest.approx(-np.degrees(0.01 * 200.0 / 2.0), rel=1e-6)
    assert fixed["yaw_rate"] == pytest.approx(-np.degrees(0.02 * 200.0 / 2.0), rel=1e-6)
    assert t["keys"]["trim_free"].split(", ") == ["ny", "yaw_accel", "alpha", "elev"]
    assert t["keys"]["nz"] == pytest.approx(2.0 / 9.80665) and t["keys"]["pitch_accel"] == 0.0     # TRUE: m/s^2
    assert t["keys"]["roll_accel"] == pytest.approx(-np.degrees(0.5)) and any("PDOT" in n for n in t["notes"])
    assert t["camber"] == 0.0 and not t["away"] and not t["unmapped"]


def test_trim_values_of_a_half_model(tmp_path):
    """Each half takes the variables of its own symmetry; a control that moves on one side only needs a full model."""
    half = (0, "YES", "NO", "KG", "M", 0.3, 2.0, 0.3)
    d = _lateral(tmp_path, half)
    t, = trim_equivalents(d, velocity=100.0)
    assert t["keys"]["trim_free"] == "alpha, elev" and t["keys"]["trim_fixed"] == "" and "roll_accel" not in t["keys"]
    assert {x.split()[0] for x in t["away"]} == {"NY", "PDOT", "RDOT", "BETA", "PRATE", "RRATE", "AIL"}
    d.symmetry = "antisymmetric"
    t, = trim_equivalents(d, velocity=100.0)
    assert {p.split()[0] for p in t["keys"]["trim_fixed"].split(", ")} == {"beta", "roll_rate", "yaw_rate", "ail"}
    assert {x.split()[0] for x in t["away"]} == {"NZ", "ALPHA", "ELEV"}
    t, = trim_equivalents(_lateral(tmp_path, half, ail="ASYM"), velocity=100.0)
    assert any(u.startswith("AIL") and "one side only" in u for u in t["unmapped"])


# ------------------------------------------------------------------------------------------------ complete runs
def _structure(tmp_path, name="plate.bdf", side=1):
    """The plate of the SPLINE1 test deck without its aero cards; side -1: modelled on the left side."""
    out, skip = [], False
    for ln in _deck("SPLINE1").splitlines():
        if ln[:1] != " ":
            skip = ln.startswith(("AERO", "PAERO", "CAERO", "SPLINE", "SET1"))
        if skip:
            continue
        if side < 0 and ln.startswith("GRID"):
            f = [ln[k:k + 8].strip() for k in range(0, len(ln), 8)]
            out += _card("GRID", int(f[1]), "", float(f[3]), -float(f[4]), float(f[5]))
        else:
            out.append(ln)
    return _write(tmp_path, name, "\n".join(out) + "\n")


@pytest.fixture(scope="module")
def nastran_run(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("nas")
    aero = "\n".join(_card("AERO", 0, "", 0.3, 1.225))
    text = _deck("SPLINE1")
    assert aero in text
    deck = _write(tmp, "nas.bdf", text.replace(aero, "\n".join(_card("AERO", 0, "", 0.3, 1.225, 1))))   # SYMXZ 1
    return _run(tmp, "nas", deck, deck)


def test_flutter_run_equals_the_nastran_cards(tmp_path, nastran_run):
    z = _write(tmp_path, "wing.inp", _z(_c7(), *SPLINE))
    Q, res = _run(tmp_path, "z", _structure(tmp_path), z)
    np.testing.assert_allclose(Q, nastran_run[0], atol=1e-9 * np.abs(nastran_run[0]).max())
    assert res["V_divergence"] == pytest.approx(nastran_run[1]["V_divergence"], rel=1e-9)


def test_flip_structure_on_the_left(tmp_path, nastran_run):
    z = _write(tmp_path, "wing.inp", _z(_c7(), *SPLINE, aeroz=(0, "YES", "YES", "KG", "M", 0.3, 1.0, 0.3)))
    Q, res = _run(tmp_path, "flip", _structure(tmp_path, side=-1), z)
    np.testing.assert_allclose(np.abs(Q), np.abs(nastran_run[0]), atol=1e-6 * np.abs(nastran_run[0]).max())
    assert res["V_divergence"] == pytest.approx(nastran_run[1]["V_divergence"], rel=1e-6)


def test_symmetry_key_with_a_half_model(tmp_path, nastran_run):
    """AEROZ XZSYM YES: the config may choose antisymmetric motion; the preflight does not call the key unused."""
    z = _write(tmp_path, "wing.inp", _z(_c7(), *SPLINE))
    Q, _ = _run(tmp_path, "anti", _structure(tmp_path), z, extra="symmetry antisymmetric\n")
    assert np.abs(Q - nastran_run[0]).max() > 1e-2 * np.abs(nastran_run[0]).max()
    text = _cfg(tmp_path / "plate.bdf", extra="symmetry antisymmetric\n").replace("plate.bdf\nnmodes", "wing.inp\nnmodes")
    assert deck_aero_cards(str(z))["zaero"]
    codes = [d.code for d in resolve(parse_text(text))[1].diagnostics]
    assert "CFG-CONFLICT-002" not in codes
    nas = _write(tmp_path, "nas.bdf", _deck("SPLINE1"))
    codes = [d.code for d in resolve(parse_text(_cfg(nas, extra="symmetry antisymmetric\n")))[1].diagnostics]
    assert "CFG-CONFLICT-002" in codes


def test_symmetry_key_with_a_nastran_half_model(tmp_path, nastran_run):
    """SYMXZ not 0 says that the deck is a half model; the config chooses the motion, as for a ZAERO deck."""
    aero = "\n".join(_card("AERO", 0, "", 0.3, 1.225))
    deck = _write(tmp_path, "nas.bdf",
                  _deck("SPLINE1").replace(aero, "\n".join(_card("AERO", 0, "", 0.3, 1.225, 1))))
    codes = [d.code for d in resolve(parse_text(_cfg(deck, extra="symmetry antisymmetric\n")))[1].diagnostics]
    assert "CFG-CONFLICT-002" not in codes
    Q, _ = _run(tmp_path, "anti", deck, deck, extra="symmetry antisymmetric\n")
    z = _write(tmp_path, "wing.inp", _z(_c7(), *SPLINE))
    Qz, _ = _run(tmp_path, "zanti", _structure(tmp_path), z, extra="symmetry antisymmetric\n")
    np.testing.assert_allclose(Q, Qz, atol=1e-9 * np.abs(Qz).max())
    assert np.abs(Q - nastran_run[0]).max() > 1e-2 * np.abs(Q).max()


# ------------------------------------------------------------------------------------------------ section thickness
X11 = [float(q) for q in np.linspace(0.0, 100.0, 11)]


def _parabola(tmax):
    """Half thickness (percent of the chord) of a parabolic section of total thickness ``tmax`` (chords)."""
    return [round(200.0 * tmax * q / 100 * (1 - q / 100), 5) for q in X11]


def _foil(tmp_path, root=0.06, tip=0.06, ns=5, nc=5, geo=WING, itax=21, extra=(), **kw):
    return _read(tmp_path, _c7(foil=8, ns=ns, nc=nc, geo=geo, **kw), ("PAFOIL7", 8, itax, 22, 24, 0.0, 23, 24, 0.0),
                 ("AEFACT", 21, *X11), ("AEFACT", 22, *_parabola(root)), ("AEFACT", 23, *_parabola(tip)),
                 ("AEFACT", 24, *[0.0] * 11), *extra)


def _thick(mesh, deck=None, **keys):
    from flaap.launcher.builder import section_thickness_mesh
    return section_thickness_mesh(mesh, {"aero_method": "zona7", **keys}, None, QUIET, deck)


def test_pafoil7_half_thickness(tmp_path):
    """The parabolic half-thickness table is the biconvex section of the same thickness, box by box."""
    d = _foil(tmp_path)
    (root, tip), = d.sections.values()
    x = np.linspace(0.0, 1.0, 41)
    np.testing.assert_allclose(root.thickness(x), 4 * 0.06 * x * (1 - x), atol=1e-6)          # total, not half
    np.testing.assert_allclose(tip.thickness.slope(x), 0.12 * (1 - 2 * x), atol=1e-5)
    assert any("thickness_section deck" in n for n in d.notes)
    a, b = _thick(_mesh(d), d, thickness_section="deck"), _thick(_mesh(d), thickness_section="biconvex, 0.06")
    np.testing.assert_allclose(a.thickness_slope, b.thickness_slope, atol=1e-5)
    assert np.abs(a.thickness_slope).max() > 0.05


def test_pafoil7_linear_table(tmp_path):
    d = _foil(tmp_path, itax=-21)
    (root, _), = d.sections.values()
    assert float(root.thickness(0.05)) == pytest.approx(0.5 * 4 * 0.06 * 0.1 * 0.9, abs=1e-6)
    assert float(root.thickness.slope(0.05)) == pytest.approx(0.12 * 0.9, abs=1e-5)


def test_pafoil7_round_leading_edge(tmp_path):
    """NACA 0012 by its table and leading-edge radius (1.1019 t^2): the section keeps the square-root nose."""
    x = np.array([0.0, 1.25, 2.5, 5.0, 10.0, 20.0, 30.0, 40.0, 60.0, 80.0, 100.0]) / 100
    half = lambda q: 0.6 * (0.2969 * np.sqrt(q) - 0.126 * q - 0.3516 * q**2 + 0.2843 * q**3 - 0.1015 * q**4)  # noqa: E731
    cards = [("PAFOIL7", 8, 21, 22, 24, 0.015867, 22, 24, 0.015867), ("AEFACT", 21, *[float(100 * q) for q in x]),
             ("AEFACT", 22, *[round(float(100 * half(q)), 4) for q in x]), ("AEFACT", 24, *[0.0] * 11)]
    d = _read(tmp_path, _c7(foil=8), *cards)
    (root, _), = d.sections.values()
    q = np.array([0.002, 0.006, 0.03, 0.15, 0.5, 0.9])
    np.testing.assert_allclose(root.thickness(q), 2 * half(q), atol=4e-4)
    assert not any("does not fit" in n for n in d.notes)
    bad = _read(tmp_path, _c7(foil=8), ("PAFOIL7", 8, 21, 22, 24, 0.5, 22, 24, 0.5), *cards[1:])
    assert any("does not fit" in n for n in bad.notes)
    with pytest.raises(AeroDeckError, match="negative"):
        _read(tmp_path, _c7(foil=8), *cards[:2], ("AEFACT", 22, 0.0, *[-1.0] * 10), cards[3])


def test_pafoil7_varies_along_the_span(tmp_path):
    """Root 8 %, tip 4 %: linear between them, also on a tapered swept panel."""
    geo = (0.0, 0.0, 0.0, 0.4, "", "", "", "", 0.3, 1.0, 0.0, 0.2)
    d = _foil(tmp_path, 0.08, 0.04, geo=geo)
    a = _thick(_mesh(d), d, thickness_section="deck")
    b = _thick(_mesh(d), thickness_section1=[s.name for s in d.surfaces][:1] + ["biconvex", "0.08", "tip", "biconvex", "0.04"])
    np.testing.assert_allclose(a.thickness_slope, b.thickness_slope, atol=1e-5)
    assert np.ptp(a.thickness_slope.reshape(4, 4)[:, 0]) > 0.02


def test_pafoil7_camber_side(tmp_path):
    """The camber of the sections points to the same side as the incidence the panel methods take from the card, on
    the right wing, the left wing and a panel with dihedral."""
    from flaap.aero.sections import panel_field
    camb = [round(2.0 * 4 * q / 100 * (1 - q / 100), 5) for q in X11]
    foil = [("PAFOIL7", 8, 21, 22, 24, 0.0, 22, 24, 0.0), ("AEFACT", 21, *X11), ("AEFACT", 22, *_parabola(0.06)),
            ("AEFACT", 24, *camb)]
    left = (0.0, 0.0, 0.0, 0.3, "", "", "", "", 0.0, -1.0, 0.0, 0.3)
    d = _read(tmp_path, _c7(foil=8), _c7(2000, "LEFT", foil=8, geo=left), ("ACOORD", 5, 1.0, 0.2, 0.1, 0.0, 30.0),
              _c7(3000, "TAIL", foil=8, ac=5), *foil, aeroz=(0, "NO", "NO", "KG", "M", 0.3, 1.0, 0.3))
    mesh = _mesh(d)
    assert len(mesh.surfaces) == 3
    for s, c in zip(mesh.surfaces, d.caero):
        on = np.arange(c["first"], c["first"] + c["nbox"])
        assert (mesh.normal[on] @ [0.0, 0.0, 1.0] * mesh.jig_slope[on] * (mesh.colloc[on, 0] < s.root_le[0] + 0.1)
                <= 1e-12).all()                                      # nose part climbs: dz/dx > 0 = nose-down incidence
        assert float(panel_field(s, d.sections).camber(0.5, 0.3)) == pytest.approx(0.02, abs=1e-5)


def test_deck_word_needs_sections(tmp_path):
    """The preflight stops the word deck when no CAERO7 card names a PAFOIL7 card."""
    struct = _structure(tmp_path)
    plain = _write(tmp_path, "plain.inp", _z(_c7(), *SPLINE))
    base = _cfg(struct).replace(f"aero_deck {struct.as_posix()}", f"aero_deck {plain.as_posix()}")
    codes = lambda text: {d.code for d in resolve(parse_text(text))[1].diagnostics}              # noqa: E731
    sup = base.replace("mach 0.0", "mach 2.0") + "aero_method zona7\n"
    assert "CFG-THICK-008" in codes(sup + "thickness_section deck\n")
    assert "CFG-THICK-008" not in codes(sup + "thickness_section naca0004\n")
    tsd = base.replace("mach 0.0", "mach 0.8") + "aero_method dlm\ntsd_increment wing_1000\n"
    assert "CFG-TSD-008" in codes(tsd + "tsd_sections deck\n")
    foil = [("PAFOIL7", 8, 21, 22, 24, 0.0, 22, 24, 0.0), ("AEFACT", 21, *X11), ("AEFACT", 22, *_parabola(0.06)),
            ("AEFACT", 24, *[0.0] * 11)]
    thick = _write(tmp_path, "thick.inp", _z(_c7(foil=8), *foil, *SPLINE))
    for text in (sup + "thickness_section deck\n", tsd + "tsd_sections deck\n"):
        rep = resolve(parse_text(text.replace("plain.inp", "thick.inp")))[1]
        assert not rep.has_errors(), [d.message for d in rep.diagnostics]


def test_runs_with_the_sections_of_the_deck(tmp_path):
    """zona7 and the TSD increment: the word deck gives the GAFs of the same section given by its name."""
    foil = [("PAFOIL7", 8, 21, 22, 24, 0.0, 22, 24, 0.0), ("AEFACT", 21, *X11), ("AEFACT", 22, *_parabola(0.06)),
            ("AEFACT", 24, *[0.0] * 11)]
    z, struct = _write(tmp_path, "thick.inp", _z(_c7(foil=8), *foil, *SPLINE)), _structure(tmp_path)

    def run(name, mach, extra):
        out = tmp_path / name
        text = _cfg(struct, extra=extra).replace(f"aero_deck {struct.as_posix()}", f"aero_deck {z.as_posix()}")
        run_config(_write(tmp_path, f"config_{name}.txt", text.replace("mach 0.0", f"mach {mach}")),
                   output_dir=out, verbose=False)
        r = read_result(out / "results.txt")
        assert r["status"] == "ok", r.get("error")
        return np.load(out / "gaf_table.npz")["Q"]
    z7 = [run(f"z7{i}", 2.0, "aero_method zona7\n" + x) for i, x in
          enumerate(("thickness_section deck\n", "thickness_section biconvex, 0.06\n", ""))]
    np.testing.assert_allclose(z7[0], z7[1], atol=1e-4 * np.abs(z7[1]).max())
    assert np.abs(z7[0] - z7[2]).max() > 1e-2 * np.abs(z7[2]).max()
    grid = "aero_method dlm\ntsd_increment wing_1000\ntsd_nx 12\ntsd_ny 6\ntsd_nz 12\n"
    t = [run(f"t{i}", 0.8, grid + x) for i, x in
         enumerate(("tsd_sections deck\n", "tsd_thickness biconvex6\n", "tsd_thickness biconvex2\n"))]
    # a table takes the mean slope over each grid cell, a name the slope at the point: 0.3 % on this coarse grid
    np.testing.assert_allclose(t[0], t[1], atol=5e-3 * np.abs(t[1]).max())
    assert np.abs(t[0] - t[2]).max() > 1e-2 * np.abs(t[2]).max()


# ------------------------------------------------------------------------------------------------ a real ZAERO deck
@pytest.mark.skipif(not CROP.is_file(), reason="validation case 17 is not in this tree")
def test_crop_deck():
    """The cropped delta wing of validation case 17 as its ZAERO input file."""
    d = read_aero_deck(str(CROP))
    assert not d.unsupported and d.symmetry == "symmetric" and len(d.surfaces) == 1
    s, = d.splines
    assert len(s["boxes"]) == 25 and len(s["grids"]) == 16
    assert len(d.bodies) == 1 and d.bodies[0]["rest"] and d.bodies[0]["sections"][0] == "circle"


def test_given_derivatives_of_the_trim_variables(tmp_path):
    """TRIMVAR DCY ... DCN replace the computed derivatives; per degree (rates p b / 2V), axes x aft, y right, z up."""
    var = {n: ("TRIMVAR", i, n) for i, n in enumerate(("ALPHA", "BETA", "PRATE", "RRATE", "ELEV", "AIL", "THKCAM"), 1)}
    blank = [""] * 6                                         # LOWER, UPPER, TRIMLNK, DMI, SYM, INITIAL
    var["ALPHA"] += (*blank, "NONE", "NONE", 0.09, "NONE", -0.01, "NONE")
    var["BETA"] += (*blank, "NONE", -0.0126, 0.0, 0.0006, "NONE", -0.0045)
    var["PRATE"] += (*blank, "NONE", 0.2, "NONE", -0.4, "NONE", 0.05)
    var["THKCAM"] += (*blank, 0.01, "NONE", 0.02, "NONE", "NONE", "NONE")
    d = _read(tmp_path, _c7(), *(x for x in LATERAL if x[0] != "TRIMVAR"), *var.values(), ("TRIMVAR", 8, "THRUST", *blank, 0.06, *[0.0] * 5),
              ("AESURFZ", "ELEV", "SYM", 9, 61), ("AESURFZ", "AIL", "ANTISYM", 9, 62),
              ("TRIM", 100, 10, 1000.0, *[""] * 7, 50.0, *[""] * 5, "TRUE", "NONE", "FREE", 2.0,
               0.5, 0.0, "FREE", "", 1, "FREE", 2, 1.5, 3, 0.01, 4, 0.02, 5, "FREE", 6, 3.0, 7, 1.0, 8, -1.0),
              aeroz=(0, "NO", "NO", "KG", "M", 0.3, 2.0, 0.3))
    t, = trim_equivalents(d, velocity=100.0)
    assert not t["unmapped"]
    assert t["derivatives"] == ["variable=alpha, lift=0.09, pitch=-0.01, per=deg",
                                "variable=beta, side=-0.0126, lift=0, roll=-0.0006, yaw=0.0045, per=deg",
                                "variable=roll_rate, side=-0.2, roll=-0.4, yaw=0.05", "variable=zero, lift=0.02"]
    from flaap.launcher.measured_spec import add_rows, specs
    v = {"aero_derivative2": ["variable=alpha", "lift=5"]}
    add_rows(v, t["derivatives"])
    got = {s["variable"]: s["given"] for s in specs(v)}
    assert got["alpha"] == {"CL": 5.0} and got["roll_rate"] == {"CY": -0.2, "Cl": -0.4, "Cn": 0.05}
    assert got["beta"]["Cn"] == pytest.approx(np.degrees(0.0045))


def test_given_derivatives_enter_the_trim_run(tmp_path):
    none = [""] * 6
    deck = _write(tmp_path, "aero.inp", _z(
        _c7(), *SPLINE, ("MKAEROZ", 10, 0.3), ("TRIMVAR", 1, "ALPHA", *none, "NONE", "NONE", 0.05, "NONE", -0.02, "NONE"),
        ("TRIM", 100, 10, 1000.0, *[""] * 7, 50.0, *[""] * 5, "TRUE", "NONE", "NONE", "NONE", "NONE", "NONE", "NONE", "",
         1, 2.0)))
    s = _structure(tmp_path)
    s.write_text("\n".join(x for x in s.read_text().splitlines() if not x.startswith("SPC")) + "\n")   # free
    text = (f"model trim\nmode derivatives\nstructure nastran\nstructure_file {s.as_posix()}\naero_deck {deck.as_posix()}\n"
            "aero_deck_trim 100\nrigid_body_axes plunge, pitch\nrigid_modes true\nmach 0.3\ndensity 1.225\nvelocity 40\n"
            "plots false\n")
    out = tmp_path / "out_trim"
    run_config(_write(tmp_path, "config_trim.txt", text), output_dir=out, verbose=False)
    r = read_result(out / "results.txt")
    assert r["status"] == "ok", r.get("error")
    g = r["summary"]["derivatives_given"]
    assert g["CL_alpha"] == pytest.approx(np.degrees(0.05), rel=1e-6)
    assert g["Cm_alpha"] == pytest.approx(np.degrees(-0.02), rel=1e-6)
    # without aero_deck_trim the card's derivatives stay unused and the run says so; a wrong id stops the preflight
    # (CFG-TRIM-017, the ids the deck has)
    with pytest.raises(ValueError, match="CFG-TRIM-017.*no TRIM card 999; its TRIM cards are 100"):
        run_config(_write(tmp_path, "config_wrong.txt", text.replace("aero_deck_trim 100\n", "aero_deck_trim 999\n")),
                   output_dir=tmp_path / "out_wrong", verbose=False)
    for name, line, status in (("none", "", "ok"),):
        other = tmp_path / f"out_{name}"
        cfg = _write(tmp_path, f"config_{name}.txt", text.replace("aero_deck_trim 100\n", line))
        run_config(cfg, output_dir=other, verbose=False)
        r = read_result(other / "results.txt")
        assert r["status"] == status, r.get("error")
        assert "derivatives_given" not in r.get("summary", {})
        said = (other / "run.log").read_text(encoding="utf-8") if (other / "run.log").is_file() else str(r)
        assert ("aero_deck_trim 100 takes them" in said) if name == "none" else ("999" in str(r.get("error")))


@pytest.mark.parametrize("card, key", [("CPFACT", "aic_correction"), ("WT1AJJ", "aic_correction"), ("WTUCP", "aic_correction"),
                                       ("PAFOIL8", "PAFOIL7")])
def test_cards_that_change_the_air_loads_are_not_skipped_silently(tmp_path, card, key):
    """A correction card that FLAAP does not read is reported as unsupported (the run stops), with the key to use instead."""
    from flaap.io.nastran_aero import _INSTEAD
    d = _read(tmp_path, (card, 1, 0.9), _c7())
    assert card in d.unsupported
    assert key in _INSTEAD[card]
