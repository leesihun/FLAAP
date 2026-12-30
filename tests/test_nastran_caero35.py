"""aero_deck: CAERO5 / PAERO5 (piston theory), CAERO3 / PAERO3 (Mach box, ZONA7) and the finite splines SPLINE6 /
SPLINE7.

The flutter points are those of the shipped examples ex49 / ex50, compared with the values printed in the MSC Nastran
2023.1 Aeroelastic Analysis User's Guide (HA145G PDF p.528, HA145F PDF p.498); the rest are analytic or consistency
checks on small synthetic decks."""
from pathlib import Path

import numpy as np
import pytest

from flaap.io.nastran_aero import STOP_CARDS, AeroDeckError, deck_aero_cards, read_aero_deck
from flaap.io.nastran_supersonic import box_means, piston_alpha, section_integrals
from flaap.io.results_txt import read_result
from flaap.launcher import parse_config, parse_text, resolve, run_config

CONFIGS = Path(__file__).resolve().parents[1] / "configs" / "flutter"
EX49 = CONFIGS / "ex49" / "config_ha145g_caero5_pk.txt"
EX50 = CONFIGS / "ex50" / "config_ha145f_caero3_pk.txt"


def _card(name, *fields):
    def f(x):
        s = x if isinstance(x, str) else str(x) if isinstance(x, int) else f"{x:.6g}" if "." in f"{x:.6g}" else f"{x:.6g}."
        assert len(s) <= 8, s
        return s.ljust(8)
    fields, out = list(fields), []
    while fields or not out:
        out.append((name if not out else "").ljust(8) + "".join(f(x) for x in fields[:8]))
        fields = fields[8:]
    return out


XS, YS = [0.0, 0.15, 0.3], [0.0, 0.25, 0.5, 0.75, 1.0]
GID = {(i, j): 100 + 10 * j + i for j in range(5) for i in range(3)}
FULL = (0.0, 0.0, 0.0, 0.3, 0.0, 1.0, 0.0, 0.3)


def _deck(tmp_path, name, *aero):
    """Clamped aluminium plate 0.3 x 1 m; the aero cards are given.  SET1 50 = all grids off the root, SET1 51 = one
    grid per station, alternately at the leading and trailing edge."""
    L = ["SOL 103", "CEND", "SPC = 1", "METHOD = 10", "BEGIN BULK", *_card("EIGRL", 10, "", "", 6),
         *_card("MAT1", 1, "7.0+10", "", 0.33, 2700.0), *_card("PSHELL", 1, 1, 0.002, 1, "", 1)]
    for (i, j), g in GID.items():
        L += _card("GRID", g, "", XS[i], YS[j], 0.0)
    for n, (i, j) in enumerate((i, j) for j in range(4) for i in range(2)):
        L += _card("CQUAD4", n + 1, 1, GID[i, j], GID[i + 1, j], GID[i + 1, j + 1], GID[i, j + 1])
    L += _card("SPC1", 1, 123456, *[GID[i, 0] for i in range(3)])
    L += _card("AERO", 0, "", 0.3, 1.225)
    L += _card("SET1", 50, *[GID[i, j] for j in range(1, 5) for i in range(3)])
    L += _card("SET1", 51, GID[0, 1], GID[2, 2], GID[0, 3], GID[2, 4])
    p = Path(tmp_path) / f"{name}.bdf"
    p.write_text("\n".join(L + [x for c in aero for x in c] + ["ENDDATA"]) + "\n", encoding="utf-8")
    return p


def _text(deck, mach=3.0, extra="aero_method piston\n"):
    return (f"model flutter\nmode pk\nstructure nastran\nstructure_file {deck.as_posix()}\n"
            f"aero_deck {deck.as_posix()}\nnmodes 4\nmach {mach}\ndensity 1.225\nspeed_of_sound 340\n"
            f"velocities 100, 1200, 23\nk_list 0, 0.05, 0.1, 0.3\nplots false\n{extra}")


def _case(deck, mach=3.0, extra="aero_method piston\n", log=None):
    from flaap.launcher.builder import build_case
    vals, rep = resolve(parse_text(_text(deck, mach, extra)))
    assert not rep.has_errors(), [x.message for x in rep.diagnostics]
    lines = [] if log is None else log
    return build_case(vals, deck.parent, log=lambda *a, **k: lines.append(" ".join(map(str, a))))


# ------------------------------------------------------------------------------------------------ shipped examples
@pytest.mark.parametrize("cfg, v_fts, f_hz", [(EX49, 2077.0, 148.6), (EX50, 1582.0, 128.0)])
def test_flutter_point_against_nastran(cfg, v_fts, f_hz, tmp_path):
    run_config(cfg, output_dir=tmp_path / "out", verbose=False)
    r = read_result(tmp_path / "out" / "results.txt")
    assert r["status"] == "ok", r.get("error")
    b = r["summary"]["flutter_pk_boundary"]
    assert b["V_tas"] / 0.3048 == pytest.approx(v_fts, rel=0.01)
    assert b["f_hz"] == pytest.approx(f_hz, rel=0.01)


@pytest.mark.parametrize("cfg", [EX49, EX50])
def test_examples_preflight_clean(cfg):
    _, rep = resolve(parse_config(cfg))
    assert not rep.has_errors()
    assert not {"CFG-THICK-003", "CFG-THICK-005", "CFG-CONFLICT-002"} & {d.code for d in rep.diagnostics}


# ------------------------------------------------------------------------------------------------ CAERO5
def test_section_integrals_of_a_wedge_and_a_parabola():
    # straight section: slope g = t / 2 on the whole chord -> int g xi^n = g / (n + 1)
    I = section_integrals(0.0, 1.0, 0.0, 0.04, 0.0)
    assert I == pytest.approx([0.02, 0.01, 0.02 / 3, 4e-4, 2e-4, 4e-4 / 3])
    # parabola to xm = 1: half thickness tm / 2 (2 xi - xi^2), slope tm (1 - xi)
    I = section_integrals(1.0, 1.0, 0.04, 0.04, 0.0)
    assert I == pytest.approx([0.02, 0.04 / 6, 0.04 / 12, 0.0016 / 3, 0.0016 / 12, 0.0016 / 30])
    # double wedge, closed at the trailing edge: no net slope
    assert section_integrals(0.0, 0.5, 0.04, 0.04, 0.0)[0] == pytest.approx(-0.02)


def test_box_means_keep_the_three_moments():
    m = np.array([0.02, 0.013, 0.0095])
    for n in (4, 8):
        f = box_means(m, n)
        e = np.linspace(0.0, 1.0, n + 1)
        assert np.sum(f) / n == pytest.approx(m[0])                      # the mean is exact for any n
    n = 400
    f, e = box_means(m, n), np.linspace(0.0, 1.0, n + 1)
    for k in range(3):
        assert np.sum(f * (e[1:] ** (k + 1) - e[:-1] ** (k + 1)) / (k + 1)) == pytest.approx(m[k], rel=1e-4)


def _caero5(nthry=2, nthick=0, pa=(1, 0, 0, 0, 0, 0), nspan=4):
    return (_card("CAERO5", 1000, 1, 0, nspan, "", nthry, nthick or "", "", *FULL)
            + _card("PAERO5", 1, *pa))


S1 = _card("SPLINE1", 70, 1000, 1000, 1003, 50, 0.0)


def test_caero5_reader(tmp_path):
    d = read_aero_deck(str(_deck(tmp_path, "a", _caero5(nthick=9), _card("AEFACT", 9, 0.02, 0.01, 0.00667, 4e-4, 2e-4, "1.333-4"),
                                 S1)), method="piston")
    assert not d.unsupported and d.caero[0]["card"] == "CAERO5" and d.caero[0]["nspan"] == 4
    nc = d.caero[0]["nchord"]
    assert d.box_index[1002] == list(range(2 * nc, 3 * nc))              # a strip id stands for all its boxes
    assert sorted(d.splines[0]["boxes"]) == list(range(4 * nc))
    assert d.piston[0]["slope"] == pytest.approx(np.full(4 * nc, 0.02), rel=5e-3)      # constant slope of a wedge


@pytest.mark.parametrize("nthry, coef", [(0, "piston"), (1, "van_dyke"), (2, "van_dyke_sweep")])
def test_nthry_sets_the_piston_keys(tmp_path, nthry, coef):
    c = _case(_deck(tmp_path, "n", _caero5(nthry), S1))
    assert c.values["piston_order"] == 3 and c.values["piston_coefficients"] == coef


def test_config_keys_win_over_the_cards(tmp_path):
    deck = _deck(tmp_path, "w", _caero5(2, 9), _card("AEFACT", 9, 0.02, 0.01, 0.00667, 4e-4, 2e-4, "1.333-4"), S1)
    c = _case(deck, extra="aero_method piston\npiston_coefficients piston\nthickness_section wedge, 0.01\n")
    assert c.values["piston_coefficients"] == "piston"
    assert np.abs(c.mesh.thickness_slope).max() < 0.02 - 1e-3            # the config's thinner section
    # these keys are used, so the preflight does not call them ignored
    _, rep = resolve(parse_text(_text(deck, extra="aero_method piston\npiston_coefficients piston\n"
                                                  "thickness_section wedge, 0.01\n")))
    assert not {"CFG-THICK-003", "CFG-THICK-005"} & {x.code for x in rep.diagnostics}
    _, rep = resolve(parse_text(_text(deck, extra="aero_method piston\npiston_order 2\npiston_coefficients piston\n")))
    assert "CFG-THICK-005" in {x.code for x in rep.diagnostics}


def test_lalpha_is_interpolated_over_mach(tmp_path):
    # one angle per strip at Mach 2 and 4
    al = _card("AEFACT", 8, 2.0, 0.0, 1.0, 2.0, 3.0, 4.0, 2.0, 3.0, 4.0, 5.0)
    c = _case(_deck(tmp_path, "l", _caero5(2, pa=(4, 8, 0, 0, 0, 0)), al, S1))
    a = np.degrees(piston_alpha(c.mesh, 3.0, log=lambda *a: None))
    assert a.reshape(4, -1).mean(1) == pytest.approx([1.0, 2.0, 3.0, 4.0])


def test_caero5_errors(tmp_path):
    with pytest.raises(AeroDeckError, match="PAERO5 1 not found"):
        read_aero_deck(str(_deck(tmp_path, "e1", _card("CAERO5", 1000, 1, 0, 4, "", 2, "", "", *FULL), S1)), method="piston")
    with pytest.raises(AeroDeckError, match="NTHRY 5"):
        read_aero_deck(str(_deck(tmp_path, "e2", _caero5(5), S1)), method="piston")
    with pytest.raises(AeroDeckError, match="six integrals"):
        read_aero_deck(str(_deck(tmp_path, "e3", _caero5(2, 9), _card("AEFACT", 9, 0.02, 0.01), S1)), method="piston")
    # another aerodynamic method: the run stops and the message names the method that reads the card
    with pytest.raises(AeroDeckError, match="CAERO5 .*aero_method piston"):
        read_aero_deck(str(_deck(tmp_path, "e4", _caero5(), S1)))
    d = read_aero_deck(str(_deck(tmp_path, "e5", _caero5(), _card("CAERO1", 5000, 2, 0, 4, 2, "", "", 1, *FULL),
                                 _card("PAERO1", 2), _card("SPLINE1", 70, 5000, 5000, 5007, 50, 0.0))))
    assert "CAERO5" in d.unsupported


CAOC = (1, 0, 0, 0, 0, 0, "", 0.0, 0.25, 0.25, 0.0)                      # strips 1001, 1002 carry a 25 % flap


def test_caoc_puts_a_box_edge_on_the_hinge(tmp_path):
    from flaap.geometry import build_mesh
    d = read_aero_deck(str(_deck(tmp_path, "f", _caero5(pa=CAOC), S1)), method="piston")
    assert not d.unsupported
    c = build_mesh(d.surfaces, "none").corners
    assert sorted(b for i in range(4) for b in d.box_index[1000 + i]) == list(range(len(c)))
    flap = d.caero[0]["flap"]
    assert sorted(flap) == [1001, 1002]
    for eid, boxes in flap.items():
        assert set(boxes) < set(d.box_index[eid])
        front = sorted(set(d.box_index[eid]) - set(boxes))
        assert c[boxes][:, :2, 0].min() == pytest.approx(0.225) and c[front][:, 2:, 0].max() == pytest.approx(0.225)


def test_caoc_thickness_integrals_split_at_the_hinge(tmp_path):
    # wedge of half slope 0.02: I over the chord, J over the last quarter of it
    I = [0.02, 0.01, 0.02 / 3, 4e-4, 2e-4, 4e-4 / 3]
    J = [0.02 * (1 - 0.75 ** n) / n for n in (1, 2, 3)] + [4e-4 * (1 - 0.75 ** n) / n for n in (1, 2, 3)]
    aef = lambda v: _card("AEFACT", 9, *[float(f"{x:.6f}") for x in v])       # noqa: E731
    d = read_aero_deck(str(_deck(tmp_path, "t", _caero5(nthick=9, pa=CAOC), aef(I + J), S1)), method="piston")
    assert np.concatenate([np.ravel(p["slope"]) for p in d.piston]) == pytest.approx(0.02, rel=0.02)
    with pytest.raises(AeroDeckError, match="12|twelve"):
        read_aero_deck(str(_deck(tmp_path, "t6", _caero5(nthick=9, pa=CAOC), aef(I), S1)), method="piston")
    with pytest.raises(AeroDeckError, match="CAOC"):
        read_aero_deck(str(_deck(tmp_path, "t1", _caero5(pa=CAOC[:7] + (1.0,) * 4), S1)), method="piston")


def test_comp6_turns_the_flap_of_a_caero5_strip(tmp_path):
    from flaap.aero.gaf import AeroModes
    from flaap.aero.supersonic import supersonic_gaf_table
    turn = _card("SPLINE3", 80, 1000, 1001, 6, GID[1, 4], 3, 2.0)
    a = _case(_deck(tmp_path, "s0", _caero5(pa=CAOC), S1))
    b = _case(_deck(tmp_path, "s1", _caero5(pa=CAOC), S1, turn))
    m, boxes = b.mesh, b.extra["aero_deck"].caero[0]["flap"][1001]
    dh, dx = b.modes.h_c - a.modes.h_c, b.modes.hx_c - a.modes.hx_c
    off = np.setdiff1d(np.arange(m.n), boxes)
    assert np.abs(dh[off]).max() == 0.0 and np.abs(dx[off]).max() == 0.0
    ang = -dx[boxes]                                                     # trailing edge toward -z
    assert np.abs(ang).max() > 0 and np.allclose(ang, ang[0])
    assert np.allclose(dh[boxes], -ang * (m.colloc[boxes, 0] - 0.225)[:, None], atol=1e-12)
    # lift per radian of the flap: 4 / beta times its area (piston theory with the Van Dyke coefficients, no sweep)
    one = np.zeros((m.n, 1)); one[boxes] = 1.0
    x = lambda p: one * (p[:, :1] - 0.225)                                # noqa: E731
    mode = AeroModes(-x(m.colloc), -one, -x(m.force_point), ["flap"])
    cp = supersonic_gaf_table(m, mode, 3.0, 0.15, [0.0], method="piston", gust=False).cp[0, :, 0].real
    assert cp @ m.area == pytest.approx(4 / np.sqrt(8.0) * 0.075 * 0.25, rel=1e-6)
    with pytest.raises(AeroDeckError, match="COMP 6"):                   # strip 1000 has no control surface
        read_aero_deck(str(_deck(tmp_path, "s2", _caero5(pa=CAOC), S1, _card("SPLINE3", 80, 1000, 1000, 6, 121, 3, 1.0))),
                       method="piston")


# ------------------------------------------------------------------------------------------------ CAERO3
def _caero3(crank=(), nctrl=0, lists=(0, 0)):
    pts = [(x, y) for y in (0.1, 0.5, 0.9) for x in (0.05, 0.25)]
    return (_card("CAERO3", 1000, 1, 0, 9, *lists, "", "", *FULL)
            + _card("PAERO3", 1, 10, nctrl, "", *crank)
            + _card("AEFACT", 9, *[float(v) for p in pts for v in p]))


def test_caero3_points_move_the_nearest_boxes(tmp_path):
    d = read_aero_deck(str(_deck(tmp_path, "m", _caero3(), _card("SPLINE1", 70, 1000, 1000, 1005, 50, 0.0))),
                       method="machbox")
    n = d.caero[0]["nbox"]
    ids = [d.box_index[1000 + i] for i in range(6)]
    assert sorted(b for l in ids for b in l) == list(range(n))           # every box has exactly one point
    assert sorted(d.splines[0]["boxes"]) == list(range(n))
    from flaap.geometry import build_mesh
    m = build_mesh(d.surfaces, "symmetric")
    c = m.center[ids[0]]
    assert c[:, 0].max() < 0.151 and c[:, 1].max() < 0.31                # point 1: x 0.05, y 0.1


def test_caero3_crank_keeps_the_area(tmp_path):
    # leading-edge crank at y 0.4, x 0.1: two trapezoids, area = integral of the chord
    d = read_aero_deck(str(_deck(tmp_path, "c", _caero3((0.1, 0.4)), _card("SPLINE1", 70, 1000, 1000, 1005, 50, 0.0))),
                       method="zona7")
    assert len(d.surfaces) == 2 and d.machbox[0]["cranked"]
    from flaap.geometry import build_mesh
    assert build_mesh(d.surfaces, "none").area.sum() == pytest.approx(0.4 * 0.25 + 0.6 * 0.25)


# one control: hinge x 0.2 (y 0.25) to 0.22 (y 0.75), side edges along the flow to the trailing edge
CTL = ("", "", "", "", 0.2, 0.25, 0.3, 0.25, 0.22, 0.75, 0.3, 0.75)
LC = _card("AEFACT", 8, 0.22, 0.3, 0.28, 0.3, 0.24, 0.7, 0.28, 0.7)       # its points: ids 1006 .. 1009
W = _card("SPLINE1", 70, 1000, 1000, 1005, 50, 0.0)
F = _card("SPLINE1", 71, 1000, 1006, 1009, 50, 0.0)


def test_caero3_control_follows_its_own_points(tmp_path):
    from flaap.geometry import build_mesh
    d = read_aero_deck(str(_deck(tmp_path, "k", _caero3(CTL, 1, (8, 0)), LC, W, F)), method="machbox")
    assert not d.unsupported and len(d.surfaces) == 4
    m = build_mesh(d.surfaces, "none")
    assert m.area.sum() == pytest.approx(0.3)
    flap = sorted(b for i in range(4) for b in d.box_index[1006 + i])
    c = m.center[flap]
    assert m.area[flap].sum() == pytest.approx(0.5 * 0.09)
    assert np.all((c[:, 1] > 0.25) & (c[:, 1] < 0.75) & (c[:, 0] > 0.2 + 0.04 * (c[:, 1] - 0.25)))
    assert sorted(flap + [b for i in range(6) for b in d.box_index[1000 + i]]) == list(range(m.n))


def test_caero3_control_gaf(tmp_path):
    # the same spline on wing and control: the panel moves as without the control
    from flaap.aero.supersonic import supersonic_gaf_table
    a = _case(_deck(tmp_path, "g0", _caero3(), W), 2.0, "aero_method machbox\n")
    b = _case(_deck(tmp_path, "g1", _caero3(CTL, 1, (8, 0)), LC, W, F), 2.0, "aero_method machbox\n")
    assert b.mesh.motion_part.max() == 1 and getattr(a.mesh, "motion_part", None) is None
    q = [supersonic_gaf_table(c.mesh, c.modes, 2.0, 0.15, [0.1], method="machbox", nx=40).Q[0] for c in (a, b)]
    assert np.abs(q[1] - q[0]).max() < 0.05 * np.abs(q[0]).max()


def test_caero3_control_errors(tmp_path):
    read = lambda n, *c: read_aero_deck(str(_deck(tmp_path, n, *c)), method="machbox")          # noqa: E731
    with pytest.raises(AeroDeckError, match="LISTC1"):                   # NCTRL 1 without its list
        read("x1", _caero3(CTL, 1), W)
    with pytest.raises(AeroDeckError, match="LISTC1 is given"):
        read("x2", _caero3((), 0, (8, 0)), LC, W)
    with pytest.raises(AeroDeckError, match="hinge line"):
        read("x3", _caero3(CTL[:4] + (0.35, 0.25, 0.4, 0.25, 0.35, 0.75, 0.4, 0.75), 1, (8, 0)), LC, W, F)
    with pytest.raises(AeroDeckError, match="points 7 and 8 give a side edge"):
        read("x4", _caero3(CTL[:6] + (0.2, 0.15) + CTL[8:], 1, (8, 0)), LC, W, F)
    with pytest.raises(AeroDeckError, match="leaves the panel before the trailing edge"):
        read("x5", _caero3(CTL[:6] + (0.25, 0.05) + CTL[8:], 1, (8, 0)), LC, W, F)


def _areas(deck):
    """(wing, controls) panel areas of the CAERO3 of a deck."""
    r = deck.machbox[0]
    area = {n: 0.5 * (s.root_chord + s.tip_chord) * abs(s.tip_le[1] - s.root_le[1])
            for n, s in ((s.name, s) for s in deck.surfaces) if n in r["surfaces"]}
    c = sum(a for n, a in area.items() if "_control" in n)
    return sum(area.values()) - c, c


def test_caero3_side_edges_of_a_control(tmp_path):
    read = lambda n, q: read_aero_deck(str(_deck(tmp_path, n, _caero3(q, 1, (8, 0)), LC, W, F)), method="machbox")  # noqa
    ref = read("e0", CTL)
    # a point 8 before the trailing edge gives the direction only: the same control
    short = read("e1", CTL[:6] + (0.27, 0.25) + CTL[8:])
    assert not short.unsupported and short.box_index == ref.box_index and _areas(short) == pytest.approx(_areas(ref))
    assert _areas(ref) == pytest.approx((0.3 - 0.045, 0.045))
    # edges that spread / close towards the trailing edge add / take a triangle of 0.1 x 0.1 / 2 at the inboard end
    for name, y8, da in (("e2", 0.15, 0.005), ("e3", 0.35, -0.005)):
        d = read(name, CTL[:6] + (0.3, y8) + CTL[8:])
        w, c = _areas(d)
        assert not d.unsupported and c == pytest.approx(0.045 + da) and w + c == pytest.approx(0.3)
        r = d.machbox[0]
        assert r["skew"] == 0.0 and len(r["parts"]) == d.caero[0]["nbox"] == sum(len(v) for v in d.box_index.values())


# SPLINE3 on the points of a CAERO3: 1000 .. 1005 the wing, 1006 .. 1009 the control
CPTS = {1006: (0.22, 0.3), 1007: (0.28, 0.3), 1008: (0.24, 0.7), 1009: (0.28, 0.7)}


def _rigid(point, grid=(1, 2), eid=None, scale=1.0):
    """SPLINE3: the point hangs rigidly on one grid (translation and both rotations)."""
    x, y = CPTS[point]
    g, dx, dy = GID[grid], x - XS[grid[0]], y - YS[grid[1]]
    return _card("SPLINE3", eid or point - 900, 1000, point, 3, g, 3, scale, "BOTH", g, 5, -dx * scale, "",
                 g, 4, dy * scale)


def _field(deck, h, ls=1.0, log=None):
    """The deck's splines on the linear field ``h = (c0, cx, cy)``: control boxes, mesh, displacement."""
    from types import SimpleNamespace

    from flaap.geometry import build_mesh
    from flaap.io.nastran_aero import deck_spline_modes, scaled_surfaces
    mesh = build_mesh(scaled_surfaces(deck, ls), "none")
    ij = [(i, j) for j in range(5) for i in range(3)]
    nodes = ls * np.array([[XS[i], YS[j], 0.0] for i, j in ij])
    sh = np.array([[0, 0, h[0] * ls + h[1] * x + h[2] * y, h[2], -h[1], 0] for x, y, _ in nodes], float)[:, :, None]
    modal = SimpleNamespace(node_ids=np.array([GID[k] for k in ij]), nodes=nodes, shapes=sh)
    lines = [] if log is None else log
    md = deck_spline_modes(mesh, modal, deck, ["m"], ls, {}, lambda *a: lines.append(" ".join(map(str, a))))
    return np.asarray(deck.machbox[0]["parts"]) > 0, mesh, md


@pytest.mark.parametrize("ls", [1.0, 0.001])
@pytest.mark.parametrize("by_equation", [(1006, 1007, 1008, 1009), (1006, 1009)])
def test_spline3_on_caero3_points(tmp_path, by_equation, ls):
    # all points of the control, or two of them with the other two on the SPLINE1: a linear field is exact
    d = read_aero_deck(str(_deck(tmp_path, "p", _caero3(CTL, 1, (8, 0)), LC, W, F, *map(_rigid, by_equation))),
                       method="machbox")
    log, h = [], (0.2, 0.7, -0.4)
    flap, m, md = _field(d, h, ls, log)
    assert not d.unsupported and 0 < flap.sum() < m.n
    for arr, p in ((md.h_c, m.colloc), (md.h_f, m.force_point)):
        assert np.allclose(arr[:, 0], h[0] * ls + h[1] * p[:, 0] + h[2] * p[:, 1], atol=1e-9 * ls)
    assert np.allclose(md.hx_c[:, 0], h[1], atol=1e-9)
    text = " ".join(log)
    assert f"{len(by_equation)} of the 4 points 1006 .. 1009" in text and ("SPLINE1 71" in text) == (len(by_equation) < 4)


def test_spline3_on_caero3_turns_only_the_control(tmp_path):
    # twice the motion at the points of the control: its boxes move twice as far, the wing stays with the SPLINE1
    d = read_aero_deck(str(_deck(tmp_path, "t", _caero3(CTL, 1, (8, 0)), LC, W, *[_rigid(p, scale=2.0) for p in CPTS])),
                       method="machbox")
    flap, m, md = _field(d, (0.0, 1.0, 0.0))
    assert np.allclose(md.h_c[:, 0], np.where(flap, 2.0, 1.0) * m.colloc[:, 0], atol=1e-9)
    # points that no spline names are at rest
    d = read_aero_deck(str(_deck(tmp_path, "r", _caero3(CTL, 1, (8, 0)), LC, W, _rigid(1006), _rigid(1007))),
                       method="machbox")
    log = []
    flap, m, md = _field(d, (1.0, 0.0, 0.0), log=log)
    y = m.colloc[flap, 1]
    assert "2 at rest" in " ".join(log) and md.h_c[flap, 0][y < 0.35].min() > 0.8 and md.h_c[flap, 0][y > 0.65].max() < 0.2


def test_spline3_on_caero3_flutter_model(tmp_path):
    # the whole launcher path: control points on grids and tied to them = a SPLINE1 through the same grids
    ij = [(i, j) for j in (1, 2, 3) for i in (1, 2)]
    pts = _card("AEFACT", 8, *[v for i, j in ij for v in (XS[i], YS[j])])
    a = _case(_deck(tmp_path, "f0", _caero3(CTL, 1, (8, 0)), pts, W, _card("SPLINE1", 71, 1000, 1006, 1011, 52, 0.0),
                    _card("SET1", 52, *[GID[k] for k in ij])), 2.0, "aero_method machbox\n")
    b = _case(_deck(tmp_path, "f1", _caero3(CTL, 1, (8, 0)), pts, W,
                    *[_card("SPLINE3", 80 + n, 1000, 1006 + n, 3, GID[k], 3, 1.0) for n, k in enumerate(ij)]),
              2.0, "aero_method machbox\n")
    for k in ("h_c", "hx_c", "h_f"):
        x, y = np.asarray(getattr(a.modes, k)), np.asarray(getattr(b.modes, k))
        assert np.abs(x).max() > 0 and np.allclose(y, x, rtol=1e-8, atol=1e-8 * np.abs(x).max()), k


def test_spline3_on_caero3_errors(tmp_path):
    read = lambda n, *c: read_aero_deck(str(_deck(tmp_path, n, *c)), method="machbox")          # noqa: E731
    with pytest.raises(AeroDeckError, match="only COMP 3"):
        read("y1", _caero3(CTL, 1, (8, 0)), LC, W, F, _card("SPLINE3", 80, 1000, 1006, 5, GID[1, 2], 3, 1.0))
    with pytest.raises(AeroDeckError, match="already given"):
        read("y2", _caero3(CTL, 1, (8, 0)), LC, W, F, _rigid(1006), _rigid(1006, eid=81))
    line = _card("AEFACT", 8, 0.26, 0.3, 0.26, 0.5, 0.26, 0.7)
    d = read("y3", _caero3(CTL, 1, (8, 0)), line, W, _card("SPLINE1", 71, 1000, 1006, 1008, 50, 0.0), _rigid(1006))
    with pytest.raises(AeroDeckError, match="lie on one line"):
        _field(d, (1.0, 0.0, 0.0))


# ------------------------------------------------------------------------------------------------ what a deck holds
def test_deck_scan_names_the_method(tmp_path):
    assert deck_aero_cards(str(EX49.parent / "ha145g.bdf"))["method"] == "piston"
    assert deck_aero_cards(str(EX50.parent / "ha145f.bdf"))["method"] == "machbox"
    both = _deck(tmp_path, "both", _caero5(), _card("CAERO1", 5000, 1, 0, 4, 2, "", "", 1, *FULL))
    assert deck_aero_cards(str(both))["method"] is None                  # CAERO1 panels need no special method
    text = _text(EX49.parent / "ha145g.bdf").replace("aero_deck", "% aero_deck")
    _, rep = resolve(parse_text(text))
    assert any("CAERO5" in x.message and "aero_method piston" in x.message for x in rep.diagnostics)


# ------------------------------------------------------------------------------------------------ SPLINE6 / SPLINE7
C1 = _card("CAERO1", 1000, 1, 0, 4, 2, "", "", 1, *FULL) + _card("PAERO1", 1)
AL = _card("AELIST", 60, 1000, "THRU", 1007)
B2 = lambda r: _card("SPLINE2", 70, 1000, 1000, 1007, 51, 0.0, 1.5, 0, r, r)          # noqa: E731


@pytest.mark.parametrize("new, ref, words", [
    (_card("SPLINE6", 70, "", 60, "", 50, "", "FPS3"), _card("SPLINE4", 70, 1000, 60, "", 50, "", "FPS", "BOTH"),
     "finite plate"),
    (_card("SPLINE4", 70, 1000, 60, "", 50, "", "FPS", "BOTH", 7, 9),
     _card("SPLINE1", 70, 1000, 1000, 1007, 50, 0.0, "FPS", "BOTH", 7, 9), ""),
    (_card("SPLINE7", 70, 1000, 60, "", 51, "", 1.5, 0, "", "", "", "BOTH", "FBS3"), B2(-1.0), "RBE3"),
    (_card("SPLINE7", 70, "", 60, "", 51, "", 1.5, 0), B2(0.0), "RBE3"),
])
def test_finite_splines_equal_their_other_spelling(tmp_path, new, ref, words):
    log = []
    a, b = _case(_deck(tmp_path, "new", C1, AL, new), 0.0, "", log), _case(_deck(tmp_path, "ref", C1, AL, ref), 0.0, "")
    assert not a.extra["aero_deck"].unsupported
    for k in ("h_c", "hx_c", "h_f"):
        x, y = np.asarray(getattr(a.modes, k)), np.asarray(getattr(b.modes, k))
        assert np.abs(y).max() > 0 and np.allclose(x, y, rtol=1e-12, atol=1e-14), k
    assert any(words in x for x in log)                                  # and the run says what is not modelled


def test_finite_plate_of_a_deck(tmp_path):
    """The finite plate is not the infinite one, and FPS6 follows the grid rotations of the plate model as well."""
    m = {}
    for name, card in (("ips", _card("SPLINE1", 70, 1000, 1000, 1007, 50, 0.0)),
                       ("fps3", _card("SPLINE6", 70, 1000, 60, "", 50, "", "FPS3")),
                       ("fps6", _card("SPLINE6", 70, 1000, 60, "", 50, "", "FPS6"))):
        a = _case(_deck(tmp_path, name, C1, AL, card), 0.0, "").modes
        m[name] = np.vstack([np.asarray(a.h_c), np.asarray(a.hx_c)])
    top = np.abs(m["ips"]).max()
    for a, b in (("ips", "fps3"), ("fps3", "fps6")):
        d = np.abs(m[a] - m[b]).max() / top
        assert 1e-6 < d < 0.3, (a, b, d)


def test_spline7_rotations_matter_and_bad_method_stops(tmp_path):
    a = _case(_deck(tmp_path, "r6", C1, AL, _card("SPLINE7", 70, 1000, 60, "", 51, "", 1.5, 0)), 0.0, "")
    b = _case(_deck(tmp_path, "r3", C1, AL, _card("SPLINE7", 70, 1000, 60, "", 51, "", 1.5, 0, "", "", "", "BOTH", "FBS3")), 0.0, "")
    assert not np.allclose(a.modes.h_c, b.modes.h_c, rtol=1e-6)
    assert not {"SPLINE6", "SPLINE7"} & STOP_CARDS
    with pytest.raises(AeroDeckError, match="METHOD FPS9"):
        read_aero_deck(str(_deck(tmp_path, "x", C1, AL, _card("SPLINE6", 70, 1000, 60, "", 50, "", "FPS9"))))
