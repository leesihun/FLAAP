"""aero_deck reader fixes of 2026-12-14 (validation/research/run_2026-12-14/fix_aero_deck):

1. AESURF CID2 "0" with ALID2 blank is no second part;
2. AEFACT division lists: end values within 1e-6 of 0 / 1 (".9999999"), and lists over part of the panel
   (NASTRAN-95 D11-03 decks) = the sub-trapezoid with the list renormalised;
3. AELINK selected by TRIM id (ID = TRIM id or ALWAYS) with Nastran's sign u_D + C u_I = 0, dependent controls not
   listed as free trim variables;
4. GUST X0 read; gust_x0 moves the gust reference point of the gust column (a pure phase exp(i k dx0 / b));
5. SPLINE5 read as the SPLINE2 beam spline; a deck whose boxes are all unsplined stops;
6. TRIM with URDD1 free: dropped with a note.
Synthetic decks, analytic / self-consistency checks (no reference data)."""
from pathlib import Path

import numpy as np
import pytest

from flaap.geometry import Surface, _spacing, build_mesh
from flaap.io.nastran_aero import (AeroDeckError, apply_to_mesh, links_for_trim, read_aero_deck, scaled_surfaces,
                                   trim_equivalents)
from flaap.launcher import parse_text, resolve


def _f(x):
    if isinstance(x, str):
        return x.ljust(8)
    if isinstance(x, int):
        return str(x).ljust(8)
    for p in range(7, 0, -1):
        s = f"{x:.{p}f}".rstrip("0")
        if len(s) > 8 and s.startswith("0."):
            s = s[1:]                                   # .9999999 (as decks print it)
        if len(s) <= 8:
            return s.ljust(8)
    raise ValueError(x)


def _card(name, *fields):
    out, f = [], list(fields)
    out.append(name.ljust(8) + "".join(_f(x) for x in f[:8]))
    f = f[8:]
    while f:
        out.append(" " * 8 + "".join(_f(x) for x in f[:8]))
        f = f[8:]
    return out


def _plate(spline="SPLINE2", aero=(), caero=None):
    """Clamped aluminium plate 0.3 x 1.0 m (CQUAD4) with one CAERO1 of 4 span x 2 chord boxes (1001..1008)."""
    xs, ys = [0.0, 0.15, 0.3], [0.0, 0.25, 0.5, 0.75, 1.0]
    gid = {(i, j): 100 + 10 * j + i for j in range(len(ys)) for i in range(len(xs))}
    L = ["SOL 103", "CEND", "SPC = 1", "METHOD = 10", "BEGIN BULK", *_card("EIGRL", 10, "", "", 6),
         *_card("MAT1", 1, "7.0+10", "", 0.33, 2700.0), *_card("PSHELL", 1, 1, 0.002, 1, "", 1)]
    for (i, j), g in gid.items():
        L += _card("GRID", g, "", xs[i], ys[j], 0.0)
    eid = 1
    for j in range(len(ys) - 1):
        for i in range(len(xs) - 1):
            L += _card("CQUAD4", eid, 1, gid[i, j], gid[i + 1, j], gid[i + 1, j + 1], gid[i, j + 1])
            eid += 1
    L += _card("SPC1", 1, 123456, *[gid[i, 0] for i in range(len(xs))])
    L += _card("AERO", 0, "", 0.3, 1.225)
    L += _card("PAERO1", 1000)
    L += caero if caero is not None else _card("CAERO1", 1000, 1000, 0, 4, 2, "", "", 1,
                                               0.0, 0.0, 0.0, 0.3, 0.0, 1.0, 0.0, 0.3)
    # beam-spline grids: one per span station, alternately at the leading and trailing edge (bending + torsion)
    L += _card("SET1", 50, gid[0, 1], gid[2, 2], gid[0, 3], gid[2, 4])
    if spline == "SPLINE2":
        L += _card("SPLINE2", 70, 1000, 1000, 1007, 50, 0.0, 1.0, 0, -1.0, -1.0)
    elif spline == "SPLINE5":
        L += _card("AELIST", 60, 1000, "THRU", 1007)
        L += _card("SPLINE5", 70, 1000, 60, "", 50, 0.0, 1.0, 0, -1.0, -1.0, "", "BOTH")
    L += list(aero) + ["ENDDATA"]
    return "\n".join(L) + "\n"


def _write(tmp_path, name, text):
    p = Path(tmp_path) / name
    p.write_text(text, encoding="utf-8")
    return p


# ------------------------------------------------------------------------------------------------ fix 2 (AEFACT)
def test_spacing_end_tolerance_and_message():
    s = _spacing(2, [0.0, 0.5, 0.9999999])
    assert s[-1] == 1.0 and s[0] == 0.0 and s[1] == 0.5
    with pytest.raises(ValueError, match="from 0 to 1"):
        _spacing(2, [0.0, 0.5, 0.99])
    with pytest.raises(ValueError, match="n \\+ 1 = 3"):
        _spacing(2, [0.0, 1.0])
    with pytest.raises(ValueError, match="increase"):
        _spacing(2, [0.0, 0.0, 1.0])
    assert np.array_equal(_spacing(3, [0.0, 0.2, 0.7, 1.0]), [0.0, 0.2, 0.7, 1.0])     # exact lists unchanged


def test_aefact_partial_range_is_the_sub_trapezoid(tmp_path):
    # two CAERO1 with the SAME corners (root c 0.3 at y 0, tip LE x 0.1 c 0.2 at y 1), span lists 0..0.6 / 0.6..1
    full = (0.0, 0.0, 0.0, 0.3, 0.1, 1.0, 0.0, 0.2)
    caero = (_card("AEFACT", 1, 0.0, 0.3, 0.6) + _card("AEFACT", 2, 0.6, 0.8, 0.9999999)
             + _card("AEFACT", 3, 0.25, 0.5, 1.0)                      # chord: boxes on 0.25 .. 1 of the chord only
             + _card("CAERO1", 1000, 1000, 0, "", 2, 1, "", 1, *full)
             + _card("CAERO1", 2000, 1000, 0, "", "", 2, 3, 1, *full))
    d = read_aero_deck(str(_write(tmp_path, "p.bdf", _plate(spline="none", caero=caero))))
    assert [c["nbox"] for c in d.caero] == [4, 4] and any("0.6 .. 1" in n for n in d.notes)
    # the same boxes written as explicit sub-trapezoids (linear LE and chord between root and tip)
    le = lambda e: np.array([0.1 * e, e, 0.0])          # noqa: E731
    ch = lambda e: 0.3 - 0.1 * e                         # noqa: E731
    a = Surface("a", tuple(le(0.0)), ch(0.0), tuple(le(0.6)), ch(0.6), nchord=2, nspan=2,
                span_spacing=[0.0, 0.5, 1.0])
    r, t = le(0.6) + [0.25 * ch(0.6), 0, 0], le(1.0) + [0.25 * ch(1.0), 0, 0]
    b = Surface("b", tuple(r), 0.75 * ch(0.6), tuple(t), 0.75 * ch(1.0), nchord=2, nspan=2,
                span_spacing=[0.0, 0.5, 1.0], chord_spacing=[0.0, 1.0 / 3.0, 1.0])
    m1, m2 = build_mesh(d.surfaces, "none"), build_mesh([a, b], "none")
    assert np.abs(m1.corners - m2.corners).max() < 1e-12
    with pytest.raises(AeroDeckError, match="outside 0 .. 1"):
        bad = _card("AEFACT", 1, 0.0, 0.5, 1.2) + _card("CAERO1", 1000, 1000, 0, "", 2, 1, "", 1, *full)
        read_aero_deck(str(_write(tmp_path, "bad.bdf", _plate(spline="none", caero=bad))))


# ------------------------------------------------------------------------------------- fixes 1, 3, 6 (controls, trim)
def _controls(link_cards=(), trims=()):
    return (_card("AELIST", 61, 1001, 1003) + _card("AELIST", 62, 1005, 1007)
            + _card("AESURF", 1, "ail_l", 0, 61, 0, "", 1.0)       # CID2 "0", ALID2 blank: one part only
            + _card("AESURF", 2, "ail_r", 0, 62, 0, "", 1.0)
            + _card("AESTAT", 5, "ANGLEA") + _card("AESTAT", 6, "URDD3") + _card("AESTAT", 7, "URDD1")
            + [ln for c in link_cards for ln in _card("AELINK", *c)] + [ln for t in trims for ln in _card("TRIM", *t)])


def test_aesurf_cid2_zero_and_aelink_by_trim_and_sign(tmp_path):
    links = [(1, "ail_l", "ail_r", -1.0), (2, "ail_l", "ail_r", 1.0)]
    trims = [(1, 0.3, 1000.0, "URDD3", -1.0), (2, 0.3, 1000.0, "URDD3", -1.0)]
    d = read_aero_deck(str(_write(tmp_path, "c.bdf", _plate(aero=_controls(links, trims)))))
    assert [len(p) for p in d.controls.values()] == [1, 1]
    assert links_for_trim(d, 2) == [("ail_l", [("ail_r", 1.0)])]
    assert d.links == [] and any("differ" in n for n in d.notes)       # no TRIM id chosen: numbered links not applied
    # trim free lists: the dependent control of the TRIM's own AELINK is no trim variable; URDD1 free -> note
    eq = {t["trim"]: t for t in trim_equivalents(d)}
    for t in (1, 2):
        assert sorted(eq[t]["keys"]["trim_free"].split(", ")) == ["ail_r", "alpha"], eq[t]["keys"]
        assert not eq[t]["unmapped"] and any("URDD1" in n for n in eq[t]["notes"])
    # Nastran sign: u_D + C u_I = 0 -> the dependent boxes move with -C x the independent control
    mesh0 = build_mesh(scaled_surfaces(d, 1.0), "none")
    apply_to_mesh(d, mesh0, 1.0, log=lambda *a: None)
    g_dep = mesh0.control_gain["ail_l"].copy()
    on = np.isfinite(mesh0.control["ail_l"])
    for tid, c in ((1, -1.0), (2, 1.0)):
        d.links = links_for_trim(d, tid)
        mesh = build_mesh(scaled_surfaces(d, 1.0), "none")
        apply_to_mesh(d, mesh, 1.0, log=lambda *a: None)
        assert "ail_l" not in mesh.control
        assert np.allclose(mesh.control_gain["ail_r"][on], -c * g_dep[on])
    d.links = links_for_trim(d, 1) + links_for_trim(d, 2)            # both: the dependent twice -> clear error
    with pytest.raises(AeroDeckError, match="more than one"):
        apply_to_mesh(d, build_mesh(scaled_surfaces(d, 1.0), "none"), 1.0, log=lambda *a: None)


def test_aelink_always_and_single_trim(tmp_path):
    d = read_aero_deck(str(_write(tmp_path, "a.bdf", _plate(aero=_controls(
        [("ALWAYS", "ail_l", "ail_r", -1.0)], [(3, 0.3, 1000.0, "URDD3", -1.0, "ail_r", 0.01)])))))
    assert d.links == [("ail_l", [("ail_r", -1.0)])]
    (t,) = trim_equivalents(d)
    assert t["keys"]["trim_free"] == "alpha" and t["keys"]["trim_fixed"].startswith("ail_r 0.57")
    d = read_aero_deck(str(_write(tmp_path, "b.bdf", _plate(aero=_controls(
        [(4, "ail_l", "ail_r", -1.0)], [(4, 0.3, 1000.0, "URDD3", -1.0, "URDD1", 0.5)])))))
    assert d.links == [("ail_l", [("ail_r", -1.0)])]                  # the deck's only TRIM card selects AELINK 4
    (t,) = trim_equivalents(d)
    assert any("URDD1 = 0.5" in u for u in t["unmapped"])            # a prescribed x acceleration is not modelled


def test_aelink_with_several_independents_or_the_angle_of_attack(tmp_path):
    """u_D = -sum C u_I between trim variables: a trim link; the dependent control keeps its own boxes."""
    trims = [(1, 0.3, 1000.0, "URDD3", -1.0)]
    d = read_aero_deck(str(_write(tmp_path, "m.bdf", _plate(aero=_controls(
        [(1, "ail_l", "ail_r", -1.0, "ANGLEA", -0.5)], trims)))))
    mesh = build_mesh(scaled_surfaces(d, 1.0), "none")
    apply_to_mesh(d, mesh, 1.0, log=lambda *a: None)
    assert {"ail_l", "ail_r"} <= set(mesh.control)
    (t,) = trim_equivalents(d)
    assert t["links"] == ["ail_l", "ail_r", 1.0, "ail_l", "alpha", 0.5]
    assert sorted(t["keys"]["trim_free"].split(", ")) == ["ail_r", "alpha"] and not t["unmapped"]
    # an acceleration cannot be followed, and it is said
    d = read_aero_deck(str(_write(tmp_path, "u.bdf", _plate(aero=_controls([(1, "ail_l", "URDD3", 1.0)], trims)))))
    assert any("AELINK ail_l -> URDD3" in u for u in trim_equivalents(d)[0]["unmapped"])


# ------------------------------------------------------------------------------------------------ fix 4 (GUST X0)
def test_gust_card_and_gust_x0_phase(tmp_path):
    from flaap.aero.gaf import AeroModel, AeroModes, gust_origin
    from flaap.launcher.gust_spec import gust_x0_value
    d = read_aero_deck(str(_write(tmp_path, "g.bdf", _plate(aero=_card("GUST", 1000, 1100, 0.0667, -0.4, 30.0)))))
    assert d.gusts == {1000: {"dload": 1100, "wg": 0.0667, "x0": -0.4, "v": 30.0}} and "GUST" not in d.skipped
    assert gust_x0_value({"gust_x0": "deck", "length_scale": 2.0}, d) == pytest.approx(-0.8)
    assert gust_x0_value({"gust_x0": "0.25"}) == 0.25 and gust_x0_value({}) is None
    mesh = build_mesh([Surface("w", (0.0, 0.0, 0.0), 0.3, (0.05, 1.0, 0.0), 0.2, nchord=3, nspan=4)], "symmetric")
    h = np.ones((mesh.n, 1))
    modes = AeroModes(h, np.zeros_like(h), h.copy(), ["plunge"])
    k, b = np.array([0.0, 0.2, 0.8]), 0.15
    t0 = AeroModel(mesh, modes, 0.3, b).table(k, gust=True)
    assert gust_origin(mesh) == 0.0
    mesh.gust_x0 = -0.4
    t1 = AeroModel(mesh, modes, 0.3, b).table(k, gust=True)
    # w_g(x, t) = w(t - (x - x0) / U): moving x0 upstream by 0.4 m delays the gust by 0.4 / U
    assert np.allclose(t1.Qg, t0.Qg * np.exp(-1j * k * 0.4 / b)[:, None], rtol=1e-10, atol=1e-14)
    assert np.allclose(t1.Q, t0.Q)


def test_gust_x0_preflight():
    base = ("model gust\nmode discrete\nstructure goland\nmach 0.0\ndensity 1.225\nvelocity 100\n"
            "gust_gradients 10, 10, 1\n")
    _, rep = resolve(parse_text(base + "gust_x0 -1.5\n"))
    assert not rep.has_errors()
    _, rep = resolve(parse_text(base + "gust_x0 upstream\n"))
    assert "CFG-GUST-019" in {x.code for x in rep.diagnostics if x.severity.name == "ERROR"}
    _, rep = resolve(parse_text(base + "gust_x0 deck\n"))
    assert "CFG-GUST-019" in {x.code for x in rep.diagnostics}


# ------------------------------------------------------------------------------------------------ fix 5 (SPLINE5)
def _case(tmp_path, name, deck_text, extra=""):
    from flaap.launcher.builder import build_case
    deck = _write(tmp_path, f"{name}.bdf", deck_text)
    vals, rep = resolve(parse_text(f"model flutter\nmode pk\nstructure nastran\nstructure_file {deck.as_posix()}\n"
                                   f"aero_deck {deck.as_posix()}\nnmodes 4\nmach 0.0\ndensity 1.225\n"
                                   f"velocities 5, 120, 24\nkmax 1.0\nnk 6\nplots false\n{extra}"))
    assert not rep.has_errors(), [x.message for x in rep.diagnostics]
    return build_case(vals, Path(tmp_path), log=lambda *a: None)


def test_spline5_equals_spline2_beam_spline(tmp_path):
    a = _case(tmp_path, "s2", _plate("SPLINE2"))
    b = _case(tmp_path, "s5", _plate("SPLINE5"))
    assert b.extra["aero_deck"].splines[0]["type"] == "SPLINE5" and not b.extra["aero_deck"].unsupported
    for k in ("h_c", "hx_c", "h_f"):
        x, y = np.asarray(getattr(a.modes, k)), np.asarray(getattr(b.modes, k))
        assert np.abs(x).max() > 0 and np.allclose(x, y, rtol=1e-12, atol=1e-14), k


def test_no_spline_at_all_stops(tmp_path):
    with pytest.raises(AeroDeckError, match="No box is splined"):
        _case(tmp_path, "none", _plate("none"))
    c = _case(tmp_path, "none2", _plate("none"), "unsupported_cards ignore\n")       # runs, loudly warned
    assert np.abs(np.asarray(c.modes.h_c)).max() == 0.0
