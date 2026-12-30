"""TRIM URDDi / ROLL / PITCH / YAW are taken along the AEROS RCSID axes (validation/research/run_2026-12-14/fix_urdd3).

Nastran gives the rigid-body trim variables in the reference frame RCSID (the f06 'TRANSFORMATION FROM BASIC TO
REFERENCE COORDINATES': aerobeam / HA144 x forward, z down -> a pull-up has URDD3 < 0; N2A BWB RCSID = basic, z up
-> URDD3 > 0).  The same physical trim written once with an RCSID x forward / z down and once with RCSID = basic
(x aft, z up) must give the same FLAAP trim keys; an oblique RCSID leaves its variables unmapped."""
import types

import numpy as np
import pytest

from flaap.io.nastran_aero import read_aero_deck, rcsid_signs, trim_equivalents

LABELS = ("ANGLEA", "URDD2", "URDD3", "URDD4", "URDD5", "URDD6", "ROLL", "PITCH", "YAW")


def _fld(x):
    s = x if isinstance(x, str) else (str(x) if isinstance(x, int) else f"{x:.6g}")
    if not isinstance(x, (str, int)) and "." not in s and "e" not in s:
        s += "."
    assert len(s) <= 8, s
    return s.ljust(8)


def _card(name, *fields):
    f = list(fields)
    out = [name.ljust(8) + "".join(_fld(x) for x in f[:8])]
    f = f[8:]
    while f:
        out.append(" " * 8 + "".join(_fld(x) for x in f[:8]))
        f = f[8:]
    return out


def _deck(tmp_path, name, rcsid_card, rcsid, trim, extra=(), head=()):
    """One CAERO1 wing (x aft, z up basic), AEROS with RCSID, the AESTAT labels and one TRIM card."""
    L = [*head, "BEGIN BULK", *extra, *_card("AEROS", 0, rcsid, 0.3, 2.0, 0.6, 0),
         *_card("PAERO1", 1000), *_card("CAERO1", 1000, 1000, 0, 4, 2, "", "", 1,
                                         0.0, -1.0, 0.0, 0.3, 0.0, 1.0, 0.0, 0.3)]
    L += rcsid_card
    for i, lab in enumerate(LABELS):
        L += _card("AESTAT", 501 + i, lab)
    pairs = [x for kv in trim.items() for x in kv]
    L += _card("TRIM", 1, 0.3, 1000.0, *pairs[:4], "", *pairs[4:])       # field 9 = AEQR (blank: 1.0)
    p = tmp_path / name
    p.write_text("\n".join(L + ["ENDDATA"]) + "\n", encoding="utf-8")
    return read_aero_deck(str(p))


# x forward, y right, z down (origin x = 0.1): z axis through (0.1, 0, -1), xz-plane point (-0.9, 0, 0)
STD = _card("CORD2R", 100, 0, 0.1, 0.0, 0.0, 0.1, 0.0, -1.0, -0.9, 0.0, 0.0)
# the same physical case: load factor +2 (up), roll acceleration right wing down, yaw nose right, pitch nose up,
# roll rate right wing down, yaw rate nose right, lateral acceleration to the right
TRIM_STD = {"URDD3": -2.0, "URDD2": 0.3, "URDD4": 0.5, "URDD5": 0.4, "URDD6": 0.2,
            "ROLL": 0.1, "PITCH": 0.05, "YAW": 0.02}
TRIM_UP = {"URDD3": 2.0, "URDD2": 0.3, "URDD4": -0.5, "URDD5": 0.4, "URDD6": -0.2,
           "ROLL": -0.1, "PITCH": 0.05, "YAW": -0.02}


def test_rcsid_z_down_and_z_up_give_the_same_trim(tmp_path):
    a = _deck(tmp_path, "std.bdf", STD, 100, TRIM_STD)
    b = _deck(tmp_path, "up.bdf", [], 0, TRIM_UP)
    assert np.allclose(a.refs["rcsid_axes"], np.diag([-1.0, 1.0, -1.0]))
    assert np.allclose(b.refs["rcsid_axes"], np.eye(3))
    (ta,), (tb,) = trim_equivalents(a, velocity=50.0), trim_equivalents(b, velocity=50.0)
    assert not ta["unmapped"] and not tb["unmapped"]
    ka, kb = ta["keys"], tb["keys"]
    assert ka == kb
    # aero cards alone without AUNITS: URDD2 / URDD3 in g; the angular ones in rad/s^2
    assert ka["nz"] == pytest.approx(2.0) and ka["ny"] == pytest.approx(0.3)
    assert ka["roll_accel"] == pytest.approx(np.degrees(0.5)) and ka["yaw_accel"] == pytest.approx(np.degrees(0.2))
    assert ka["pitch_accel"] == pytest.approx(np.degrees(0.4))
    toks = ka["trim_fixed"].replace(",", "").split()
    fixed = dict(zip(toks[::2], map(float, toks[1::2])))
    assert fixed["roll_rate"] == pytest.approx(np.degrees(0.1 * 2 * 50.0 / 2.0))       # p b / 2V, b = REFB 2
    assert fixed["pitch_rate"] == pytest.approx(np.degrees(0.05 * 2 * 50.0 / 0.3))     # q c / 2V, c = REFC 0.3
    assert fixed["yaw_rate"] == pytest.approx(np.degrees(0.02 * 2 * 50.0 / 2.0))
    assert ka["trim_free"] == "alpha"
    # the x forward / z down deck needs no note; the z-up deck states the mapping used
    assert not any(n.startswith("AEROS RCSID") for n in ta["notes"])
    note = [n for n in tb["notes"] if n.startswith("AEROS RCSID")]
    assert note and "nz = +URDD3" in note[0] and "roll_rate = -ROLL" in note[0] and "pitch_rate = +PITCH" in note[0]


def test_aunits_decides_the_unit_of_the_load_factor(tmp_path):
    """Nastran divides URDDi by PARAM AUNITS (default 1.0): g only with 1/g; aero cards alone do not say."""
    def nz(name, val, extra=(), head=()):
        t, = trim_equivalents(_deck(tmp_path, name, STD, 100, {**TRIM_STD, "URDD3": val}, extra, head), velocity=50.0)
        return t["keys"]["nz"], [n for n in t["notes"] if "AUNITS" in n]
    run = ["SOL 144", "CEND"]
    assert nz("a.bdf", -9.80665, head=run)[0] == pytest.approx(1.0, rel=1e-5)          # default 1.0: m/s^2
    v, note = nz("b.bdf", -1.0, head=run)
    assert v == pytest.approx(1.0 / 9.80665) and "default 1.0" in note[0]
    v, note = nz("c.bdf", -1.0, extra=["PARAM,AUNITS,.101972"])                         # 1/g
    assert v == pytest.approx(1.0, rel=1e-5) and not note
    v, note = nz("d.bdf", -2.5, extra=["PARAM,AUNITS,1.0"])                             # stated: m/s^2
    assert v == pytest.approx(2.5 / 9.80665) and not note
    v, note = nz("e.bdf", -9.80665)                                                     # cards alone, above 9
    assert v == pytest.approx(1.0, rel=1e-5) and "acceleration" in note[0]
    v, note = nz("f.bdf", -2.5)
    assert v == 2.5 and "load factor" in note[0]


def test_deck_trim_passes_the_same_keys_and_states_the_mapping(tmp_path):
    from flaap.launcher.trim_routes import _deck_trim
    out_w = []
    for name, card, rc, trim in (("std.bdf", STD, 100, TRIM_STD), ("up.bdf", [], 0, TRIM_UP)):
        d = _deck(tmp_path, name, card, rc, trim)
        out = types.SimpleNamespace(summary={}, lines=[])
        out.log = lambda *a, o=out: o.lines.append(" ".join(map(str, a)))
        case = types.SimpleNamespace(extra={"aero_deck": d}, mach=0.3)
        w = _deck_trim(out, {"aero_deck_trim": 1}, case, V=50.0, rho=0.8)
        out_w.append((w, out.summary))
    (wa, sa), (wb, sb) = out_w
    assert wa == wb
    assert "aero_deck_trim_rcsid_mapping" not in sa and "nz = +URDD3" in sb["aero_deck_trim_rcsid_mapping"]


def test_oblique_rcsid_leaves_its_variables_unmapped(tmp_path):
    # RCSID rotated 30 deg about the basic x axis: y and z oblique, x = aero x
    c, s = np.cos(np.radians(30.0)), np.sin(np.radians(30.0))
    obl = _card("CORD2R", 100, 0, 0.0, 0.0, 0.0, 0.0, -s, c, 1.0, 0.0, 0.0)
    d = _deck(tmp_path, "obl.bdf", obl, 100, {"URDD3": 1.0, "URDD4": 0.5})
    signs, why_y, standard, _ = rcsid_signs(d)
    assert signs["URDD4"][0] == -1.0 and signs["URDD3"][0] is None and why_y and not standard
    (t,) = trim_equivalents(d)
    un = "; ".join(t["unmapped"])
    assert "URDD3 = 1" in un and "not parallel" in un and "ANGLEA" in un
    assert t["keys"]["roll_accel"] == pytest.approx(-np.degrees(0.5))
