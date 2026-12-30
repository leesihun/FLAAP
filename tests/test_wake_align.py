"""Span divisions behind another surface (key align_wakes, ``flaap.aero.wake_align``) and the control points of narrow
supersonic boxes: loads that must not depend on the box counts."""
import numpy as np
import pytest

from flaap.aero.gaf import AeroModel, rigid_aero_modes
from flaap.aero.supersonic_panel import panel_mesh, zona7_gaf_table
from flaap.aero.wake_align import align, crossing, divisions
from flaap.aero.wake_check import near_wake_boxes
from flaap.geometry import Surface, build_mesh
from flaap.launcher.builder import build_case
from flaap.launcher.main import preflight

ROWS = """model flutter
mode gaf
structure goland
aero_method {am}
mach {mach}
symmetry symmetric
surface1 wing, 0, 0, 0, 1.0, 0.0, 2.0, 0, 1.0, 6, {nw}
surface2 tail, 3.0, 0, 0, 0.6, 3.0, 1.0, 0, 0.6, 4, {nt}
k_list 0.0, 0.1
"""


def _surfaces(nw=10, nt=8, **tail):
    return [Surface("wing", (0, 0, 0), 1.0, (0, 2.0, 0), 1.0, nchord=6, nspan=nw),
            Surface("tail", (3.0, 0, 0), .6, (3.0, 1.0, 0), .6, nchord=4, nspan=nt, **tail)]


def test_divisions_follow_the_lines_and_keep_the_control_ends():
    assert divisions([.2, .4, .6, .8], 4) == pytest.approx([0, .2, .4, .6, .8, 1])
    assert divisions([0, .3, .6, .9], 3) == pytest.approx([0, .3, .6, 1])             # no sliver at the tip
    assert divisions([0, 1], 3) is None
    got = divisions(np.arange(1, 8) / 7.3, 7, (.45, .8))
    assert {.45, .8} <= set(got) and np.all(np.diff(got) > 0)
    # narrow strips in front: an odd number of them per box, so no line runs through the middle of a box
    d = np.array(divisions(np.arange(31) / 30, 10))
    mid = .5 * (d[1:] + d[:-1]) * 30
    assert np.abs(mid - np.round(mid)).min() > .4 and len(d) == 11


def test_align_moves_the_tail_only_and_only_when_needed():
    s = _surfaces()                                                                  # tail strips .125, wing strips .2
    assert near_wake_boxes(build_mesh(s, "symmetric"))
    assert align(s, "symmetric", log=lambda *_: None) == ["tail"]
    assert not near_wake_boxes(build_mesh(s, "symmetric"))
    assert s[0].nspan == 10 and s[1].span_spacing == pytest.approx([0, .2, .4, .6, .8, 1])
    fits = _surfaces(10, 5)
    assert align(fits, "symmetric", always=True, log=lambda *_: None) == []
    given = _surfaces()
    assert align(given, "symmetric", always=True, given=("tail",), log=lambda *_: None) == [] and given[1].nspan == 8
    high = _surfaces()
    high[1] = Surface("tail", (3.0, 0, 1.), .6, (3.0, 1.0, 1.), .6, nchord=4, nspan=8)   # far above the wake
    assert crossing(high, 1).size == 0 and align(high, "symmetric", always=True, log=lambda *_: None) == []


@pytest.mark.parametrize("mach", [0.5, 1.6])
def test_tail_load_does_not_depend_on_the_box_counts(mach):
    """Lift of the tail behind the wing, span boxes of the tail 5 to 9."""
    def lift(nt, matched):
        s = _surfaces(10, nt)
        if matched:
            align(s, "symmetric", log=lambda *_: None)
        m = build_mesh(s, "symmetric")
        m = panel_mesh(m, "auto", mach=mach) if mach > 1 else m
        modes = rigid_aero_modes(m, 0., ("pitch",))
        tab = (zona7_gaf_table(m, modes, mach, 1., [0.], gust=False, keep_cp=True) if mach > 1 else
               AeroModel(m, modes, mach, 1.).table([0.], gust=False, keep_cp=True))
        cp = np.asarray(tab.cp)[0, :, 0].real
        t = m.surface_id == 1
        return float((cp * m.area)[t].sum())
    base = lift(5, True)
    got = [lift(n, True) for n in (6, 7, 8, 9)]
    assert np.allclose(got, base, rtol=.04)
    assert max(abs(lift(n, False) / base - 1) for n in (6, 7, 8, 9)) > (.1 if mach < 1 else .03)


def test_narrow_supersonic_boxes_give_a_smooth_pressure():
    """beta x width / chord 0.4 to 0.9: control points at mid chord made the pressure alternate and grow downstream."""
    for ns in (20, 30, 40):
        m = panel_mesh(build_mesh([Surface("w", (0, 0, 0), 1., (0, 1., 0), 1., nchord=30, nspan=ns)], "symmetric"),
                       "auto", mach=np.sqrt(2.0) if ns < 40 else 1.2)
        cp = np.asarray(zona7_gaf_table(m, rigid_aero_modes(m, 0., ("pitch",)), m.panel_mach, 1., [0.], gust=False,
                                        keep_cp=True).cp)[0, :, 0].real
        root = np.abs(cp[m.strip_id == m.strip_id[0]])
        beta = np.sqrt(m.panel_mach ** 2 - 1)
        assert np.allclose(root[2:12], 4 / beta, rtol=.06) and root.max() < 1.2 * 4 / beta


def _config(tmp_path, extra="", am="dlm", mach=.5, nw=10, nt=8):
    f = tmp_path / "config_w.txt"
    f.write_text(ROWS.format(am=am, mach=mach, nw=nw, nt=nt) + extra, encoding="utf-8")
    return f


@pytest.mark.parametrize("am,mach", [("dlm", .5), ("zona7", 1.6), ("sonic", 1.0)])
def test_key_align_wakes(tmp_path, am, mach):
    def case(extra):
        pc, v, rep = preflight(_config(tmp_path, extra, am, mach))
        codes = {d.code for d in rep.diagnostics}
        assert not rep.has_errors(), codes
        said = []
        c = build_case(v, tmp_path, need_modes=False, log=said.append)
        return c.mesh.surfaces[1].nspan, "CFG-MESH-005" in codes, "\n".join(map(str, said))
    n, warned, said = case("")
    assert (n, warned) == (5, False) and "align_wakes: tail" in said
    n, warned, said = case("align_wakes no\n")
    assert (n, warned) == (8, True) and "trailing" in said
    n, warned, _ = case("span_spacing1 tail, " + ", ".join(f"{i / 8:g}" for i in range(9)) + "\n")
    assert (n, warned) == (8, True)                                                 # a division of the user stays
    assert case("align_wakes yes\n")[0] == 5


def test_align_wakes_value_is_checked(tmp_path):
    _, _, rep = preflight(_config(tmp_path, "align_wakes maybe\n"))
    assert any(d.code == "CFG-VALUE-001" and d.field == "align_wakes" for d in rep.diagnostics)
