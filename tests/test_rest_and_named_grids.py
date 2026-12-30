"""Surfaces at rest (attachN none) and grids that only a key or a spline card names (RBE3 reference grids, fixed grids
without an element).  Consistency checks: no reference data."""
import numpy as np
import pytest

from flaap.launcher import parse_text, resolve
from test_nastran_aero_deck_fixes import _card, _plate, _write

QUIET = dict(log=lambda *a: None)


def _errors(rep):
    return [d.message for d in rep.diagnostics if d.severity.name == "ERROR"]


def _build(folder, text):
    from flaap.launcher.builder import build_case
    v, rep = resolve(parse_text(text, folder / "c.txt"))
    assert not _errors(rep), _errors(rep)
    return build_case(v, folder, **QUIET)


def _plate_case(folder, rows, scope):
    return _build(folder, "model flutter\nmode pk\nstructure plate\nplate_root_le 0, 0, 0\nplate_root_chord 0.5\n"
                  "plate_tip_le 0, 1.0, 0\nplate_tip_chord 0.5\nplate_nchord 4\nplate_nspan 8\nthickness 0.003\n"
                  f"nmodes 4\nmach 0.0\nspline_scope {scope}\nplots false\n"
                  "surface1 wing, 0, 0, 0, 0.5, 0, 1.0, 0, 0.5, 4, 6\n" + rows)


@pytest.mark.parametrize("scope", ["global", "surface"])
def test_surface_at_rest(tmp_path, scope):
    """An upright fin at rest has no motion in any mode; the wing is splined as if the fin was not there."""
    a = _plate_case(tmp_path, "", scope)
    b = _plate_case(tmp_path, "surface2 fin, 0.3, 1.0, 0.0, 0.2, 0.4, 1.0, 0.3, 0.1, 2, 2\nattach1 none, fin\n", scope)
    w = b.mesh.surface_id == 0
    n = a.modal.omega.size
    for k in ("h_c", "hx_c", "h_f"):
        x, y = np.asarray(getattr(a.modes, k))[:, :n], np.asarray(getattr(b.modes, k))[:, :n]
        assert np.abs(x).max() > 0 and np.allclose(y[w], x, rtol=1e-9, atol=1e-12), k
        assert not y[~w].any(), k


def test_loads_on_a_surface_at_rest_stay_off_the_structure(tmp_path):
    from flaap.nodal_loads import nodal_forces
    c = _plate_case(tmp_path, "surface2 fin, 0.3, 1.0, 0.0, 0.2, 0.4, 1.0, 0.3, 0.1, 2, 2\nattach1 none, fin\n", "global")
    fin = c.mesh.surface_id == 1
    assert not np.abs(nodal_forces(c, np.where(fin, 1.0, 0.0), 100.0)).max() > 1e-12
    F = nodal_forces(c, np.where(fin, 0.0, 1.0), 100.0)
    assert F[:, 2].sum() == pytest.approx(100.0 * 0.5, rel=1e-9)          # q S of the wing


def _deck_case(folder, name, text, extra=""):
    d = _write(folder, f"{name}.bdf", text)
    return _build(folder, f"model flutter\nmode pk\nstructure nastran\nstructure_file {d.as_posix()}\nnmodes 4\n"
                  "mach 0.0\ndensity 1.225\nvelocities 5, 120, 24\nkmax 1.0\nnk 6\nplots false\n" + extra)


def _with(text, *cards):
    return text.replace("ENDDATA", "\n".join(ln for c in cards for ln in c) + "\nENDDATA")


def test_spline_card_on_grids_without_an_element(tmp_path):
    """SET1 grids that hang on an RBE3 only, or that are fixed and have no element, serve the spline like the
    structural grids at the same points."""
    base = _plate()                                                    # SET1 50: 110, 122, 130, 142
    set1 = "\n".join(_card("SET1", 50, 110, 122, 130, 142))
    assert set1 in base
    ref = _with(base.replace(set1, "\n".join(_card("SET1", 50, 100, 110, 122, 130, 142))))
    new = _with(base.replace(set1, "\n".join(_card("SET1", 50, 901, 110, 900, 130, 142))),
                _card("GRID", 900, "", 0.3, 0.5, 0.0), _card("RBE3", 90, "", 900, 123456, 1.0, 123456, 122),
                _card("GRID", 901, "", 0.0, 0.0, 0.0), _card("SPC1", 1, 123456, 901))
    a, b = (_deck_case(tmp_path, n, t, f"aero_deck {(tmp_path / n).as_posix()}.bdf\n") for n, t in (("a", ref), ("b", new)))
    assert {900, 901} <= set(int(g) for g in b.modal.node_ids)
    assert b.modal.omega == pytest.approx(a.modal.omega, rel=1e-9)
    s = np.sign((a.modes.h_c * b.modes.h_c).sum(0))                    # the sign of a mode is free
    assert np.abs(a.modes.h_c).max() > 0 and np.allclose(a.modes.h_c, b.modes.h_c * s, rtol=1e-6, atol=1e-8)


def test_named_grid_carries_a_surface_but_not_the_wing_spline(tmp_path):
    """A fin attached to an RBE3 reference grid above the wing follows that grid; the automatic wing spline does not
    pick the grid up."""
    text = _with(_plate("none"), _card("GRID", 900, "", 0.15, 1.0, 0.4),
                 _card("RBE3", 90, "", 900, 123456, 1.0, 123456, 141))
    wing = "surface1 wing, 0, 0, 0, 0.3, 0, 1.0, 0, 0.3, 4, 6\n"
    a = _deck_case(tmp_path, "a", text, wing)
    b = _deck_case(tmp_path, "b", text, wing + "surface2 pod, 0.1, 1.0, 0.4, 0.1, 0.1, 1.2, 0.4, 0.1, 2, 2\nattach1 900, pod\n")
    assert 900 not in a.modal.node_ids and 900 in b.modal.node_ids
    w = b.mesh.surface_id == 0
    s = np.sign((a.modes.h_c * b.modes.h_c[w]).sum(0))
    assert np.allclose(a.modes.h_c, b.modes.h_c[w] * s, rtol=1e-6, atol=1e-8)
    j = int(np.where(b.modal.node_ids == 900)[0][0])
    n = b.modal.omega.size
    u = b.modal.shapes[j, :3] + np.cross(b.modal.shapes[j, 3:].T[None], (b.mesh.colloc[~w] - b.modal.nodes[j])[:, None]).transpose(0, 2, 1)
    assert np.allclose(np.einsum("bim,bi->bm", u, b.mesh.normal[~w]), b.modes.h_c[~w][:, :n])


def test_carry_through_piece_moves_with_its_fin():
    """Shipped example flutter/ex59: the pieces that body_carry auto adds between the two fins of the store move with
    the fins (one rigid body on grid 203), not with the wing nodes above them; the root piece is at rest."""
    from pathlib import Path
    folder = Path(__file__).resolve().parents[1] / "configs/flutter/ex59"
    c = _build(folder, (folder / "config_store_fins_fixed_root.txt").read_text(encoding="utf-8"))
    names = [sf.name for sf in c.mesh.surfaces]
    assert {"fin_out_carry", "fin_in_carry"} <= set(names)
    sid, xyz = np.asarray(c.mesh.surface_id), np.asarray(c.mesh.colloc)
    h = np.asarray(c.modes.h_c) * np.sign(np.asarray(c.mesh.normal)[:, 2])[:, None]      # upward motion
    of = lambda *n: np.isin(sid, [names.index(x) for x in n])                            # noqa: E731
    fins, carry = of("fin_out", "fin_in"), of("fin_out_carry", "fin_in_carry")
    plane = np.c_[np.ones(len(xyz)), xyz[:, :2]]
    fit = np.linalg.lstsq(plane[fins], h[fins], rcond=None)[0]
    top = np.abs(h[fins]).max(axis=0)
    assert (top > 0).all()
    assert (np.abs(h[carry] - plane[carry] @ fit).max(axis=0) < 1e-9 * top).all()
    assert not h[of("root")].any()
