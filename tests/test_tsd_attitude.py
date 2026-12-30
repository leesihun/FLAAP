"""TSD regions in any attitude: dihedral, vertical tail, left wing, full-span and antisymmetric models.

Consistency checks only: the same wing laid out in another direction, or the same aircraft modelled as one half or as
two, must give the same generalized forces.  There is no outside reference here.
"""
from pathlib import Path

import numpy as np
import pytest

from flaap.aero.gaf import AeroModel, AeroModes
from flaap.aero.tsd import TSDSolver
from flaap.aero.tsd_coupling import interact
from flaap.aero.tsd_lifting import LiftingTSDSolver
from flaap.aero.tsd_region import frame, region
from flaap.aero.tsd_transfer import add_increment
from flaap.geometry import Surface, build_mesh
from flaap.launcher.builder import tsd_thickness

GRID = dict(nchord=14, nspan=6, nz=12, root_wall=True)
MACH, BREF, K = 0.88, 0.5, [0.15]
SPAN = 2.0


def surface(name="w", angle=0.0, y0=0.0, z0=0.0, left=False, **kw):
    a = np.radians(angle)
    s = -1.0 if left else 1.0
    return Surface(name, (0.0, s * y0, z0), 1.0, (0.5, s * (y0 + SPAN * np.cos(a)), z0 + SPAN * np.sin(a)), 0.6,
                   nchord=6, nspan=8, **kw)


class Case:
    def __init__(self, surfaces, symmetry, shapes, gust_dir=None):
        """``shapes``: functions of (x, distance from the root, surface number) -> motion and slope along the normal."""
        self.mesh = m = build_mesh(surfaces, symmetry)
        if gust_dir is not None:
            m.gust_dir = np.asarray(gust_dir, float)
        root = np.array([s.root_le for s in surfaces], float)[m.surface_id]

        def at(p):
            d = np.hypot(p[:, 1] - root[:, 1], p[:, 2] - root[:, 2])
            return [np.stack(np.broadcast_arrays(*f(p[:, 0], d, m.surface_id)), axis=1) for f in shapes]
        c, f = at(m.colloc), at(m.force_point)
        self.modes = AeroModes(np.stack([v[:, 0] for v in c], 1), np.stack([v[:, 1] for v in c], 1),
                               np.stack([v[:, 0] for v in f], 1), [f"m{i}" for i in range(len(shapes))])
        self.mach, self.bref, self.extra = MACH, BREF, {}


SHAPES = [lambda x, d, i: (d ** 2, 0.0), lambda x, d, i: (-(x - 0.3) * d, -d)]


def solve(surfaces, symmetry="none", shapes=SHAPES, regions=(0,), coupled=True, gust_dir=None, alpha=1.0, beta=0.0):
    case = Case(surfaces, symmetry, shapes, gust_dir)
    model = AeroModel(case.mesh, case.modes, MACH, BREF)
    tab = model.table(np.array(K), gust=True, keep_cp=True)
    linear = np.array(tab.Q[0]), np.array(tab.Qg[0])
    patches = []
    for i in regions:
        r = region(case.mesh, i)
        s = LiftingTSDSolver(r.surface, MACH, tsd_thickness("naca0006"), alpha_deg=r.frame.incidence(alpha, beta),
                             verbose=False, **GRID)
        ref = TSDSolver(r.surface, MACH, None, verbose=False, **GRID)
        s.steady()
        ref.steady()
        patches.append((i, s, ref))
    if coupled:
        interact(case, tab, model, patches)
    else:
        add_increment(case, tab, patches[0][0], patches[0][1], GRID)
    return np.array(tab.Q[0]), np.array(tab.Qg[0]), linear


def close(a, b, tol=1e-6):
    assert abs(a - b).max() <= tol * abs(b).max()


@pytest.mark.parametrize("coupled", [True, False])
def test_a_fin_is_a_wing_on_its_side(coupled):
    flat = solve([surface(y0=0.5)], coupled=coupled, alpha=0.0)
    fin = solve([surface(angle=90.0, z0=0.3)], coupled=coupled, gust_dir=(0.0, -1.0, 0.0))
    assert abs(flat[0] - flat[2][0]).max() > 0.02 * abs(flat[0]).max()          # the correction is not nothing
    close(fin[0], flat[0])
    close(fin[1], flat[1])


def test_sideslip_loads_a_fin_like_incidence_a_wing():
    """The normal of an upward fin points left: wind from the right loads it like alpha a wing."""
    fin, _, _ = solve([surface(angle=90.0)], beta=1.0)
    wing, _, _ = solve([surface(y0=3.0)], alpha=1.0)              # away from y = 0, no mirror image
    symmetric, _, _ = solve([surface(angle=90.0)])                # alpha alone leaves the fin unloaded
    assert abs(fin - symmetric).max() > 1e-3 * abs(fin).max()
    close(fin, wing)
    other, _, _ = solve([surface(angle=90.0)], beta=-1.0)         # the other side: the same small-motion loads
    close(other, fin)


def test_sideslip_sign_with_dihedral():
    from flaap.aero.tsd_region import frame
    right, left = frame([surface(angle=10.0)]), frame([surface(angle=10.0, left=True)])
    assert right.incidence(0.0, 1.0) == pytest.approx(np.sin(np.radians(10.0)))        # wind from the right lifts
    assert left.incidence(0.0, 1.0) == pytest.approx(-np.sin(np.radians(10.0)))        # the right wing, not the left
    assert right.incidence(2.0) == left.incidence(2.0) == pytest.approx(2.0 * np.cos(np.radians(10.0)))


@pytest.mark.parametrize("coupled", [True, False])
def test_a_fin_takes_no_vertical_gust(coupled):
    fin = solve([surface(angle=90.0)], coupled=coupled)
    assert abs(fin[1]).max() < 1e-9 * abs(fin[0]).max()


def test_a_wing_with_dihedral_alone():
    """Free of any neighbour the wing answers a gust along its normal and an incidence normal to it."""
    flat = solve([surface(y0=0.5)], alpha=np.cos(np.radians(30.0)))
    up = solve([surface(angle=30.0, y0=0.5)])
    close(up[0], flat[0])
    close(up[1], flat[1] * np.cos(np.radians(30.0)))


def test_left_wing_equals_right_wing():
    right = solve([surface(angle=5.0, y0=0.5, incidence=0.8)])
    left = solve([surface(angle=5.0, y0=0.5, left=True, incidence=0.8)])
    close(left[0], right[0])
    close(left[1], -right[1])                              # its normal points down, the gust still up


@pytest.mark.parametrize("angle", [0.0, 6.0])
def test_full_span_equals_its_half_models(angle):
    pair = [surface("r", angle), surface("l", angle, left=True)]
    # motions along the normals: upward on both sides is + on the right, - on the left
    both = [lambda x, d, i, f=f, s=s: tuple(np.where(i == 0, 1.0, -s) * v for v in f(x, d, i))
            for s in (1.0, -1.0) for f in SHAPES]
    Q, _, _ = solve(pair, "none", both, regions=(0, 1))
    sym = solve(pair[:1], "symmetric")
    anti = solve(pair[:1], "antisymmetric")
    close(Q[:2, :2], 2 * sym[0], 1e-5)
    close(Q[2:, 2:], 2 * anti[0], 1e-5)
    assert abs(Q[:2, 2:]).max() < 1e-6 * abs(Q).max()
    assert abs(anti[0] - sym[0]).max() > 0.05 * abs(sym[0]).max()


def test_small_dihedral_is_a_small_change():
    flat = solve([surface()], "symmetric")
    up = solve([surface(angle=1.0)], "symmetric")
    close(up[0], flat[0], 0.01)


def test_refused_layouts():
    with pytest.raises(ValueError, match="across the plane"):
        frame([Surface("t", (0, -1, 0), 1.0, (0, 1, 0), 1.0)])
    with pytest.raises(ValueError, match="from its tip to its root"):
        frame([Surface("t", (0, -2, 0), 1.0, (0, -1, 0), 1.0)])
    with pytest.raises(ValueError, match="another dihedral"):
        frame([surface(), Surface("o", (0.5, 2.0, 0.0), 0.6, (0.7, 3.0, 0.5), 0.4)])
    with pytest.raises(ValueError, match="tsd_interaction true"):
        solve([surface()], "antisymmetric", coupled=False)


def test_cranked_fin_and_flow_points():
    inner = Surface("a", (0, 0, 1.0), 1.0, (0.25, 0, 2.0), 0.8)
    outer = Surface("b", (0.25, 0, 2.0), 0.8, (0.7, 0, 3.0), 0.4)
    f = frame([outer, inner])
    assert f.surface.name == "a+b" and f.vertical and not f.identity
    assert np.allclose(f.surface.breaks[:, 0], [0, 1, 2])
    assert np.allclose(f.local([0.3, 0.2, 2.5]), [0.3, 1.5, -0.2])                # the normal of an upward fin is -y


@pytest.mark.parametrize("change, count", [
    ({}, 0),
    ({"tsd_increment": None}, 1),                                                 # sideslip of no surface
    ({"symmetry": "antisymmetric"}, 1),                                           # half model
])
def test_sideslip_settings_are_checked(change, count):
    from flaap.launcher.parser import parse_text
    from flaap.launcher.specs import resolve
    cfg = Path(__file__).resolve().parents[1] / "configs/flutter/ex48/config_ttail_tsd_increment.txt"
    change = {"tsd_beta": "2", **change}
    rows = [r for r in cfg.read_text(encoding="utf-8").splitlines() if r.split()[:1] and r.split()[0] not in change]
    rows += [f"{k} {x}" for k, x in change.items() if x is not None]
    _, report = resolve(parse_text("\n".join(rows), source=cfg))
    found = [d for d in report.diagnostics if d.code == "CFG-TSD-019"]
    assert len(found) == count, [d.message for d in report.diagnostics]
    assert all(d.field == "tsd_beta" and d.hint for d in found)


def test_t_tail_through_the_launcher(tmp_path):
    """Fin and both tailplane halves, coupled; flutter/ex38 with thickness at Mach 0.8."""
    from flaap.io.results_txt import read_result
    from flaap.launcher import run_config
    root = Path(__file__).resolve().parents[1] / "configs/flutter/ex38"
    text = (root / "config_ttail_pk.txt").read_text(encoding="utf-8")
    tail = "surface2     tail, 0.2, -0.8, 1.0, 0.4, 0.2, 0.8, 1.0, 0.4, 7, 16\n"
    assert tail in text
    text = (text.replace(tail, "surface2     right, 0.2, 0.0, 1.0, 0.4, 0.2, 0.8, 1.0, 0.4, 7, 8\n"
                               "surface3     left, 0.2, 0.0, 1.0, 0.4, 0.2, -0.8, 1.0, 0.4, 7, 8\n")
            .replace("ttail.bdf\n", f"{(root / 'ttail.bdf').as_posix()}\n", 1).replace("mach         0.0", "mach         0.8")
            .replace("nk           12", "nk           5"))
    text = "\n".join(r for r in text.splitlines() if not r.startswith(("structure_file", "output_dir")))
    text += (f"\nstructure_file {(root / 'ttail.bdf').as_posix()}\ntsd_increment fin,right,left\ntsd_interaction true\n"
             "tsd_thickness naca0008\ntsd_nx 14\ntsd_ny 7\ntsd_nz 12\n")
    p = tmp_path / "t.txt"
    p.write_text(text, encoding="utf-8")
    run_config(str(p), output_dir=str(tmp_path / "o"), verbose=False)
    r = read_result(tmp_path / "o" / "results.txt")
    assert r["status"] == "ok", r.get("error")
    log = (tmp_path / "o" / "log.txt").read_text(encoding="utf-8")
    assert "TSD region fin: 90 deg to the horizontal" in log
