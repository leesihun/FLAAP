"""Steady flow of the TSD taken from a file (tsd_mean_file) and TSD regions that start at a body side or are cranked.

Consistency checks only: the flow files are written by FLAAP's own steady solver.  There is no outside reference here.
"""
from pathlib import Path

import numpy as np
import pytest

from flaap.aero.tsd_background import BackgroundError, FlowField, Placement, apply, field_of, read_field, write_field
from flaap.aero.tsd_lifting import LiftingTSDSolver
from flaap.geometry import Surface
from flaap.io import plot3d
from flaap.launcher import run_config
from flaap.launcher.builder import tsd_thickness
from flaap.launcher.parser import parse_text
from flaap.launcher.specs import resolve

ROOT = Path(__file__).resolve().parents[1]
GRID = dict(nchord=16, nspan=6, nz=12)
MACH = 0.88


def wing(y0=0.0, z0=0.0):
    return Surface("w", (0.0, y0, z0), 1.0, (0.5, y0 + 2.0, z0), 0.6, nchord=6, nspan=8)


def modes(y0=0.0):
    return [lambda x, y: (np.ones_like(x), 0 * x), lambda x, y: ((y - y0) ** 2 * np.ones_like(x), 0 * x),
            lambda x, y: (-(x - 0.3), -1 + 0 * x)]


def solve(y0=0.0, z0=0.0, alpha=1.0, **kw):
    s = LiftingTSDSolver(wing(y0, z0), MACH, tsd_thickness("naca0006"), alpha_deg=alpha, **GRID, **kw)
    s.steady()
    return s


def forces(s, y0=0.0):
    return s.generalized_forces(0.2, 0.5, modes(y0), gust=True)


def from_flow(fld, y0=0.0, z0=0.0, **kw):
    s = LiftingTSDSolver(wing(y0, z0), MACH, None, **GRID, **kw)
    return s, apply(s, fld)


def gap(a, b):
    return abs(a - b).max() / abs(b).max()


@pytest.fixture(scope="module")
def direct():
    s = solve()
    return s, forces(s), field_of(s)


def local_mach2(s, phi_x):
    return s.mach ** 2 + s.beta_x * phi_x


def test_round_trip_keeps_lift_and_unsteady_forces(direct, tmp_path):
    s, q, fld = direct
    write_field(tmp_path / "f.txt", fld, "made by a test")
    b, info = from_flow(read_field(tmp_path / "f.txt"))
    assert info["uncovered"] == 0 and not info["symmetric"]
    assert b.mean_flow.CL == pytest.approx(s.mean_flow.CL, rel=1e-4)
    qb = forces(b)
    assert gap(qb[0], q[0]) < 1e-5 and gap(qb[1], q[1]) < 1e-5


def test_the_flow_matters(direct):
    flat = LiftingTSDSolver(wing(), MACH, None, **GRID)
    flat.steady()
    assert gap(forces(flat)[0], direct[1][0]) > 0.03


def test_local_mach_number_gives_the_same_flow(direct):
    s, q, fld = direct
    m = np.sqrt(local_mach2(s, fld.value))
    b, _ = from_flow(FlowField(MACH, fld.points, m, "mach", "m"))
    assert gap(forces(b)[0], q[0]) < 1e-5


def test_pressure_coefficient_gives_the_same_flow(direct):
    s, q, fld = direct
    g, m2 = s.gamma, local_mach2(s, fld.value)
    ratio = (1 + 0.5 * (g - 1) * MACH ** 2) / (1 + 0.5 * (g - 1) * m2)         # isentropic relation, written out again
    cp = (ratio ** (g / (g - 1)) - 1) * 2 / (g * MACH ** 2)
    b, _ = from_flow(FlowField(MACH, fld.points, cp, "cp", "cp"))
    assert gap(forces(b)[0], q[0]) < 1e-5


def test_points_in_any_order(direct):
    _, q, fld = direct
    i = np.random.default_rng(1).permutation(len(fld.points))
    b, _ = from_flow(FlowField(MACH, fld.points[i], fld.value[i], "phi_x", "f"))
    assert gap(forces(b)[0], q[0]) < 1e-5


def test_upper_half_only_is_a_symmetric_flow():
    s = solve(alpha=0.0)
    fld = field_of(s)
    up = fld.points[:, 2] > 0
    b, info = from_flow(FlowField(MACH, fld.points[up], fld.value[up], "phi_x", "f"))
    assert info["symmetric"] and abs(b.mean_flow.CL) < 1e-9
    assert gap(forces(b)[0], forces(s)[0]) < 1e-4


def test_wing_off_z_zero_survives_the_file(tmp_path):
    """The first points above and below the wing must not round to one height in the file."""
    s = solve(z0=0.1)
    write_field(tmp_path / "f.txt", field_of(s))
    b, _ = from_flow(read_field(tmp_path / "f.txt"), z0=0.1)
    assert b.mean_flow.CL == pytest.approx(s.mean_flow.CL, rel=1e-4)


def test_messages_for_unusable_files(direct, tmp_path):
    _, _, fld = direct
    with pytest.raises(BackgroundError, match="Mach"):
        from_flow(FlowField(0.8, fld.points, fld.value, "phi_x", "f"))
    with pytest.raises(BackgroundError):                      # another place: none of the points is over the wing
        from_flow(FlowField(MACH, fld.points + [0, 50.0, 0], fld.value, "phi_x", "f"))
    skin = abs(fld.points[:, 2]) < 1e-3
    with pytest.raises(BackgroundError, match="surface of the wing"):
        from_flow(FlowField(MACH, fld.points[skin], fld.value[skin], "phi_x", "f"))
    (tmp_path / "bad.txt").write_text("x y z cp\n0 0 0 1\n", encoding="utf-8")
    with pytest.raises(BackgroundError):
        read_field(tmp_path / "bad.txt")


# ------------------------------------------------------------------ wing that starts at the side of a body
def test_root_wall_moves_the_whole_problem(direct):
    s, q, _ = direct
    b = solve(1.5, root_wall=True)
    assert b.mean_flow.CL == pytest.approx(s.mean_flow.CL, rel=1e-12)
    assert np.allclose(b.wing_y, s.wing_y + 1.5)
    assert gap(forces(b, 1.5)[0], q[0]) < 1e-12
    c, _ = from_flow(field_of(b), 1.5, root_wall=True)
    assert gap(forces(c, 1.5)[0], q[0]) < 1e-5


def test_root_away_from_the_symmetry_plane_needs_the_option():
    with pytest.raises(ValueError, match="y = 0"):
        LiftingTSDSolver(wing(1.5), MACH, None, **GRID)
    with pytest.raises(ValueError, match="y < 0"):
        LiftingTSDSolver(wing(-1.0), MACH, None, root_wall=True, **GRID)


# ------------------------------------------------------------------ through the launcher
BODY = (ROOT / "configs/flutter/ex47/config_wing_body_tsd_increment.txt").read_text(encoding="utf-8")
ONE = "surface1          wing, 0.0, 0.15, 0.0, 0.50, 0.35, 1.15, 0.0, 0.30, 10, 12\n"
TWO = ("surface1          in, 0.0, 0.15, 0.0, 0.50, 0.175, 0.65, 0.0, 0.40, 6, 4\n"
       "surface2          out, 0.175, 0.65, 0.0, 0.40, 0.35, 1.15, 0.0, 0.30, 6, 4\n")


def small(text):
    for a, b in (("tsd_nx            20", "tsd_nx            14"), ("tsd_ny            10", "tsd_ny            7"),
                 ("tsd_nz            16", "tsd_nz            12"), ("body_n_axial      24", "body_n_axial      14"),
                 ("body_n_circ       12", "body_n_circ       8"), ("0.0001, 0.03, 0.06, 0.1, 0.2, 0.35, 0.5", "0.0001, 0.06, 0.15, 0.4")):
        assert a in text
        text = text.replace(a, b)
    return text


def run(tmp_path, name, text):
    p = tmp_path / f"{name}.txt"
    p.write_text(text, encoding="utf-8")
    return run_config(str(p), output_dir=str(tmp_path / name), verbose=False)


def speed(tmp_path, name, text):
    from flaap.io.results_txt import read_result
    run(tmp_path, name, text)
    r = read_result(tmp_path / name / "results.txt")
    assert r["status"] == "ok", r.get("error")
    return r["summary"]["flutter_pk_boundary"]["V_tas"]


def test_wing_on_a_body_one_piece_or_two_panels(tmp_path):
    text = small(BODY)
    assert ONE in text
    one = speed(tmp_path, "one", text.replace(ONE, ONE.replace("10, 12", "6, 8")))
    two = speed(tmp_path, "two", text.replace(ONE, TWO).replace("tsd_increment     wing", "tsd_increment     in+out"))
    assert two == pytest.approx(one, rel=0.02)


def test_body_reflection_counts_once(tmp_path):
    """The local flow has a wall at the wing root and the panel model has the body there.  Both stand for the same
    reflection: counted twice, the coupled result ran away from the uncoupled one (by 14 %, with carry-through panels
    by 23 %)."""
    base = small(BODY).replace(ONE, ONE.replace("10, 12", "6, 8"))
    for carry in ("auto", "none"):
        text = base.replace("body_carry        auto", f"body_carry        {carry}")
        both = speed(tmp_path, f"both_{carry}", text)
        single = speed(tmp_path, f"single_{carry}", text.replace("tsd_interaction   true", "tsd_interaction   false"))
        assert both == pytest.approx(single, rel=0.05)


def test_coupled_equations_with_a_wall():
    """x = T(w_eff) of a region whose own operator W differs from its block of the panel matrix."""
    from flaap.aero.tsd_coupling import solve_blocks
    rng = np.random.default_rng(3)
    n, m = 5, 3
    A = rng.normal(size=(n + m, n + m)) + 1j * rng.normal(size=(n + m, n + m)) + 6 * np.eye(n + m)
    W = rng.normal(size=(n, n)) + 5 * np.eye(n)
    T = np.linalg.inv(W) @ (np.eye(n) + 0.3 * rng.normal(size=(n, n)))        # "transonic" response
    D = T - np.linalg.inv(W)                                                  # minus the flat one
    rhs = rng.normal(size=(n + m, 2)).astype(complex)
    ids, other = np.arange(n), np.concatenate((np.arange(n, n + m), np.arange(n)))
    ext = np.hstack((A[:n, n:], A[:n, :n] - W))
    x, _ = solve_blocks(A, rhs, [(ids, other, D @ rhs[:n], D, ext, np.zeros(n, bool), W)])
    w_eff = rhs[:n] - ext @ x[other]
    assert np.allclose(x[:n], T @ w_eff)
    assert np.allclose(A[n:] @ x, rhs[n:])


def test_flat_section_adds_nothing(tmp_path):
    text = small(BODY).replace(ONE, ONE.replace("10, 12", "6, 8"))
    flat = speed(tmp_path, "flat", text.replace("tsd_thickness     naca0006", "tsd_thickness     flat"))
    linear = speed(tmp_path, "linear", "\n".join(row for row in text.splitlines() if not row.startswith("tsd_")))
    assert flat == pytest.approx(linear, rel=1e-6)


def test_outboard_panel_alone_is_refused(tmp_path):
    from flaap.io.results_txt import read_result
    text = small(BODY).replace(ONE, TWO).replace("tsd_increment     wing", "tsd_increment     out")
    try:
        run(tmp_path, "bad", text)
    except Exception:                                          # noqa: BLE001 - the result file is what is checked
        pass
    r = read_result(tmp_path / "bad" / "results.txt")
    assert r["status"] == "error" and r["error_field"] == "tsd_increment" and "in+out" in r["error_hint"]


def codes(text, base):
    pc = parse_text(text, source=base / "test.txt")
    return [(d.code, d.field) for d in resolve(pc)[1].diagnostics if d.severity.name == "ERROR"]


def test_preflight_rules():
    base = ROOT / "configs/tsd/ex12"
    text = (base / "config_agard_flow_file.txt").read_text(encoding="utf-8")
    assert codes(text, base) == []
    assert ("CFG-TSD-018", "tsd_thickness") in codes(text + "\ntsd_thickness naca0004\n", base)
    assert any(c == "CFG-TSD-018" for c, _ in codes(text.replace("mach           0.954", "mach           0.90"), base))
    assert any(c == "CFG-TSD-018" for c, _ in codes(text.replace("flow_M0954.txt\n", "missing.txt\n"), base))
    assert ("CFG-TSD-014", "tsd_increment") in codes(BODY.replace("tsd_increment     wing", "tsd_increment     wng"),
                                                     ROOT / "configs/flutter/ex47")


# ---- PLOT3D ----------------------------------------------------------------------------------------------------------
def _pair(tmp_path, blocks, flows, mach, name="a", iblank=None, **kw):
    plot3d.write(tmp_path / f"{name}.xyz", blocks, iblank=iblank, **kw)
    plot3d.write(tmp_path / f"{name}.q", flows, mach=mach, **kw)
    return tmp_path / f"{name}.xyz", tmp_path / f"{name}.q"


def _state(cp, mach, g=1.4):
    """Flow variables with the pressure of ``cp`` (any density and velocity: only the pressure is read)."""
    p = 1 / g + 0.5 * mach ** 2 * cp
    rho, u = 1 + 0.1 * cp, mach * (1 - 0.2 * cp)
    return np.stack([rho, rho * u, 0 * u, 0.1 * rho * u, p / (g - 1) + 0.5 * rho * u ** 2 * 1.01])


def _box(ni, nj, nk, x0=0.0):
    x = np.stack(np.meshgrid(x0 + np.linspace(0, 1, ni), np.linspace(0, 2, nj), np.linspace(-1, 1, nk), indexing="ij"))
    return x, 0.3 * np.exp(-8 * ((x - np.array([1.0, 1.0, 0.0])[:, None, None, None]) ** 2).sum(0))


@pytest.mark.parametrize("kw", [dict(kind="text"), dict(), dict(dtype="f4", order=">"), dict(kind="binary"),
                                dict(kind="binary", dtype="f4", order=">")])
@pytest.mark.parametrize("blank", [False, True])
def test_plot3d_formats(tmp_path, kw, blank):
    (a, ca), (b, cb) = _box(9, 11, 13), _box(8, 11, 13, 1.0)
    ib = [np.ones(x.shape[1:]) for x in (a, b)] if blank else None
    if blank:
        ib[0][2:5, 3, 4], ib[1][0, 0, 0] = 0, -2                  # a hole; an interpolated (overset) point stays
    grid, q = _pair(tmp_path, [a, b], [_state(ca, 0.85), _state(cb, 0.85)], 0.85, iblank=ib, **kw)
    assert plot3d.read_mach(q) == pytest.approx(0.85)
    mach, pts, cp, facts = plot3d.read_flow(grid, q)
    assert facts == dict(blocks=2, blanked=3 if blank else 0, repeated=11 * 13)      # the face the blocks share
    assert len(pts) == 9 * 11 * 13 + 7 * 11 * 13 - facts["blanked"]
    want = 0.3 * np.exp(-8 * ((pts - [1.0, 1.0, 0.0]) ** 2).sum(1))
    assert np.abs(cp - want).max() < (2e-6 if kw.get("dtype") == "f4" else 1e-12)


def test_plot3d_single_block_without_a_block_count(tmp_path):
    x, c = _box(5, 6, 7)
    flat = lambda a: " ".join(f"{v:.17g}" for v in a.reshape(len(a), -1, order="F").ravel())
    (tmp_path / "g.xyz").write_text("5 6 7\n" + flat(x))
    (tmp_path / "g.q").write_text("5 6 7\n0.8 0. 2*0.0\n" + flat(_state(c, 0.8)).replace("e-", "D-"))
    mach, pts, cp, facts = plot3d.read_flow(tmp_path / "g.xyz", tmp_path / "g.q")
    assert mach == 0.8 and len(pts) == 210 and facts["blocks"] == 1
    np.testing.assert_allclose(cp, 0.3 * np.exp(-8 * ((pts - [1.0, 1.0, 0.0]) ** 2).sum(1)), atol=1e-12)


def test_plot3d_refusals(tmp_path):
    x, c = _box(5, 6, 7)
    grid, q = _pair(tmp_path, [x], [_state(c, 0.8)], 0.8)
    with pytest.raises(BackgroundError, match="binary file.*grid file"):
        read_field(q)
    with pytest.raises(BackgroundError, match="not a three-dimensional PLOT3D solution"):
        read_field(grid, grid)
    with pytest.raises(BackgroundError, match="same blocks: 1 block .5x6x7. and 1 block .5x6x8."):
        read_field(_pair(tmp_path, [_box(5, 6, 8)[0]], [_state(_box(5, 6, 8)[1], 0.8)], 0.8, "b")[1], grid)
    s = _state(c, 0.8)
    s[1:4] /= 0.8
    s[4] /= 0.64                                                  # units of density and speed instead of speed of sound
    with pytest.raises(BackgroundError, match="free-stream pressure of a PLOT3D file"):
        read_field(_pair(tmp_path, [x], [s], 0.8, "c")[1], grid)
    with pytest.raises(BackgroundError, match="not a three-dimensional"):
        read_field(_pair(tmp_path, [x], [np.concatenate([s, s[:1]])], 0.8, "d")[1], grid)


def test_plot3d_flow_gives_the_forces_of_the_text_file(direct, tmp_path):
    """The same flow as text and as a PLOT3D pair in mm, with y up and another origin."""
    s, _, fld = direct
    m2, g = s.mach ** 2, s.gamma
    ratio = (1 + 0.5 * (g - 1) * m2) / (1 + 0.5 * (g - 1) * (m2 + s.beta_x * fld.value))
    cp = (ratio ** (g / (g - 1)) - 1) * 2 / (g * m2)
    x, y, z = (1000 * (fld.points - [0.5, 0.0, 0.1])).T
    file = np.stack([x, z, -y])[:, :, None, None]                 # x aft, y up, z to the left
    grid, q = _pair(tmp_path, [file], [_state(cp, s.mach)[:, :, None, None]], s.mach)
    place = Placement("x -z y", 0.001, (0.5, 0.0, 0.1))
    a, _ = from_flow(FlowField(s.mach, fld.points, cp, "cp", "text"))
    b, info = from_flow(read_field(q, grid, place))
    assert info["quantity"] == "cp" and b.mean_flow.CL == pytest.approx(a.mean_flow.CL, rel=1e-6)
    assert all(gap(p, q) < 1e-6 for p, q in zip(forces(b), forces(a)))


def test_plot3d_keys(tmp_path):
    x, c = _box(5, 6, 7)
    grid, q = _pair(tmp_path, [x], [_state(c, 0.954)], 0.954)
    base = (ROOT / "configs/tsd/ex12/config_agard_flow_file.txt").read_text(encoding="utf-8")
    text = "\n".join(f"tsd_mean_file {q.as_posix()}" if ln.startswith("tsd_mean_file") else ln for ln in base.splitlines())

    def codes(more, body=text):
        rep = resolve(parse_text(body + "\n" + more))[1]
        return [(d.code, d.field) for d in rep.diagnostics if d.severity.name == "ERROR"]
    assert codes(f"tsd_mean_grid {grid.as_posix()}\ntsd_mean_axes x, -z, y\ntsd_mean_scale 0.001\ntsd_mean_shift 0, 0, 0") == []
    assert codes("") == [("CFG-TSD-018", "tsd_mean_file")]                       # binary without its grid
    assert codes(f"tsd_mean_grid {grid.as_posix()}\ntsd_mean_axes x y y") == [("CFG-TSD-018", "tsd_mean_axes")]
    assert codes("tsd_mean_grid nofile.xyz") == [("CFG-TSD-018", "tsd_mean_grid")]
    none = "\n".join(ln for ln in text.splitlines() if not ln.startswith("tsd_mean_file"))
    assert ("CFG-TSD-018", "tsd_mean_scale") in codes("tsd_mean_scale 0.001", none)
