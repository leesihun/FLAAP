"""Element stress recovery (flaap.stress): analytic states of each element type and the trim routes."""
from pathlib import Path

import numpy as np
import pytest

from flaap import launcher
from flaap import stress as S
from flaap.io.nastran_fe import build_nastran_fe, laminate_abd, read_fe_deck
from flaap.io.results_txt import read_result

ROOT = Path(__file__).resolve().parents[1]
E, NU, T = 7.0e10, 0.3, 0.004
G = E / (2 * (1 + NU))
Q = E / (1 - NU ** 2) * np.array([[1, NU, 0], [NU, 1, 0], [0, 0, (1 - NU) / 2]])


def deck(tmp_path, body, name="m.bdf"):
    p = tmp_path / name
    p.write_text("SOL 101\nCEND\nBEGIN BULK\n" + body + "\nENDDATA\n", encoding="utf-8")
    return build_nastran_fe(str(p), stress=True)


def field(nodes, Ex, Ey, n, eps, kap):
    """Nodal displacements of a constant membrane strain + constant curvature state in the plane (Ex, Ey, n)."""
    x, y = nodes @ Ex, nodes @ Ey
    u, v = eps[0] * x + 0.5 * eps[2] * y, eps[1] * y + 0.5 * eps[2] * x
    w = -(0.5 * kap[0] * x ** 2 + 0.5 * kap[1] * y ** 2 + 0.5 * kap[2] * x * y)
    rx, ry = -(kap[1] * y + 0.5 * kap[2] * x), kap[0] * x + 0.5 * kap[2] * y                 # rx = w,y  ry = -w,x
    return np.hstack([np.outer(u, Ex) + np.outer(v, Ey) + np.outer(w, n), np.outer(rx, Ex) + np.outer(ry, Ey)])


@pytest.mark.parametrize("conn", ["CQUAD4,1,1,1,2,3,4", "CTRIA3,1,1,1,2,3"])
def test_constant_strain_and_curvature(tmp_path, conn):
    """Any flat element in space reproduces a linear strain through the thickness exactly."""
    a = np.array([0.6, 0.0, 0.8])
    b = np.array([0.0, 1.0, 0.0])
    P = np.array([[0.0, 0.0], [0.5, 0.05], [0.45, 0.4], [-0.05, 0.35]])
    X = P @ np.array([a, b])
    fe = deck(tmp_path, "\n".join(f"GRID,{i + 1},,{x[0]:.9g},{x[1]:.9g},{x[2]:.9g}" for i, x in enumerate(X))
              + f"\n{conn}\nPSHELL,1,1,{T},1,,1\nMAT1,1,7.+10,,0.3,2700.")
    eps, kap = np.array([1e-4, -3e-5, 8e-5]), np.array([2e-3, 1e-3, -3e-3])
    r = S.recover(fe.stress_data, {}, fe.nodes, field(fe.nodes, a, b, np.cross(a, b), eps, kap))["shells"][0]
    if conn.startswith("CQUAD4"):                          # Nastran CQUAD4 x axis: bisector of the diagonals 1 -> 3, 4 -> 2
        d1, d2 = P[2] - P[0], P[1] - P[3]
        bis = d1 / np.linalg.norm(d1) + d2 / np.linalg.norm(d2)
        th = np.arctan2(bis[1], bis[0])
    else:                                                  # CTRIA3: node 1 -> 2
        th = np.arctan2(0.05, 0.5)
    c, s = np.cos(th), np.sin(th)
    R = np.array([[c * c, s * s, 2 * c * s], [s * s, c * c, -2 * c * s], [-c * s, c * s, c * c - s * s]])
    for f, z in (("bottom", -T / 2), ("top", T / 2)):
        sig = R @ Q @ (eps + z * kap)
        got = [r[f"{k}_{f}"] for k in ("sx", "sy", "txy")]
        assert got == pytest.approx(sig, rel=1e-7, abs=1.0)
        assert r[f"von_mises_{f}"] == pytest.approx(
            np.sqrt(sig[0] ** 2 - sig[0] * sig[1] + sig[1] ** 2 + 3 * sig[2] ** 2), rel=1e-6)
    m = -R @ Q @ kap * T ** 3 / 12                         # Nastran sign: M = -integral(sigma z dz)
    assert [r["Mx"], r["My"], r["Mxy"]] == pytest.approx(m, rel=1e-7, abs=1e-6)


@pytest.mark.parametrize("corners", ["", ",,\n,,0,0.004,0.004,0.004,0.004"])
def test_quad_transverse_shear_force(tmp_path, corners):
    """A rigid-body-free shear state w = a x + b y (no rotation) is a constant transverse shear strain of the
    MITC4 element: Q = S (a, b) with S = TS/T G t (TS/T 5/6) in N/m, in the Nastran element axes; a triangle gives none."""
    X = np.array([[0.0, 0, 0], [0.5, 0, 0], [0.55, 0.4, 0], [0.05, 0.45, 0]])
    fe = deck(tmp_path, "\n".join(f"GRID,{i + 1},,{x[0]},{x[1]},0." for i, x in enumerate(X))
              + f"\nCQUAD4,1,1,1,2,3,4{corners or ''}\nPSHELL,1,1,{T},1,,1\nMAT1,1,7.+10,,0.3,2700.")
    a, b = 3e-3, -2e-3
    u = np.zeros((4, 6))
    u[:, 2] = a * fe.nodes[:, 0] + b * fe.nodes[:, 1]
    r = S.recover(fe.stress_data, {}, fe.nodes, u)["shells"][0]
    Ss = 0.833333 * G * T
    bis = (X[2] - X[0]) / np.linalg.norm(X[2] - X[0]) + (X[1] - X[3]) / np.linalg.norm(X[1] - X[3])
    ph = np.arctan2(bis[1], bis[0])                            # Nastran element x axis (diagonal bisector)
    assert [r["Qx"], r["Qy"]] == pytest.approx([Ss * (a * np.cos(ph) + b * np.sin(ph)), Ss * (-a * np.sin(ph) + b * np.cos(ph))],
                                               rel=1e-6)
    assert r["Mx"] == pytest.approx(0.0, abs=1e-9)
    u[:, 4], u[:, 3] = -a, b                                   # r_y = -w,x and r_x = w,y cancel the shear
    r = S.recover(fe.stress_data, {}, fe.nodes, u)["shells"][0]
    assert abs(r["Qx"]) < 1e-6 * Ss and abs(r["Qy"]) < 1e-6 * Ss


def test_shell_moment_sign_is_nastran_and_axes_bisect_the_diagonals(tmp_path):
    """Constant curvature that puts the +z face in tension (kappa_yy = +c) on a skewed CQUAD4: the printed moments are the
    Nastran ones, M = -integral(sigma z dz), so Mx and My are negative, and every in-plane result is in the axes that bisect
    the diagonals G1 -> G3, G4 -> G2 (here 15 deg away from the edge G1 -> G2), not along the edge."""
    P = np.array([[0.0, 0.0], [0.4, 0.1], [0.55, 0.5], [0.1, 0.4]])
    X = np.c_[P, np.zeros(4)]
    fe = deck(tmp_path, "\n".join(f"GRID,{i + 1},,{x[0]},{x[1]},0." for i, x in enumerate(X))
              + f"\nCQUAD4,1,1,1,2,3,4\nPSHELL,1,1,{T},1,,1\nMAT1,1,7.+10,,0.3,2700.")
    c = 0.02
    e = np.eye(3)
    r = S.recover(fe.stress_data, {}, fe.nodes, field(fe.nodes, e[0], e[1], e[2], np.zeros(3), np.array([0.0, c, 0.0])))["shells"][0]
    bis = (P[2] - P[0]) / np.linalg.norm(P[2] - P[0]) + (P[1] - P[3]) / np.linalg.norm(P[1] - P[3])
    ph = np.arctan2(bis[1], bis[0])
    assert abs(ph - np.arctan2(0.1, 0.4)) > np.radians(10)
    sn, cs = np.sin(ph), np.cos(ph)
    kap = c * np.array([sn * sn, cs * cs, 2 * sn * cs])             # curvature in the bisector axes
    D = E * T ** 3 / (12 * (1 - NU ** 2)) * np.array([[1, NU, 0], [NU, 1, 0], [0, 0, (1 - NU) / 2]])
    assert [r["Mx"], r["My"], r["Mxy"]] == pytest.approx(-D @ kap, rel=1e-7, abs=1e-6)
    assert r["Mx"] < 0 and r["My"] < 0
    assert [r["sx_top"], r["sy_top"], r["txy_top"]] == pytest.approx(Q @ kap * T / 2, rel=1e-7, abs=1.0)
    assert r["sx_top"] > 0 and r["sx_bottom"] < 0                # tension at +z, as the negative moment says


def test_transverse_shear_of_a_swept_tapered_cantilever_balances_the_tip_load_across_every_cut(tmp_path):
    """Swept cantilever plate (3 x 4 CQUAD4, thickness tapering towards the trailing edge, tip loads): at the centre of every
    span row the shear force per length Q (Nastran axes, a vector: Qx and Qy) integrated over the cut, ``sum Q . n_cut * length``,
    equals the load outboard of the cut (equilibrium of the FE solution, the objective test of the transverse shear)."""
    nc, ns, sweep = 3, 4, 0.35
    xy = {(i, j): (0.3 * i + sweep * 0.5 * j, 0.5 * j) for i in range(nc + 1) for j in range(ns + 1)}
    tc = np.array([0.006, 0.0045, 0.003, 0.0015])                              # corner thickness of the node columns
    gid = {k: n + 1 for n, k in enumerate(xy)}
    body = "\n".join(f"GRID,{gid[k]},,{v[0]:.9g},{v[1]:.9g},0." + (",,123456" if k[1] == 0 else "") for k, v in xy.items())
    e = 0
    for j in range(ns):
        for i in range(nc):
            e += 1
            c = [(i, j), (i, j + 1), (i + 1, j + 1), (i + 1, j)]                # G1 -> G2 along the span, normal -z
            t = [tc[a] for a, _ in c]
            body += f"\nCQUAD4,{e},1,{','.join(str(gid[k]) for k in c)},,\n,,0,{t[0]},{t[1]},{t[2]},{t[3]}"
    load = {(i, ns): 100.0 * (1.0 + 0.5 * i) for i in range(nc + 1)}            # N, up (+z) at the tip nodes
    body += "\n" + "\n".join(f"FORCE,1,{gid[k]},,{f},0.,0.,1." for k, f in load.items())
    fe = deck(tmp_path, body + "\nPSHELL,1,1,0.006,1,,1\nMAT1,1,7.+10,,0.3,2700.")
    u = fe.static(fe.load_vector(1))
    sh = S.recover(fe.stress_data, {}, fe.nodes, u)["shells"]
    from flaap.structures.shell import local_frames
    total = sum(load.values())
    X = {r["element"]: fe.nodes[r["_nodes"]] for r in sh}
    for row in range(ns):
        els = [r for r in sh if (r["element"] - 1) // nc == row]
        yc = np.mean([X[r["element"]][:, 1].mean() for r in els])
        V = 0.0
        for r in els:
            Xe = X[r["element"]]
            Rm, _ = local_frames(Xe[None])
            th = S.nastran_axes_angle(Xe[None])[0]
            ax = np.cos(th) * Rm[0, 0] + np.sin(th) * Rm[0, 1]
            ay = -np.sin(th) * Rm[0, 0] + np.cos(th) * Rm[0, 1]
            Qg = r["Qx"] * ax + r["Qy"] * ay                                       # shear force per length, global axes
            xs = [a[0] + (yc - a[1]) / (b[1] - a[1]) * (b[0] - a[0]) for a, b in zip(Xe, np.roll(Xe, -1, 0))
                  if (a[1] - yc) * (b[1] - yc) < 0]
            V += Qg[1] * abs(xs[0] - xs[1])                                        # normal of the cut = +y
        assert abs(V) == pytest.approx(total, rel=0.005), f"row {row}"
    assert sh[0]["Qx"] != 0.0


def test_quad_shear_force_of_a_coarse_mesh_against_the_refined_solution():
    """Swept cantilever plate under uniform pressure: Q of 4 x 7 quads against the element means of a mesh eight times finer."""
    from scipy.sparse.linalg import spsolve
    from flaap.structures.plate import OrthotropicMaterial, build_plate_model, plate_mesh_trapezoid
    E, nu, t, nc, ns, r = 7e10, 0.3, 0.001, 4, 7, 8

    def shear(nc, ns):
        X, q = plate_mesh_trapezoid((0.0, 0.0), 0.053, (0.0376, 0.14), 0.053, nc, ns)
        fe = build_plate_model(X, q, t, OrthotropicMaterial.isotropic(E, nu, 2700.0))
        P, F = X[q], np.zeros((len(X), 6))
        area = 0.5 * np.abs(np.cross(P[:, 2] - P[:, 0], P[:, 3] - P[:, 1])[:, 2])
        for k in range(4):
            np.add.at(F[:, 2], q[:, k], 1000.0 * area / 4)
        f, u = fe.free_dofs(), np.zeros(fe.ndof)
        u[f] = spsolve(fe.K.tocsc()[f][:, f], F.ravel()[f])
        R = S.shell_strains(P, u.reshape(-1, 6)[q])[2]
        Q = 5 / 6 * E / 2 / (1 + nu) * t * S.quad_shear(P, u.reshape(-1, 6)[q])
        return np.einsum("eab,ea->eb", R[:, :2, :2], Q).reshape(ns, nc, 2)       # along x and y

    fine = shear(nc * r, ns * r).reshape(ns, r, nc, r, 2).mean((1, 3))
    d = (shear(nc, ns) - fine) / np.abs(fine).max()
    assert np.sqrt((d ** 2).mean((0, 1))).max() < 0.13
    assert np.sqrt((d[1:-1] ** 2).mean((0, 1))).max() < 0.08                    # without the root and the tip row


def test_laminate_ply_stresses(tmp_path):
    """Unsymmetric 0/45/90 laminate: plies against Q_ply (eps0 + z kappa) rotated by hand, resultants against A, B, D."""
    X = [[0, 0, 0], [0.3, 0, 0], [0.3, 0.2, 0], [0, 0.2, 0]]
    t, ang = [0.001, 0.0005, 0.002], [0.0, 45.0, 90.0]
    fe = deck(tmp_path, "\n".join(f"GRID,{i + 1},,{x[0]},{x[1]},{x[2]}." for i, x in enumerate(X)) + """
CQUAD4,1,1,1,2,3,4
PCOMP,1
,1,0.001,0.,YES,1,0.0005,45.,YES
,1,0.002,90.,YES
MAT8,1,1.4+11,1.+10,0.3,5.+9,5.+9,5.+9,1600.""")
    eps, kap = np.array([2e-4, 1e-4, -5e-5]), np.array([1e-2, -4e-3, 2e-3])
    e = np.eye(3)
    r = S.recover(fe.stress_data, fe.info["sections"], fe.nodes, field(fe.nodes, *e, eps, kap))
    d = 1 - 0.3 * 0.3 / 14
    Ql = np.array([[1.4e11 / d, 0.3e10 / d, 0], [0.3e10 / d, 1e10 / d, 0], [0, 0, 5e9]])
    z = -sum(t) / 2
    assert len(r["plies"]) == 3
    for p, ti, a in zip(r["plies"], t, np.radians(ang)):
        x = eps + (z + ti / 2) * kap
        z += ti
        c, s = np.cos(a), np.sin(a)
        e1 = c * c * x[0] + s * s * x[1] + c * s * x[2]
        e2 = s * s * x[0] + c * c * x[1] - c * s * x[2]
        g12 = 2 * c * s * (x[1] - x[0]) + (c * c - s * s) * x[2]
        assert [p["s1"], p["s2"], p["t12"]] == pytest.approx(Ql @ [e1, e2, g12], rel=1e-7, abs=1.0)
    A, B, D, *_ = laminate_abd([(Ql, np.eye(2), ti, 1.0, a) for ti, a in zip(t, ang)])
    sh = r["shells"][0]
    assert [sh["Nx"], sh["Ny"], sh["Nxy"]] == pytest.approx(A @ eps + B @ kap, rel=1e-6)
    assert [sh["Mx"], sh["My"], sh["Mxy"]] == pytest.approx(-(B @ eps + D @ kap), rel=1e-6)   # Nastran sign


def test_bar_and_rod_of_a_cantilever(tmp_path):
    """PBARL BAR 20 x 60 mm, tip load (Fx, Fy, Fz): sigma = N / A +- M1 c1 / I1 +- M2 c2 / I2 at the root."""
    fe = deck(tmp_path, """GRID,1,,0.,0.,0.,,123456
GRID,2,,1.,0.,0.
GRID,3,,2.,0.,0.,,456
CBAR,1,1,1,2,0.,1.,0.
PBARL,1,1,,BAR
,0.02,0.06
CROD,2,2,2,3
PROD,2,1,1.-4
SPC1,1,23,3
MAT1,1,7.+10,,0.3,2700.""")
    F = np.zeros(18)
    F[[7, 8, 12]] = 500.0, 80.0, 3000.0                    # Fy, Fz on grid 2, Fx on grid 3
    r = S.recover(fe.stress_data, {}, fe.nodes, fe.static(F))
    b, h = 0.02, 0.06
    bar, = r["bars"]
    assert bar["axial_force"] == pytest.approx(3000.0) and r["rods"][0]["axial_stress"] == pytest.approx(3e7)
    top = 3000 / (b * h) + 500 * 1.0 * 6 / (b * h ** 2) + 80 * 6 / (h * b ** 2)
    assert bar["stress_max"] == pytest.approx(top, rel=1e-6)
    assert bar["stress_min"] == pytest.approx(2 * 3000 / (b * h) - top, rel=1e-6)
    assert abs(bar["moment_1a"]) == pytest.approx(500, rel=1e-6) and abs(bar["moment_1b"]) < 1e-6


def test_stress_points_of_sections(tmp_path):
    """PBAR recovery points and the corners of an unsymmetric section (T, centroid off the mid-height)."""
    d = read_fe_deck_text(tmp_path, """PBAR,1,1,1.-3,2.-7,1.-7,3.-7
,0.05,0.01,-0.05,0.01
PBARL,2,1,,T
,0.06,0.08,0.005,0.004
PBARL,3,1,,TUBE
,0.03,0.029""")
    from flaap.io.nastran_fe import _stress_points
    assert _stress_points(d.pbar[1], 0.0)[:2] == [(0.05, 0.01), (-0.05, 0.01)]
    y = np.array(_stress_points(d.pbar[2], 0.0))[:, 0]
    a1, a2 = 0.06 * 0.005, 0.075 * 0.004
    yc = (a1 * 0.0775 + a2 * 0.0375) / (a1 + a2)
    assert (y.max(), y.min()) == pytest.approx((0.08 - yc, -yc))
    assert np.allclose(np.hypot(*np.array(_stress_points(d.pbar[3], 1.0)).T), 0.03)


def read_fe_deck_text(tmp_path, body):
    p = tmp_path / "s.bdf"
    p.write_text("BEGIN BULK\nGRID,1,,0.,0.,0.\nGRID,2,,1.,0.,0.\nCROD,9,9,1,2\nPROD,9,1,1.-4\n" + body
                 + "\nMAT1,1,7.+10,,0.3,2700.\nENDDATA\n", encoding="utf-8")
    return read_fe_deck(str(p))


@pytest.mark.parametrize("kind", ["tet4", "tet10", "hex8", "hex20", "penta6", "penta15"])
def test_solids_constant_strain(kind):
    from flaap.io.nastran_fe import _EDGES3, _NAT, solid_nat_nodes
    rng = np.random.default_rng(1)
    J = np.eye(3) * 0.1 + 0.01 * rng.random((3, 3))
    base = "tet" if kind.startswith("tet") else None
    c = _NAT["tet"] if base else solid_nat_nodes(kind)
    if kind == "tet10":
        c = np.vstack([c, [0.5 * (c[i] + c[j]) for i, j in _EDGES3["tet"]]])
    X = c @ J
    H = 1e-4 * rng.random((3, 3))
    e = S.solid_strains(kind, X[None], (X @ H.T)[None])[0]
    assert e == pytest.approx([H[0, 0], H[1, 1], H[2, 2], H[0, 1] + H[1, 0], H[1, 2] + H[2, 1], H[2, 0] + H[0, 2]])
    hi, lo = S.principal(np.array([3.0, 1.0, -2.0, 0, 0, 0]))
    assert (hi, lo) == (3.0, -2.0) and S.von_mises(np.array([5.0, 5.0, 5.0, 0, 0, 0])) == pytest.approx(0)


def run(tmp_path, cfg, name, **kv):
    src = ROOT / "configs" / cfg
    v = {}
    for line in src.read_text(encoding="utf-8").splitlines():
        k, _, x = line.split("#")[0].strip().partition(" ")
        if k and not k.startswith("%"):
            v[k] = x.strip()
    v.update({k: str(x) for k, x in kv.items()})
    v = {k: x for k, x in v.items() if x != ""}
    v.update(output_dir=str(tmp_path / name), plots="false", animation="false")
    for k in ("structure_file", "bulk_file", "aero_deck"):
        if k in v:
            v[k] = str((src.parent / v[k]).resolve())
    p = tmp_path / f"{name}.txt"
    p.write_text("\n".join(f"{k} {x}" for k, x in v.items()), encoding="utf-8")
    r = launcher.run_config(p, verbose=False)
    assert r["status"] == "ok", r["error"]
    return r["summary"], tmp_path / name


def test_section_moment_of_a_shell_wing_equals_the_net_station_load(tmp_path):
    """Cantilever shell wing with a tip tank, aero + inertia: the bending moment integrated from the shell resultants of
    one chordwise row = the net station load at the row's centre (equilibrium of the FE solution)."""
    s, d = run(tmp_path, "trim/ex13/config_wing_tiptank_loads.txt", "a", element_stress="true", loads_output="true")
    sh = read_result(d / "element_stress.txt")["shells"]
    y = sorted({round(x["y"], 6) for x in sh})[3]
    row = [x for x in sh if abs(x["y"] - y) < 1e-5]
    s2, d2 = run(tmp_path, "trim/ex13/config_wing_tiptank_loads.txt", "b", loads_output="true",
                 station1=f"cut, 0.0, {y}, 0.0, 0.0, 1.0, 0.0")
    net = next(x for x in read_result(d2 / "loads_trim.txt")["stations"] if x["part"] == "net" and x["method"] == "fsm")
    xs = np.sort([x["x"] for x in row])
    width = np.gradient(xs)
    M = np.array([x["My"] for x in sorted(row, key=lambda x: x["x"])])
    assert abs(M @ width) == pytest.approx(abs(net["Mx"]), rel=0.02)
    assert s["element_stress"]["solution"].startswith("restrained")


def test_free_flying_bar_model_is_balanced(tmp_path):
    """HA144D: the antisymmetric trim balances every free motion; deck units (in / lbf or ft / slug) reach SI."""
    s, d = run(tmp_path, "trim/ex16/config_ha144d_trim1.txt", "h", element_stress="true", stress_allowable=1e8)
    e = s["element_stress"]
    assert e["unbalanced_load_share"] < 1e-9 and e["solution"].startswith("inertia relief")
    assert e["margin_of_safety"] == pytest.approx(1e8 / e["max_stress"] - 1, rel=1e-5)
    bars = {b["element"]: b for b in read_result(d / "element_stress.txt")["bars"]}
    assert bars[110]["stress_max"] == pytest.approx(e["max_stress"])


def test_structures_without_elements_are_refused(tmp_path):
    from flaap.launcher.main import preflight
    p = tmp_path / "c.txt"
    p.write_text("model trim\nmode static\nstructure demo_aircraft\nvelocity 60\nelement_stress true\n"
                 "stress_allowable -1\n", encoding="utf-8")
    codes = [(x.code, x.field) for x in preflight(p)[-1].diagnostics]
    assert ("CFG-STRESS-001", "element_stress") in codes and ("CFG-VALUE-001", "stress_allowable") in codes


def test_survey_gives_the_critical_stress_case(tmp_path):
    """Load survey with element_stress: the stresses of every case, linear in nz, and the largest with its case."""
    s, d = run(tmp_path, "trim/ex15/config_ha144a_deck.txt", "sv", mode="survey", mach=0.6, velocity="", density="",
               rigid_modes="true", trim_free="alpha, elev", element_stress="true", stress_allowable=3e8,
               flight_case1="name=level velocity=200 nz=1", flight_case2="name=pull velocity=200 nz=3")
    c = {x["case"]: x["max_stress_Pa"] for x in read_result(d / "survey_cases.txt")["cases"]}
    assert c["pull"] == pytest.approx(3.0 * c["level"], rel=1e-6)
    m = s["max_stress"]
    assert m["case"] == "pull" and m["stress"] == pytest.approx(c["pull"])
    assert m["margin_of_safety"] == pytest.approx(3e8 / c["pull"] - 1.0, rel=1e-4)
    assert (d / "cases" / "pull" / "element_stress.txt").is_file()


def test_lift_mass_below_the_structure_mass_is_reported(tmp_path):
    """trim / loads: lift_mass is the whole mass the lift carries; less than the structure (7.575 kg) gives a warning."""
    cfg = "trim/ex21/config_wing_tiptank_stress.txt"
    for lm, warned in ((10.0, False), (2.0, True)):
        s, d = run(tmp_path, cfg, f"lm{lm:g}", lift_mass=lm)
        assert any("less than the mass of the structural model (7.575 kg)" in w for w in s.get("warnings") or []) is warned
        assert "kind  " in (t := (d / "element_stress.txt").read_text(encoding="utf-8")) and "element_stress\n" in t
