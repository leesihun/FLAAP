"""Nastran bulk-deck FE (flaap.io.nastran_fe): small analytic / self-consistency checks.

* MID4 membrane-bending coupling enters as ``B = -T^2 G4`` (Nastran's curvature has the opposite sign of FLAAP's
  ``eps(z) = eps0 + z kappa``): a cantilever strip made of one layer whose mid-surface lies ``z0`` below the
  grid plane, written once with MID4 and once with ZOFFS, pulled by a tip force in the grid plane, bends by the
  analytic ``w(L) = 6 z0 P L^2 / (b E T^3)`` (``nu = 0``).
* Warped CQUAD4: rigid links from the grids to the mean plane (``shell.warp_links``) make rigid-body motion
  strain-free; a free-free mesh of differently warped quads has 6 zero modes (3 without the links).
* Lumped mass: CBEAM carries the torsional inertia ``rho (I1 + I2) L / 2`` per end, CBAR does not (Nastran GPWG
  of the MSC fmondsp glider and the NX / MSC Freedom4 model, see the module docstring).
* PBARL section library (T2 values of validation/research/run_2026-12-13/bwb/ADAPTER.txt; areas of the other
  types from the formulas of pyNastran bars.py in run_2026-12-13/bwb/downloads/).
* MCID whose x axis is normal to the element: warning and the element x axis; MAT1 plausibility warning.
"""
from pathlib import Path

import numpy as np
import pytest

from flaap.io import nastran_fe as NF
from flaap.notices import FlaapWarning


def _deck(tmp_path, lines, name="deck.bdf"):
    p = tmp_path / name
    p.write_text("\n".join(lines) + "\nENDDATA\n", encoding="utf-8")
    return str(p)


def _rigid(X):
    """(6n, 6) rigid-body motions (3 translations, 3 rotations about the centroid) of the points X (n,3)."""
    X = np.asarray(X, float).reshape(-1, 3)
    X = X - X.mean(0)
    P = np.zeros((6 * len(X), 6))
    for k in range(3):
        P[k::6, k] = 1.0
        th = np.zeros(3)
        th[k] = 1.0
        u = np.cross(th, X)
        for c in range(3):
            P[c::6, 3 + k] = u[:, c]
        P[3 + k::6, 3 + k] = 1.0
    return P


# ---------------------------------------------------------------- MID4 sign (eccentric layer)
E, T, B, L, P = 70e9, 0.002, 0.1, 1.0, 100.0
Z0 = -T / 2                         # layer mid-surface below the grid (reference) plane


def _strip(tmp_path, variant, nx=10):
    g = []
    for k in range(2):
        for i in range(nx + 1):
            g.append(f"GRID,{1 + i + (nx + 1) * k},,{L * i / nx},{B * k},0.0")
    q = []
    for i in range(nx):
        n1, n2 = 1 + i, 2 + i
        n3, n4 = n2 + nx + 1, n1 + nx + 1
        zo = f"{Z0!r}" if variant == "zoffs" else ""
        q.append(f"CQUAD4,{100 + i},1,{n1},{n2},{n3},{n4},,{zo}")
    if variant == "mid4":
        # D = (12I/T^3) T^3/12 E = E (T^3/12 + T z0^2);  B_Nastran = T^2 G4 = -B_FLAAP = -E T z0  ->  E4 = -E z0 / T
        prop = [f"PSHELL,1,1,{T!r},1,{1 + 12 * (Z0 / T) ** 2!r}", f",,,2", f"MAT1,2,{-E * Z0 / T!r},,0.0,0.0"]
    else:
        prop = [f"PSHELL,1,1,{T!r},1"]
    lines = g + q + prop + [f"MAT1,1,{E!r},,0.0,2700.0", f"SPC1,1,123456,1,{nx + 2}"]
    return _deck(tmp_path, lines, f"strip_{variant}.bdf"), (nx + 1, 2 * (nx + 1))


@pytest.mark.parametrize("variant", ["mid4", "zoffs"])
def test_mid4_eccentric_layer_strip_tip_force(tmp_path, variant):
    """Tip force P in +x in the grid plane, layer at z0 < 0: N = P/b, M = 0 about the grid plane, so
    kappa = -B N / (A D - B^2) = -12 z0 P / (b E T^3) (FLAAP kappa = -w'') and w(L) = 6 z0 P L^2 / (b E T^3) < 0
    (the force acts above the layer's neutral axis: the tip goes down); u(L) = (D / (A D - B^2)) N L =
    4 P L / (b E T).  The opposite MID4 sign gives w(L) > 0."""
    path, tips = _strip(tmp_path, variant)
    fe = NF.build_nastran_fe(path)
    lut = {int(g): i for i, g in enumerate(fe.node_ids)}
    F = np.zeros(fe.ndof)
    for gid in tips:
        F[6 * lut[gid]] = P / 2
    U = fe.static(F)
    w = np.mean([U[lut[gid], 2] for gid in tips])
    u = np.mean([U[lut[gid], 0] for gid in tips])
    w_ref = 6 * Z0 * P * L ** 2 / (B * E * T ** 3)
    u_ref = 4 * P * L / (B * E * T)
    assert w_ref < 0
    assert w == pytest.approx(w_ref, rel=1e-4)
    assert u == pytest.approx(u_ref, rel=1e-4)


# ---------------------------------------------------------------- warped quads
def _section(t=0.002, E=70e9, nu=0.3):
    c = E / (1 - nu * nu)
    Q = np.array([[c, nu * c, 0], [nu * c, c, 0], [0, 0, E / (2 * (1 + nu))]])
    return t * Q, t ** 3 / 12 * Q, 5 / 6 * t * E / (2 * (1 + nu)) * np.eye(2)


@pytest.mark.parametrize("h", [0.0, 1e-3, 0.01, 0.05])
def test_single_warped_quad_rigid_body_energy(h):
    """One 1 x 1 m quad, grid 3 lifted by h: p^T K p of the 6 rigid motions ~ 0 (nastran_fe and shell.py)."""
    from flaap.structures.plate import OrthotropicMaterial
    from flaap.structures.shell import shell_quad_matrices
    X = np.array([[[0, 0, 0], [1, 0, 0], [1, 1, h], [0, 1, 0]]], float)
    A, D, S = _section()
    K1 = NF.section_quad_matrices(X, np.array([0.002]), A[None], D[None], S[None], None, np.array([5.4]))[0][0]
    K2 = shell_quad_matrices(X, 0.002, OrthotropicMaterial.isotropic(70e9, 0.3, 2700.0))[0][0]
    Pm = _rigid(X[0])
    for K in (K1, K2):
        scale = np.linalg.eigvalsh(K).max()
        e = np.abs(np.diag(Pm.T @ K @ Pm)) / (scale * np.sum(Pm * Pm, 0))
        assert e.max() < 1e-12


def test_flat_quad_unchanged_by_warp_links():
    from flaap.structures.shell import apply_warp_links
    X = np.array([[[0, 0, 0], [1, 0, 0], [1.2, 1, 0], [0, 0.9, 0]]], float)
    K = np.random.default_rng(0).normal(size=(1, 24, 24))
    assert apply_warp_links(K, X) is K


def _warped_mesh(tmp_path, nx=4, ny=3, size=0.1, warp=0.05):
    rng = np.random.default_rng(7)
    g, gid = [], {}
    for j in range(ny + 1):
        for i in range(nx + 1):
            n = 1 + i + (nx + 1) * j
            gid[i, j] = n
            g.append(f"GRID,{n},,{size * i},{size * j},{warp * size * rng.uniform(-1, 1)!r}")
    q = [f"CQUAD4,{100 + i + nx * j},1,{gid[i, j]},{gid[i + 1, j]},{gid[i + 1, j + 1]},{gid[i, j + 1]}"
         for j in range(ny) for i in range(nx)]
    return _deck(tmp_path, g + q + ["PSHELL,1,1,0.002,1", "MAT1,1,70e9,,0.3,2700.0"], "warped.bdf")


def test_warped_mesh_free_free_has_six_zero_modes(tmp_path, monkeypatch):
    path = _warped_mesh(tmp_path)
    f = NF.build_nastran_fe(path).modes(9).omega / (2 * np.pi)
    assert f[:6].max() < 1e-4 * f[6]
    monkeypatch.setattr(NF, "apply_warp_links", lambda K, X, R=None: K)       # the formulation before 2026-12-14
    f0 = NF.build_nastran_fe(path).modes(9).omega / (2 * np.pi)
    assert f0[:3].max() < 1e-4 * f0[6] and f0[3] > 1e-2 * f0[6]                # only the 3 translations


def test_warped_shell_mesh_rigid_body_energy():
    """Same mesh through flaap.structures.shell (STL / gmsh shells): assembled K has no rigid-body energy."""
    from flaap.structures.plate import OrthotropicMaterial
    from flaap.structures.shell import shell_quad_matrices
    rng = np.random.default_rng(7)
    nx, ny, s = 4, 3, 0.1
    X = np.array([[s * i, s * j, 0.05 * s * rng.uniform(-1, 1)] for j in range(ny + 1) for i in range(nx + 1)])
    conn = np.array([[i + (nx + 1) * j, i + 1 + (nx + 1) * j, i + 1 + (nx + 1) * (j + 1), i + (nx + 1) * (j + 1)]
                     for j in range(ny) for i in range(nx)])
    Ke, _ = shell_quad_matrices(X[conn], 0.002, OrthotropicMaterial.isotropic(70e9, 0.3, 2700.0))
    K = np.zeros((6 * len(X), 6 * len(X)))
    for e, c in enumerate(conn):
        d = (6 * c[:, None] + np.arange(6)).ravel()
        K[np.ix_(d, d)] += Ke[e]
    Pm = _rigid(X)
    e = np.abs(np.diag(Pm.T @ K @ Pm)) / (np.linalg.eigvalsh(K).max() * np.sum(Pm * Pm, 0))
    assert e.max() < 1e-12


# ---------------------------------------------------------------- lumped beam torsional inertia
RHO, AREA, I1, I2, J = 2700.0, 4e-4, 2e-8, 5e-8, 3e-8


def test_lumped_mass_cbeam_has_torsional_inertia_cbar_not(tmp_path):
    Lb = 0.8
    path = _deck(tmp_path, [
        "GRID,1,,0.0,0.0,0.0", f"GRID,2,,{Lb},0.0,0.0", "GRID,3,,0.0,1.0,0.0", f"GRID,4,,{Lb},1.0,0.0",
        "CBEAM,1,1,1,2,0.0,0.0,1.0", f"PBEAM,1,1,{AREA},{I1},{I2},0.0,{J}",
        "CBAR,2,2,3,4,0.0,0.0,1.0", f"PBAR,2,1,{AREA},{I1},{I2},{J}",
        f"MAT1,1,70e9,,0.3,{RHO}"])
    fe = NF.build_nastran_fe(path)
    M = fe.M.toarray()
    lut = {int(g): i for i, g in enumerate(fe.node_ids)}
    ip = 0.5 * RHO * (I1 + I2) * Lb
    for g, want in ((1, ip), (2, ip), (3, 0.0), (4, 0.0)):
        assert M[6 * lut[g] + 3, 6 * lut[g] + 3] == pytest.approx(want, rel=1e-12, abs=1e-30)
        assert M[6 * lut[g], 6 * lut[g]] == pytest.approx(0.5 * RHO * AREA * Lb, rel=1e-12)
    # consistent mass (COUPMASS > 0): the CBEAM carries rho (I1 + I2) L / 3 on the diagonal, the CBAR none.
    # Evidence: MSC pt145 f06 p.13 (validation/01_modal_fe_vs_nastran/input/pt145): with a CBAR torsional term the
    # torsion modes were 0.026 / 0.025 / 0.024 % low; without it they agree to 1e-5 (test_pt145 below).
    Mc = NF.build_nastran_fe(path, lumped=False).M.toarray()
    assert Mc[6 * lut[1] + 3, 6 * lut[1] + 3] == pytest.approx(2 * ip / 3, rel=1e-9)
    assert Mc[6 * lut[3] + 3, 6 * lut[3] + 3] == pytest.approx(0.0, abs=1e-30)
    assert Mc[6 * lut[3] + 3, 6 * lut[4] + 3] == pytest.approx(0.0, abs=1e-30)


def test_lumped_tapered_cbeam_torsional_inertia(tmp_path):
    """PBEAML BAR tapered b 0.02 -> 0.01, h 0.04 -> 0.02: axial inertia at the two ends adds up to
    int rho (I1 + I2) dx and splits by the linear weights (8-piece midpoint rule: within 1 %)."""
    Lb, b0, h0, b1, h1 = 1.0, 0.02, 0.04, 0.01, 0.02
    path = _deck(tmp_path, [
        "GRID,1,,0.0,0.0,0.0", f"GRID,2,,{Lb},0.0,0.0", "CBEAM,1,1,1,2,0.0,0.0,1.0",
        "PBEAML,1,1,,BAR", f",{b0},{h0},0.0,YES,1.0,{b1},{h1},0.0", f"MAT1,1,70e9,,0.3,{RHO}"])
    fe = NF.build_nastran_fe(path)
    M = fe.M.toarray()
    lut = {int(g): i for i, g in enumerate(fe.node_ids)}
    s = np.linspace(0.0, 1.0, 20001)
    b, h = b0 + (b1 - b0) * s, h0 + (h1 - h0) * s
    ipl = RHO * b * h * (b * b + h * h) / 12 * Lb
    trap = getattr(np, "trapezoid", None) or np.trapz
    ia, ib = trap(ipl * (1 - s), s), trap(ipl * s, s)
    assert M[6 * lut[1] + 3, 6 * lut[1] + 3] == pytest.approx(ia, rel=1e-2)
    assert M[6 * lut[2] + 3, 6 * lut[2] + 3] == pytest.approx(ib, rel=1e-2)


# ---------------------------------------------------------------- PBARL sections
def test_pbarl_t2_matches_adapter_values():
    """validation/research/run_2026-12-13/bwb/ADAPTER.txt: PBARL T2 10, 24, 1, 1 -> A 33, I1 2018.386,
    I2 85.25, J 11.16667 (cross-checked there with pyNastran t2_section / section_torsion_constant)."""
    A, i1, i2, j, i12 = NF._section_props("T2", [10.0, 24.0, 1.0, 1.0], "PBARL 4")
    assert (A, i12) == (pytest.approx(33.0), 0.0)
    assert i1 == pytest.approx(2018.386, rel=1e-6) and i2 == pytest.approx(85.25, rel=1e-12)
    assert j == pytest.approx(11.16667, rel=1e-6)


# areas from pyNastran bars.py (*_section functions), DIM1..DIMn
_AREA = {
    "TUBE2": ([1.0, 0.1], lambda d: np.pi * (d[0] ** 2 - (d[0] - d[1]) ** 2)),
    "I": ([10, 6, 4, 0.5, 1, 0.6], lambda d: d[4] * d[1] + (d[0] - d[4] - d[5]) * d[3] + d[2] * d[5]),
    "I1": ([4, 0.5, 9, 10], lambda d: (d[3] - d[2]) * (d[0] + d[1]) + d[2] * d[1]),
    "CHAN": ([4, 10, 0.5, 0.6], lambda d: 2 * d[3] * d[0] + (d[1] - 2 * d[3]) * d[2]),
    "CHAN1": ([3, 0.5, 9, 10], lambda d: d[1] * d[2] + (d[3] - d[2]) * (d[0] + d[1])),
    "CHAN2": ([0.5, 0.6, 6, 8], lambda d: 2 * d[0] * d[2] + (d[3] - 2 * d[0]) * d[1]),
    "T": ([10, 24, 1, 1.2], lambda d: d[0] * d[2] + (d[1] - d[2]) * d[3]),
    "T1": ([8, 4, 0.6, 0.5], lambda d: d[0] * d[2] + d[3] * d[1]),
    "T2": ([10, 24, 1, 1.2], lambda d: d[3] * d[1] + d[2] * (d[0] - d[3])),
    "L": ([4, 6, 0.5, 0.7], lambda d: d[0] * d[2] + (d[1] - d[2]) * d[3]),
    "HAT": ([5, 0.4, 6, 1.5], lambda d: d[2] * d[1] + 2 * (d[3] + d[1]) * d[1] + 2 * (d[0] - 2 * d[1]) * d[1]),
    "HAT1": ([10, 5, 6, 0.4, 0.6], lambda d: d[0] * d[4] + d[0] * d[3] + 2 * (d[1] - d[4] - d[3]) * d[3]),
    "BOX1": ([6, 8, 0.5, 0.6, 0.4, 0.3], lambda d: (d[2] + d[3]) * d[0] + (d[1] - d[2] - d[3]) * (d[4] + d[5])),
    "CROSS": ([6, 1, 8, 0.8], lambda d: d[2] * d[1] + d[3] * d[0]),
    "H": ([6, 1, 8, 0.8], lambda d: d[2] * d[1] + d[3] * d[0]),
    "Z": ([3, 0.5, 9, 10], lambda d: d[0] * (d[3] - d[2]) + d[3] * d[1]),
}


@pytest.mark.parametrize("typ", sorted(_AREA))
def test_pbarl_section_areas_and_positivity(typ):
    d, area = _AREA[typ]
    A, i1, i2, j, i12 = NF._section_props(typ, d, f"PBARL {typ}")
    assert A == pytest.approx(area(d), rel=1e-12)
    assert i1 > 0 and i2 > 0 and j > 0 and i1 * i2 > i12 ** 2


def test_pbarl_l_section_matches_pynastran_formulas():
    """pyNastran l_section (DIM 4, 6, 0.5, 0.5): A 4.75, I12 -6.078947 (I1 / I2 there use a thin-wall
    approximation; FLAAP's are exact for the two rectangles); J = ((b - t2/2) t1^3 + (h - t1/2) t2^3) / 3."""
    A, i1, i2, j, i12 = NF._section_props("L", [4, 6, 0.5, 0.5], "PBARL L")
    assert A == pytest.approx(4.75) and i12 == pytest.approx(-6.078947368, rel=1e-9)
    assert j == pytest.approx((3.75 * 0.125 + 5.75 * 0.125) / 3, rel=1e-12)
    # exact rectangles about the centroid
    yc, zc = (4 * 0.5 * 0.25 + 0.5 * 5.5 * 3.25) / 4.75, (4 * 0.5 * 2.0 + 0.5 * 5.5 * 0.25) / 4.75
    assert i1 == pytest.approx(4 * 0.5 ** 3 / 12 + 2 * (0.25 - yc) ** 2 + 0.5 * 5.5 ** 3 / 12 + 2.75 * (3.25 - yc) ** 2)
    assert i2 == pytest.approx(0.5 * 4 ** 3 / 12 + 2 * (2.0 - zc) ** 2 + 5.5 * 0.5 ** 3 / 12 + 2.75 * (0.25 - zc) ** 2)


def test_pbarl_unchanged_types_and_deck(tmp_path):
    """The five types supported before keep their closed formulas; a CBAR with PBARL T2 has the stiffness of a
    PBAR with the adapter's values."""
    bar = (0.02 * 0.05, 0.02 * 0.05 ** 3 / 12, 0.05 * 0.02 ** 3 / 12,
           0.05 * 0.02 ** 3 * (1 / 3 - 0.21 * 0.4 * (1 - 0.4 ** 4 / 12)), 0.0)
    assert NF._section_props("BAR", [0.02, 0.05], "x") == pytest.approx(bar, rel=1e-12)
    h, a, tw, ta = 10.0, 5.0, 0.5, 1.0                       # symmetric I: closed formula kept
    assert NF._section_props("I", [h, a, a, tw, ta, ta], "x") == pytest.approx(
        (2 * a * ta + (h - 2 * ta) * tw, (a * h ** 3 - (a - tw) * (h - 2 * ta) ** 3) / 12,
         (2 * ta * a ** 3 + (h - 2 * ta) * tw ** 3) / 12, (2 * a * ta ** 3 + (h - ta) * tw ** 3) / 3, 0.0), rel=1e-12)
    common = ["GRID,1,,0.0,0.0,0.0", "GRID,2,,50.0,0.0,0.0",
              "CBAR,1,4,1,2,0.0,0.0,-1.0", "MAT1,30,1e7,,0.3,0.1"]
    p1 = _deck(tmp_path, common + ["PBARL,4,30,,T2", ",10.0,24.0,1.0,1.0"], "t2.bdf")
    p2 = _deck(tmp_path, common + ["PBAR,4,30,33.,2018.386,85.25,11.16667"], "pbar.bdf")
    K1, K2 = NF.build_nastran_fe(p1).K.toarray(), NF.build_nastran_fe(p2).K.toarray()
    assert np.allclose(K1, K2, rtol=1e-6, atol=1e-9 * np.abs(K2).max())


# ---------------------------------------------------------------- PBARL / PBEAML transverse-shear factors
# Nastran replaces a PBARL / PBEAML by a PBAR / PBEAM with K1, K2 (f06 UIM 4379).  Numbers below are the ones
# printed there (validation/research/..., see nastran_fe._section_shear).
def _cantilever(tmp_path, prop_lines, name, L=1.0, card="CBAR"):
    """Single-element cantilever along x (grid 1 clamped, element y = basic y) as a built FE."""
    deck = _deck(tmp_path, ["GRID,1,,0.0,0.0,0.0", f"GRID,2,,{L!r},0.0,0.0", f"{card},1,4,1,2,0.0,1.0,0.0",
                            "MAT1,30,70e9,,0.3,2700.0", "SPC1,1,123456,1"] + prop_lines, name)
    return NF.build_nastran_fe(deck)


def _tip_deflection(fe):
    """Tip w (basic z) of the cantilever under a unit tip force in z."""
    lut = {int(g): i for i, g in enumerate(fe.node_ids)}
    F = np.zeros(fe.ndof)
    F[6 * lut[2] + 2] = 1.0
    return fe.static(F)[lut[2], 2]


@pytest.mark.parametrize("card, elem", [("PBARL", "CBAR"), ("PBEAML", "CBEAM")])
def test_pbarl_rod_has_nastran_shear_factor(tmp_path, card, elem):
    """Short deep ROD cantilever (L = 2.5 r): tip deflection = P L^3 / 3EI + P L / (K A G) with K = 0.9 (the
    PBAR / PBEAM that Simcenter prints for a PBARL / PBEAML ROD, pyNastran beam_modes f06 PAGE 5), exactly the
    Timoshenko value, well away from the Euler-Bernoulli one."""
    r, L, Em, G = 0.1, 0.25, 70e9, 70e9 / 2.6
    A, I = np.pi * r * r, np.pi * r ** 4 / 4
    w = _tip_deflection(_cantilever(tmp_path, [f"{card},4,30,,ROD", f",{r!r},0.0"], "rod.bdf", L, elem))
    assert w == pytest.approx(L ** 3 / (3 * Em * I) + L / (0.9 * A * G), rel=1e-9)
    assert w > 1.1 * L ** 3 / (3 * Em * I)


def test_pbarl_rod_tube_equal_pbar_with_printed_factors(tmp_path):
    """PBARL ROD = PBAR with A, I, J and K1 = K2 = 0.9 (the PBAR the f06 prints); PBARL TUBE = PBAR with 0.5."""
    r, ro, ri = 0.1, 0.2, 0.196
    cases = [(["PBARL,4,30,,ROD", f",{r!r}"], np.pi * r * r, np.pi * r ** 4 / 4, 0.9),
             (["PBARL,4,30,,TUBE", f",{ro!r},{ri!r}"], np.pi * (ro ** 2 - ri ** 2), np.pi * (ro ** 4 - ri ** 4) / 4, 0.5)]
    for k, (pb, A, I, kk) in enumerate(cases):
        pbar = [f"PBAR,4,30,{A!r},{I!r},{I!r},{2 * I!r},0.0", ",0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0",
                f",{kk!r},{kk!r},0.0"]
        K1 = _cantilever(tmp_path, pb, f"a{k}.bdf", 0.5).K.toarray()
        K2 = _cantilever(tmp_path, pbar, f"b{k}.bdf", 0.5).K.toarray()
        assert np.allclose(K1, K2, rtol=1e-12, atol=1e-12 * np.abs(K2).max())


@pytest.mark.parametrize("dims, K1, K2", [
    ((6.0, 1.0, 0.1, 0.1), 0.11765, 0.85294),               # aerobeam.f06 UIM 4379, PBEAM 101 / 102 (NX 1/24/13)
    ((6.0, 1.0, 0.05, 0.05), 0.13043, 0.85507),             # aerobeam.f06, PBEAM 301
    ((0.6, 0.2, 0.0025, 0.0025), 0.24528, 0.74843),         # fmondsp.f06 (MSC 2005.1) PBEAM 5
    ((0.05, 0.5, 0.001, 0.001), 0.90876, 0.087591)])        # fmondsp.f06 PBEAM 6
def test_pbeaml_box_shear_factors_match_f06_echo(dims, K1, K2):
    k = NF._section_shear("BOX", dims)
    assert k[0] == pytest.approx(K1, abs=6e-6)
    assert k[1] == pytest.approx(K2, abs=6e-6)


def test_pbarl_without_known_shear_factor_notifies_and_stays_rigid(tmp_path):
    """TYPE BAR: no K in the repository's f06 files -> rigid shear as before, with a notice."""
    import warnings
    from flaap.notices import FlaapNotice
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        w = _tip_deflection(_cantilever(tmp_path, ["PBARL,4,30,,BAR", ",0.2,0.4"], "bar.bdf", 0.5))
    assert any(issubclass(x.category, FlaapNotice) and "TYPE BAR" in str(x.message) and "K1 / K2" in str(x.message)
               for x in rec)
    b, h = 0.2, 0.4                                            # DIM2 = height h along y; load in z -> I = h b^3 / 12
    assert w == pytest.approx(0.5 ** 3 / (3 * 70e9 * h * b ** 3 / 12), rel=1e-9)


def test_pbarl_thick_tube_stays_rigid_with_notice(tmp_path):
    """K = 0.5 of TUBE is evidenced for t / R <= 0.025 only: a thick wall (freedlm PBARL 49: .75 .625) keeps the
    rigid-shear stiffness and gets the notice."""
    import warnings
    from flaap.notices import FlaapNotice
    ro, ri, L = 0.75, 0.625, 0.5
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        w = _tip_deflection(_cantilever(tmp_path, ["PBARL,4,30,,TUBE", f",{ro!r},{ri!r}"], "thick.bdf", L))
    assert any(issubclass(x.category, FlaapNotice) and "TYPE TUBE" in str(x.message) for x in rec)
    assert w == pytest.approx(L ** 3 / (3 * 70e9 * np.pi * (ro ** 4 - ri ** 4) / 4), rel=1e-9)


# ---------------------------------------------------------------- MCID normal to the element, MAT1 checks
def _mcid_deck(tmp_path, field, name):
    return _deck(tmp_path, [
        "GRID,1,,0.0,0.0,0.0", "GRID,2,,1.0,0.0,0.0", "GRID,3,,1.0,0.0,1.0", "GRID,4,,0.0,0.0,1.0",   # x-z plane
        "CORD2R,3,,0.0,0.0,0.0,0.0,0.0,1.0", ",0.0,1.0,0.0",                                   # x axis = basic y
        f"CQUAD4,1,1,1,2,3,4,{field}", "PSHELL,1,8,0.002,8", "MAT8,8,150e9,10e9,0.3,5e9,,,1600.0"], name)


def test_mcid_normal_to_element_falls_back_to_element_axis(tmp_path):
    with pytest.warns(FlaapWarning, match="MCID 3: its x axis is normal to shell element 1"):
        K = NF.build_nastran_fe(_mcid_deck(tmp_path, "3", "mcid.bdf")).K.toarray()
    K0 = NF.build_nastran_fe(_mcid_deck(tmp_path, "0.0", "theta0.bdf")).K.toarray()
    K30 = NF.build_nastran_fe(_mcid_deck(tmp_path, "30.0", "theta30.bdf")).K.toarray()
    assert np.allclose(K, K0, rtol=0, atol=1e-12 * np.abs(K0).max())
    assert not np.allclose(K30, K0, rtol=1e-6, atol=1e-9 * np.abs(K0).max())


@pytest.mark.parametrize("card, bad, odd", [
    ("MAT1,3,2.06+7,580000.,16.7586,.056", True, False),   # freedlm MAT1 3: NX 2251 / MSC 9994 in the f06s
    ("MAT1,3,70e9,,0.7,2700.", True, False),
    ("MAT1,3,325.,125000.,0.3,1.0-3", False, True),         # N2A BWB MAT1 2: no warning in the NX 2306 f06 -> notice
    ("MAT1,3,70e9,,0.3,2700.", False, False),
    ("MAT1,3,70e9,26.923e9,0.3,2700.", False, False)])
def test_mat1_plausibility_warning(tmp_path, card, bad, odd):
    path = _deck(tmp_path, ["GRID,1,,0.0,0.0,0.0", "GRID,2,,1.0,0.0,0.0", "CROD,1,1,1,2", "PROD,1,3,1e-4", card])
    import warnings
    from flaap.notices import FlaapNotice
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        deck = NF.read_fe_deck(path)
    hit = [w for w in rec if "unreasonable E, G or NU" in str(w.message) and w.category is FlaapWarning]
    note = [w for w in rec if "E != 2 (1 + NU) G" in str(w.message) and w.category is FlaapNotice]
    assert bool(hit) == bad and bool(note) == odd
    assert deck.mats[3]["E"] == pytest.approx(float(card.split(",")[2].replace("+7", "e7")))  # values used as given


_AEROBEAM = Path(__file__).resolve().parents[1] / "validation" / "43_trim_ha200ad_aerobeam_nx" / "input" / "aerobeam_sym.bdf"


@pytest.mark.skipif(not _AEROBEAM.exists(), reason="validation/43 aerobeam deck not present")
def test_dense_modes_free_free_rejects_false_cholesky():
    """Free-free aerobeam (symmetric half): K - 0 M is singular, but its dense Cholesky 'succeeded' on round-off
    and returned non-modes (10.05, 18.20, 22.95 Hz ...).  The residual check must move to a negative shift."""
    import scipy.linalg as sla
    with pytest.warns(FlaapWarning):                              # DEQATN / DOPTPRM: not structural
        fe = NF.build_nastran_fe(str(_AEROBEAM), unsupported="ignore")
    Kr, Mr, _ = fe.reduced()
    K, M = Kr.toarray(), Mr.toarray()
    w2, v = NF._dense_modes(K, M, 8, 0.0)
    res = np.linalg.norm(K @ v - (M @ v) * w2, axis=0) / (np.abs(K).max() * np.linalg.norm(v, axis=0))
    assert res.max() < 1e-8
    mu = sla.eigh(M, K + M, eigvals_only=True)[::-1]            # independent: K + M is positive definite
    ref = np.sort(1.0 / mu[mu > 1e-12] - 1.0)[:8]
    f, fr = np.sqrt(np.abs(w2)) / (2 * np.pi), np.sqrt(np.abs(ref)) / (2 * np.pi)
    assert np.allclose(f[2:], fr[2:], rtol=1e-6)
    assert f[:2].max() < 1e-3 * f[2]


# ---------------------------------------------------------------- CBAR field 9: old orientation flag F
def _bar_pair(tmp_path, name, bar, baror=None):
    lines = ["GRID,1,,0.0,0.0,0.0", "GRID,2,,1.0,0.0,0.0", "GRID,3,,2.0,0.0,0.0", "GRID,9,,0.0,0.3,1.0",
             f"CBAR,1,1,1,2,{bar}", f"CBAR,2,1,2,3,{bar}", "PBAR,1,1,4e-4,2e-8,5e-8,3e-8",
             "MAT1,1,70e9,,0.3,2700.0", "SPC1,1,123456,1"] + ([baror] if baror else [])
    return NF.build_nastran_fe(_deck(tmp_path, lines, name)).K.toarray()


def test_cbar_integer_field9_is_old_orientation_flag(tmp_path):
    """Old NASTRAN CBAR field 9 = F (1: X1-X3 a vector, 2: X1 is grid G0), as the MSC deck pt145 writes it; it
    was 'OFFT 1 not understood'.  F = 1 equals the vector with blank OFFT, F = 2 the G0 form; other integers
    and F = 2 with a real X1 are refused."""
    K_vec = _bar_pair(tmp_path, "vec.bdf", "0.0,0.3,1.0")
    np.testing.assert_allclose(_bar_pair(tmp_path, "f1.bdf", "0.0,0.3,1.0,1"), K_vec, rtol=0, atol=1e-9 * abs(K_vec).max())
    np.testing.assert_allclose(_bar_pair(tmp_path, "f1i.bdf", "0,0,1,1"),                     # integer components
                               _bar_pair(tmp_path, "vec2.bdf", "0.0,0.0,1.0"), rtol=1e-12)
    K_g0 = _bar_pair(tmp_path, "g0.bdf", "9,,")
    np.testing.assert_allclose(_bar_pair(tmp_path, "f2.bdf", "9,,,2"), K_g0, rtol=0, atol=1e-9 * abs(K_g0).max())
    np.testing.assert_allclose(_bar_pair(tmp_path, "baror.bdf", ",,,", "BAROR,,,,,9,,,2"), K_g0,  # BAROR default
                               rtol=0, atol=1e-9 * abs(K_g0).max())
    for bad, name in (("0.0,0.3,1.0,3", "f3.bdf"), ("9.5,,,2", "f2r.bdf")):
        with pytest.raises(NF.NastranCardError, match="flag|field 9"):
            _bar_pair(tmp_path, name, bad)


_PT145 = (Path(__file__).resolve().parents[1] / "validation" / "input_reselection_2026-12-11" / "sources"
          / "nastran_public" / "models" / "aero" / "pt145.bdf")


@pytest.mark.skipif(not _PT145.exists(), reason="pt145 deck not present")
def test_pt145_old_cbar_flag_modes_match_msc_f06():
    """MSC test deck pt145 (CBAR .0 .0 1.0 F=1, COUPMASS 1) against MSC Nastran 2020 pt145.f06 p.13 (REAL
    EIGENVALUES, CYCLES), all six modes to 1e-5.  The consistent CBAR mass has no torsional inertia rho (I1 + I2)
    (it made the torsion modes 2 / 5 / 6 0.026 / 0.025 / 0.024 % low: 236.352 / 703.242 / 1152.833 Hz)."""
    f = np.asarray(NF.build_nastran_fe(str(_PT145)).modes(6).freq_hz)
    ref = np.array([39.96147, 236.4137, 250.4423, 701.4011, 703.4198, 1153.105])
    np.testing.assert_allclose(f, ref, rtol=1e-5)


# ---------------------------------------------------------------- free-flying model: rigid modes are intended
def _flying_beam(tmp_path):
    """Four-grid ROD beam along x, SPC1 on 1 2 4 6 of every grid: z-translation and pitch stay free (2 rigid modes)."""
    return _deck(tmp_path, [f"GRID,{i},,{0.5 * (i - 1)!r},0.0,0.0" for i in range(1, 5)]
                 + [f"CBAR,{i},4,{i},{i + 1},0.0,1.0,0.0" for i in range(1, 4)]
                 + ["MAT1,30,70e9,,0.3,2700.0", "PBARL,4,30,,ROD", ",0.05,0.0", "SPC1,1,1246,1,THRU,4"], "fly.bdf")


def test_free_flying_rigid_modes_true_is_a_notice_not_a_mechanism_warning(tmp_path):
    """rigid_modes true without rigid_body_axes: the modes below rigid_hz are the intended rigid-body modes
    (notice); rigid_modes false keeps the mechanism warning."""
    import warnings
    from flaap.notices import FlaapNotice
    path = _flying_beam(tmp_path)
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        mm, _ = NF.fe_modal_model(path, nmodes=2, rigid=True)
    msgs = [(issubclass(x.category, FlaapNotice), str(x.message)) for x in rec]
    assert not any("mechanism" in m for _, m in msgs)
    assert any(n and "rigid-body mode" in m and "rigid_modes true" in m for n, m in msgs)
    assert [str(x) for x in mm.labels[:2]] == ["rigid1", "rigid2"] and mm.nmodes == 4
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        NF.fe_modal_model(path, nmodes=2, rigid=False)
    assert any("mechanism" in str(x.message) and not issubclass(x.category, FlaapNotice) for x in rec)
