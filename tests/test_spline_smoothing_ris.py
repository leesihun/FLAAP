"""Surface splines with an attachment flexibility (Nastran DZ) and with Wendland functions (SPLINE4 METH RIS).

Consistency checks: limits stated by the MSC Quick Reference Guide (SPLINE4 remarks 1 and 5) and a hand solution."""
import numpy as np
import pytest

from flaap.geometry import Surface, build_mesh
from flaap.structures.spline import (ips_matrices, plate_or_line_spline, rbf_matrix, surface_spline, wendland_c0,
                                     wendland_c2)

RNG = np.random.default_rng(3)
X, Y = np.meshgrid(np.linspace(0.0, 1.0, 4), np.linspace(0.0, 3.0, 7))
XY = np.column_stack([X.ravel(), Y.ravel()])
PTS = np.column_stack([RNG.uniform(0.0, 1.0, 15), RNG.uniform(0.0, 3.0, 15)])
W = np.sin(2.0 * XY[:, 0]) * XY[:, 1] ** 2 + 0.1 * RNG.standard_normal(len(XY))


def _plane(w):
    return np.linalg.lstsq(np.column_stack([np.ones(len(XY)), XY]), w, rcond=None)[0]


def test_ips_flexibility_solves_the_spring_equations():
    """w_node - w_spline = DZ P with loads in equilibrium (guide eqs. 2-60 .. 2-63), solved here without scaling."""
    dz, n = 0.37, len(XY)
    r2 = np.sum((XY[:, None] - XY[None]) ** 2, -1)
    K = np.where(r2 > 0, r2 * np.log(np.where(r2 > 0, r2, 1.0)), 0.0)
    P = np.column_stack([np.ones(n), XY])
    sol = np.linalg.solve(np.block([[K + dz * np.eye(n), P], [P.T, np.zeros((3, 3))]]), np.r_[W, np.zeros(3)])
    q2 = np.sum((PTS[:, None] - XY[None]) ** 2, -1)
    want = q2 * np.log(q2) @ sol[:n] + sol[n] + PTS @ sol[n + 1:]
    G, _ = ips_matrices(XY, PTS, dz=dz)
    assert np.allclose(G @ W, want, atol=1e-9)
    assert np.allclose(rbf_matrix(XY, PTS, "tps", dz=dz) @ W, want, atol=1e-9)      # the same function


def test_flexibility_limits():
    G0, _ = ips_matrices(XY, XY)
    assert np.allclose(G0 @ W, W, atol=1e-9)
    miss = []
    for dz in (0.0, 1e-3, 1e-1, 10.0, 1e4, 1e8):
        G, Gx = ips_matrices(XY, XY, dz=dz)
        for f, fx in ((np.ones(len(XY)), 0.0), (XY[:, 0], 1.0), (XY[:, 1], 0.0)):    # rigid motion stays exact
            assert np.allclose(G @ f, f, atol=1e-8) and np.allclose(Gx @ f, fx, atol=1e-8), dz
        miss.append(np.linalg.norm(G @ W - W))
    assert np.all(np.diff(miss) > 0.0)
    c = _plane(W)
    for dz in (1e6, 1e12):
        G, Gx = ips_matrices(XY, PTS, dz=dz)
        assert np.allclose(G @ W, c[0] + PTS @ c[1:], atol=1e-4) and np.allclose(Gx @ W, c[1], atol=1e-4)
        assert np.allclose(rbf_matrix(XY, PTS, "tps", dz=dz) @ W, c[0] + PTS @ c[1:], atol=1e-4)


@pytest.mark.parametrize("kind", ["wf0", "wf2"])
def test_wendland_spline(kind):
    f = {"wf0": wendland_c0, "wf2": wendland_c2}[kind]
    assert f(np.array([0.0, 2.0, 3.0]), 2.0).tolist() == [1.0, 0.0, 0.0]
    assert f(np.array([1.0]), 2.0)[0] == pytest.approx({"wf0": 0.25, "wf2": 0.0625 * 3.0}[kind])
    assert np.allclose(rbf_matrix(XY, XY, kind, r0=2.5) @ W, W, atol=1e-8)           # through every node
    G = rbf_matrix(XY, PTS, kind, r0=2.5)
    for lin in (lambda p: np.ones(len(p)), lambda p: p[:, 0], lambda p: p[:, 1]):
        assert np.allclose(G @ lin(XY), lin(PTS), atol=1e-9)
    far = np.array([[50.0, -20.0]])                                                   # outside every support: a plane
    near_plane = rbf_matrix(XY, np.vstack([far, 2 * far, 3 * far]), kind, r0=2.5) @ W
    assert near_plane[2] - near_plane[1] == pytest.approx(near_plane[1] - near_plane[0], rel=1e-9)
    with pytest.raises(ValueError, match="radius"):
        rbf_matrix(XY, PTS, kind)
    with pytest.raises(ValueError, match="flexibility"):
        rbf_matrix(XY, PTS, kind, r0=2.5, dz=0.1)


def test_operator_slope_and_routing():
    mesh = build_mesh([Surface("w", (0, 0, 0), 1.0, (0, 3, 0), 1.0, 4, 6)], "none")
    nodes = np.column_stack([XY, np.zeros(len(XY))])
    u = np.zeros((len(XY), 6))
    u[:, 2] = np.sin(XY[:, 0]) + 0.2 * XY[:, 1] ** 2
    for kind, opt in (("ips", {"dz": 1e-4}), ("tps", {"dz": 1e-4}), ("wf2", {"radius": 3.0})):
        op, _ = plate_or_line_spline(mesh, nodes, kind, rotations=False, **opt)
        ref = surface_spline(mesh, nodes, kind, **opt)
        assert np.array_equal(op.h_colloc, ref.h_colloc)
        assert np.allclose(op.h_colloc @ u.ravel(), np.sin(mesh.colloc[:, 0]) + 0.2 * mesh.colloc[:, 1] ** 2,
                           atol=0.05), kind
        inner = (mesh.colloc[:, 1] > 0.5) & (mesh.colloc[:, 1] < 2.5)
        assert np.allclose((op.hx_colloc @ u.ravel())[inner], np.cos(mesh.colloc[inner, 0]), atol=0.15), kind
    plain = surface_spline(mesh, nodes, "ips")
    assert np.array_equal(plain.h_colloc, surface_spline(mesh, nodes, "ips", dz=0.0).h_colloc)
