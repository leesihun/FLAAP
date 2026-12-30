"""3-D (volume) spline from structural nodes to aero boxes, and the plane tests shared by the spline plan
(:mod:`flaap.launcher.spline_guard`) and the nodal-load transfer (:mod:`flaap.nodal_loads`).

Volume spline (``spline volume``)
---------------------------------
Each displacement component is interpolated over 3-D space by a radial basis function with a linear
polynomial,

    u_c(x) = sum_j a_cj phi(|x - x_j|) + b_c0 + b_c1 x + b_c2 y + b_c3 z,     sum_j a_cj p(x_j) = 0 (p linear),

i.e. the bordered system ``[[A, P], [P^T, 0]] [a; b] = [u; 0]`` with ``A_ij = phi(|x_i - x_j|)`` and the rows
``[1, x_j, y_j, z_j]`` of ``P``.  Formulation as in Lombardi, Parolini & Quarteroni, "Radial basis functions for
inter-grid interpolation and mesh motion in FSI problems", MOX-Report 40/2012, Politecnico di Milano, Sec. 5.1,
eqs. (28)-(31) (printed pp. 13-14; kernel list p. 15), and Joshi, Jaiman & Ollivier-Gooch, arXiv:2005.01971,
Sec. 4.1, eqs. (42)-(45) and the remark after eq. (50): the linear polynomial "is exactly reproduced and recovers
any rigid body translation and rotation in the mapping"; the forces go back by the transpose of the same
interpolation matrix, which keeps the virtual work (their eqs. (38)-(41)).  The MOX report found the thin-plate
kernel with the polynomial term the most robust choice (Sec. 6, printed p. 24); ``kernel`` 'tps' (default,
``phi = r^2 ln r``), 'r3' (``r^3``) and 'r' (``r``, the kernel of :func:`flaap.launcher.builder.body_mode_shapes`)
are available.  Coordinates are centred and scaled by the node extent ``L`` (the tps kernel then differs from the
unscaled one by ``r^2 ln L``, a quadratic the MOX report shows to be immaterial with the polynomial).

The box quantities are taken from the interpolated vector field ``u(x)`` (all three components) with each box's
own normal ``n`` (``mesh.normal``; it may have an x component):

    h   = n . u(x_c),     h_f = n . u(x_f),     h_x = n . (du/dt)(x_c),   t = e_x - (e_x . n) n,

``t`` being the streamwise direction projected on the box plane (on a box with ``n_x = 0``: ``d/dx``).  That is
the linearised normalwash of a box displaced by ``u``: ``w/U = h_x + i k h / b`` (:class:`flaap.aero.gaf.AeroModel`),
for wings, dihedral, winglets, fins and T-tails alike.  Because rigid translations and rotations are reproduced
exactly, the transpose keeps the total force and the moment about every axis.

Degenerate node sets (singular values ``s1 >= s2 >= s3`` of the centred node cloud):

* coincident nodes (within ``1e-9 L``) are merged; their displacements are averaged;
* planar (``s3 / s1 < DEGENERATE_TOL``): the z-like polynomial term is undetermined.  With nodal rotations the
  nodes get two rigidly attached satellite points at ``+-a n_p`` (``u + theta x d``), which makes the cloud 3-D;
  without rotations the polynomial is reduced to the two in-plane axes (the field is then exact for linear
  fields in the node plane, and the boxes should lie in or near that plane) and a notice says so;
* collinear (``s2 / s1 < COLLINEAR_TOL``, a stick / beam model): satellites at ``+-a`` along the two directions
  normal to the line carry the nodal rotations (bending slopes and torsion), so a beam in any 3-D direction
  (dihedral wing, fin, swept stick) transfers its rotations; without rotations a ValueError is raised;
* the satellite offset ``a`` is half the median strip chord of the boxes splined (``offset`` overrides).

Large node counts: the solve is dense, O(m^3) for m data points; the builder passes a 3-D uniform subset of at
most ``spline_nodes`` nodes (:func:`flaap.launcher.spline_guard.volume_subset`).
"""
from __future__ import annotations

import math

import numpy as np

from .spline import COLLINEAR_TOL, SplineOperator, _cached, _strip_chord

PLANE_TOL_DEG = 1.0        # box normals further than this off one plane: a planar spline cannot cover them
DEGENERATE_TOL = 1e-3      # s3 / s1 of the centred node cloud below which the nodes count as planar
MERGE_TOL = 1e-9           # coincident nodes: distance below MERGE_TOL x node extent


# ------------------------------------------------------------------ plane tests
def plane_angle(gamma) -> float:
    """Dihedral [rad] of the plane a planar spline projects on: the median of ``gamma`` (as
    :func:`flaap.structures.spline.surface_spline`), unless that plane misfits some normals by more than
    ``PLANE_TOL_DEG`` while the sign-insensitive principal direction of the normals fits them all (a full-span
    wing given as a right half drawn towards +y and a left half drawn towards -y: gamma 0 and 180 deg, whose
    median can fall on 90 deg)."""
    g = np.asarray(gamma, float).ravel()
    if g.size == 0:
        return 0.0
    med = float(np.median(g))
    if _spread(g, med) <= PLANE_TOL_DEG:
        return med
    nyz = np.stack([-np.sin(g), np.cos(g)], 1)
    w, V = np.linalg.eigh(nyz.T @ nyz)
    ny, nz = V[:, -1]
    alt = float(math.atan2(-ny, nz))
    return alt if _spread(g, alt) < _spread(g, med) else med


def _spread(g, gam) -> float:
    c = np.abs(np.cos(np.asarray(g, float) - gam))      # |n(g) . n(gam)|, n = (0, -sin, cos)
    return float(np.degrees(np.arccos(np.clip(c.min(initial=1.0), 0.0, 1.0))))


def plane_spread(mesh, mask=None, gam=None) -> float:
    """Largest angle [deg] between the (y, z) part of the box normals in ``mask`` and the normal of the plane a
    planar spline projects on (:func:`plane_angle` of the boxes, or ``gam``).  Sign-insensitive: parallel planes
    (a wing and a tailplane at another height, a left and a right wing) count as one."""
    m = np.ones(mesh.n, bool) if mask is None else np.asarray(mask, bool)
    if not m.any():
        return 0.0
    nyz = np.asarray(mesh.normal, float)[m][:, 1:]
    nyz = nyz / np.maximum(np.linalg.norm(nyz, axis=1), 1e-30)[:, None]
    g = plane_angle(np.arctan2(-nyz[:, 0], nyz[:, 1])) if gam is None else gam
    c = np.abs(nyz @ np.array([-math.sin(g), math.cos(g)]))
    return float(np.degrees(np.arccos(np.clip(c.min(initial=1.0), 0.0, 1.0))))


# ----------------------------------------------------------------- kernels
def _phi(kernel, r):
    if kernel == "tps":
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(r > 0, r * r * np.log(r), 0.0)
    if kernel == "r3":
        return r ** 3
    if kernel == "r":
        return r
    raise ValueError(f"volume spline kernel {kernel!r}: tps | r3 | r")


def _psi(kernel, r):
    """phi'(r) / r (the gradient of phi(|x - x_j|) is psi (x - x_j)); 0 where r = 0."""
    if kernel == "tps":
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(r > 0, 2.0 * np.log(r) + 1.0, 0.0)
    if kernel == "r3":
        return 3.0 * r
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(r > 0, 1.0 / r, 0.0)


# -------------------------------------------------------------- data points
def _data_points(nodes, idx, rotations, offset):
    """(X (m,3), Wt (m, nn) translation weights, D (m,3) rigid offsets of the data points, info dict)."""
    P = nodes[idx]
    nn = nodes.shape[0]
    ext = float(np.max(np.ptp(P, axis=0))) if len(P) > 1 else 0.0
    if ext <= 0.0:
        raise ValueError("volume spline: the spline nodes coincide (no extent)")
    key = np.round((P - P.min(axis=0)) / (MERGE_TOL * ext)).astype(np.int64)
    _, inv, counts = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    inv = np.asarray(inv).ravel()
    m0 = counts.size
    X0 = np.zeros((m0, 3))
    np.add.at(X0, inv, P)
    X0 /= counts[:, None]
    W0 = np.zeros((m0, nn))
    np.add.at(W0, (inv, idx), 1.0 / counts[inv])
    c = X0.mean(axis=0)
    sv, vt = np.ones(3), np.eye(3)
    if m0 > 1:
        _, s, vt_ = np.linalg.svd(X0 - c, full_matrices=True)
        sv = np.r_[s, np.zeros(3 - s.size)]
        vt = vt_
    r2 = sv[1] / sv[0] if sv[0] > 0 else 0.0
    r3 = sv[2] / sv[0] if sv[0] > 0 else 0.0
    shape = "line" if (m0 < 3 or r2 < COLLINEAR_TOL) else ("plane" if (m0 < 4 or r3 < DEGENERATE_TOL) else "3d")
    info = dict(merged=int(len(idx) - m0), shape=shape, s2=float(r2), s3=float(r3), satellites=0,
                axes=None, ext=ext)
    D = np.zeros((m0, 3))
    if shape == "3d":
        return X0, W0, D, info
    if not rotations:
        if shape == "line":
            raise ValueError(
                f"volume spline: the spline nodes are collinear (s2/s1 = {r2:.1e} < {COLLINEAR_TOL}) and the mode "
                "shapes carry no rotations: the torsion about the node line cannot be recovered.  Provide mode "
                "shapes with rotations (rx, ry, rz) or nodes spread over the chord")
        info["axes"] = vt[:2]                    # planar: polynomial in the node plane only
        return X0, W0, D, info
    dirs = [vt[2]] if shape == "plane" else [vt[1], vt[2]]
    Xs, Ws, Ds = [X0], [W0], [D]
    for e in dirs:
        for sgn in (1.0, -1.0):
            d = sgn * offset * np.asarray(e, float)
            Xs.append(X0 + d)
            Ws.append(W0)
            Ds.append(np.tile(d, (m0, 1)))
    info["satellites"] = int(2 * len(dirs) * m0)
    return np.vstack(Xs), np.vstack(Ws), np.vstack(Ds), info


# ------------------------------------------------------------------- spline
@_cached
def volume_spline(mesh, nodes: np.ndarray, box_mask=None, node_mask=None, rotations=None, kernel: str = "tps",
                  offset: float | None = None) -> SplineOperator:
    """3-D radial-basis spline (see the module docstring) from the structural DOFs (6 per node) to the boxes
    ``box_mask``.  ``rotations``: the mode shapes carry rotations (used only for planar / collinear node sets).
    The returned operator has a ``notice`` attribute (str or None) describing a degenerate-set treatment."""
    from scipy.linalg import lu_factor, lu_solve
    nodes = np.asarray(nodes, float)
    nn = nodes.shape[0]
    bm = np.ones(mesh.n, bool) if box_mask is None else np.asarray(box_mask, bool)
    nmk = np.ones(nn, bool) if node_mask is None else np.asarray(node_mask, bool)
    idx = np.where(nmk)[0]
    if idx.size < 2:
        raise ValueError(f"volume spline: {idx.size} spline node(s); at least 2 are needed")
    if offset is None:
        ch = _strip_chord(mesh, bm) if hasattr(mesh, "strip_id") and hasattr(mesh, "chord") else 0.0
        offset = 0.5 * ch
    ext0 = float(np.max(np.ptp(nodes[idx], axis=0)))
    offset = max(float(offset), 1e-3 * ext0)
    X, Wt, D, info = _data_points(nodes, idx, rotations, offset)
    m = X.shape[0]
    c0 = X.mean(axis=0)
    L = max(float(np.max(np.ptp(X, axis=0))), 1e-300)
    Xs = (X - c0) / L
    axes = np.eye(3) if info["axes"] is None else np.asarray(info["axes"], float)
    npoly = 1 + axes.shape[0]
    A = _phi(kernel, np.linalg.norm(Xs[:, None, :] - Xs[None, :, :], axis=-1))
    Pm = np.hstack([np.ones((m, 1)), Xs @ axes.T])
    big = np.zeros((m + npoly, m + npoly))
    big[:m, :m], big[:m, m:], big[m:, :m] = A, Pm, Pm.T
    rhs = np.vstack([np.eye(m), np.zeros((npoly, m))])
    try:
        lu = lu_factor(big, check_finite=False)
        inv = lu_solve(lu, rhs, check_finite=False)
        if not np.all(np.isfinite(inv)):
            raise np.linalg.LinAlgError
    except (np.linalg.LinAlgError, ValueError):
        inv = np.linalg.pinv(big, rcond=1e-13) @ rhs

    rows = np.where(bm)[0]
    nrm = np.asarray(mesh.normal, float)[bm]
    tdir = np.array([1.0, 0.0, 0.0])[None, :] - nrm[:, 0:1] * nrm          # e_x projected on the box plane

    def basis(Y):
        Ys = (Y - c0) / L
        d = Ys[:, None, :] - Xs[None, :, :]
        r = np.linalg.norm(d, axis=-1)
        return d, r, np.hstack([_phi(kernel, r), np.ones((len(Y), 1)), Ys @ axes.T]) @ inv

    def to_dofs(G):
        """(npts, m) data-point weights -> (npts, 6 nn) rows of n . u."""
        Gt = G @ Wt                                                       # translation weight per node
        Gd = np.einsum("pj,jk,jc->pkc", G, Wt, D, optimize=True)          # sum G w d per node
        H = np.zeros((G.shape[0], nn, 6))
        H[:, :, 0:3] = Gt[:, :, None] * nrm[:, None, :]
        H[:, :, 3:6] = np.cross(Gd, nrm[:, None, :])                      # n . (theta x d) = theta . (d x n)
        return H.reshape(G.shape[0], 6 * nn)

    pc = np.asarray(mesh.colloc, float)[bm]
    pf = np.asarray(mesh.force_point, float)[bm]
    dc, rc, Gc = basis(pc)
    _, _, Gf = basis(pf)
    dB = np.hstack([_psi(kernel, rc) * np.einsum("pjc,pc->pj", dc, tdir), np.zeros((len(pc), 1)),
                    tdir @ axes.T]) / L
    Gx = dB @ inv
    Hc = np.zeros((mesh.n, 6 * nn))
    Hx = np.zeros((mesh.n, 6 * nn))
    Hf = np.zeros((mesh.n, 6 * nn))
    Hc[rows], Hx[rows], Hf[rows] = to_dofs(Gc), to_dofs(Gx), to_dofs(Gf)
    op = SplineOperator(Hc, Hx, Hf)
    notes = []
    if info["merged"]:
        notes.append(f"{info['merged']} coincident node(s) merged (displacements averaged)")
    if info["shape"] != "3d":
        what = ("collinear" if info["shape"] == "line" else "coplanar")
        if info["satellites"]:
            notes.append(f"the spline nodes are {what} (s2/s1 {info['s2']:.1e}, s3/s1 {info['s3']:.1e}): "
                         f"{info['satellites']} satellite points at +-{offset:.3g} m carry the nodal rotations")
        else:
            notes.append(f"the spline nodes are coplanar (s3/s1 {info['s3']:.1e}) and the mode shapes carry no "
                         "rotations: the polynomial part is linear in the node plane only, so boxes off that plane "
                         "get the in-plane field")
    op.notice = "; ".join(notes) or None
    op.info = info
    return op
