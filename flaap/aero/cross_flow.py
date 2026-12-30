"""Apparent mass of a body section in two-dimensional cross flow (slender-body theory of bodies that are not round).

A section that moves with the velocity ``v`` through a fluid at rest gives it the momentum per length ``rho A v``.
``A`` is a symmetric 2x2 tensor with the dimension of an area, here in the directions y and z::

    A_ij = -oint phi_j n_i ds,      d phi_j / d n = n_j on the contour,   phi_j -> 0 far away   (n out of the body)

* ellipse with the half-axes ``ry, rz``:  ``A_yy = pi rz^2``, ``A_zz = pi ry^2``; a circle has its own area ``pi r^2``;
* a flat section of the half-width ``a``:  ``pi a^2`` across it, nothing along it;
* any other closed contour: the potential of a panel solution on the polygon of the section points.

``A_yz`` is zero for a section with a horizontal or vertical plane of symmetry.  It couples the directions of a
section that is turned about the body axis: a vertical motion then gives a side force.

Reference: J. N. Newman, Marine Hydrodynamics (MIT Press, 1977), ch. 4 (added mass coefficients).
"""
from __future__ import annotations

import numpy as np

N_PANELS = 160          # panels around a section
FLAT = 0.02             # thickness / width below which a section counts as a flat plate


def ellipse_tensor(ry, rz) -> np.ndarray:
    """Apparent-mass tensors (n, 2, 2) of upright ellipses with the half-axes ``ry, rz``."""
    ry, rz = np.atleast_1d(np.asarray(ry, float)), np.atleast_1d(np.asarray(rz, float))
    A = np.zeros((ry.size, 2, 2))
    A[:, 0, 0], A[:, 1, 1] = np.pi * rz ** 2, np.pi * ry ** 2
    return A


def _panels(P: np.ndarray, n: int) -> np.ndarray:
    """Closed polyline of about ``n`` pieces on the polygon ``P``, finer towards its corners."""
    Q = np.roll(P, -1, axis=0)
    L = np.linalg.norm(Q - P, axis=1)
    m = np.maximum(3, np.round(n * L / L.sum()).astype(int))
    return np.concatenate([p + 0.5 * (1.0 - np.cos(np.pi * np.arange(k) / k))[:, None] * (q - p)
                           for p, q, k in zip(P, Q, m)])


def section_tensor(points, half: bool = False, n: int = N_PANELS) -> np.ndarray:
    """Apparent-mass tensor (2, 2) of one closed section with the corners ``points`` (m, 2) = (y, z).

    ``half``: the points are the y >= 0 half of a section that is symmetric about y = 0; the tensor is that of the
    whole section."""
    P = np.asarray(points, float)
    if half:
        P = np.vstack([P, (P * [-1.0, 1.0])[::-1]])
    size = float(np.ptp(P, axis=0).max())
    if size <= 0.0:
        return np.zeros((2, 2))
    P = P[np.linalg.norm(P - np.roll(P, 1, axis=0), axis=1) > 1e-9 * size]
    # width along and across the longest direction
    c = P - P.mean(axis=0)
    e = np.linalg.svd(c, full_matrices=False)[2]
    a, b = np.ptp(c @ e[0]), np.ptp(c @ e[1])
    if len(P) < 3 or b < FLAT * a:
        return 0.25 * np.pi * (a ** 2 * np.outer(e[1], e[1]) + b ** 2 * np.outer(e[0], e[0]))
    if np.sum(P[:, 0] * np.roll(P[:, 1], -1) - np.roll(P[:, 0], -1) * P[:, 1]) < 0:
        P = P[::-1]                                                 # counter-clockwise: the outward normal is (dz, -dy)
    A0 = _panels(P, n)
    t = np.roll(A0, -1, axis=0) - A0
    ds = np.linalg.norm(t, axis=1)
    t = t / ds[:, None]
    nrm = np.c_[t[:, 1], -t[:, 0]]
    mid = A0 + 0.5 * (np.roll(A0, -1, axis=0) - A0)
    d = mid[:, None, :] - A0[None]                                  # receiver i in the axes of panel j
    x, h = np.einsum("ijk,jk->ij", d, t), np.einsum("ijk,jk->ij", d, nrm)
    np.fill_diagonal(h, 0.0)
    x2 = ds[None] - x
    # integrals over the panel of ln r (single layer) and of d ln r / dn_j (double layer)
    r1, r2 = np.hypot(x, h), np.hypot(x2, h)
    th = np.sign(h) * (np.arctan2(x2, np.abs(h)) + np.arctan2(x, np.abs(h)))
    G = x * np.log(r1) + x2 * np.log(r2) - ds[None] + h * th
    # outer field: phi/2 = int (ln r dphi/dn - phi d ln r/dn) ds / (2 pi),  d ln r / dn_j = -h / r^2
    phi = np.linalg.solve(np.pi * np.eye(len(ds)) - th, G @ nrm)
    A = -np.einsum("ki,k,kj->ij", nrm, ds, phi)
    return 0.5 * (A + A.T)


def section_tensors(sec: dict) -> np.ndarray:
    """Apparent-mass tensors (stations, 2, 2) of one body from its section dict: the contour ``points`` where the body
    has them (``half``: the y >= 0 half), else the ellipse of ``ry, rz``."""
    if sec.get("points") is None:
        return ellipse_tensor(sec["ry"], sec["rz"])
    return np.array([section_tensor(p, bool(sec.get("half"))) for p in sec["points"]])
