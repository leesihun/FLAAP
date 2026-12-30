"""Finite plate spline (FPS): a plate of finite size, made of bending elements, carries the motion of the
structural grids to the aerodynamic points.

Theory: MSC Nastran Aeroelastic Analysis User's Guide 2023.1, "Two Dimensional Finite Plate Spline", eqs. 2-78 ..
2-88 (after Appa 1989).  The displacements ``u`` of the plate mesh minimise

    1/2 u' K u + 1/2 (psi_s u - u_s)' delta^-1 (psi_s u - u_s)

(K: plate stiffness, psi_s: element shape functions at the grids, u_s: grid displacements, delta: flexibility of
the attachments) and the aerodynamic points move with ``psi_a u`` (eq. 2-88).  Against the infinite plate (IPS) the
edges of the plate are free, so the surface curls less beyond the outer grids.

What the guide leaves open is chosen as follows:

* mesh: ``nx`` x ``ny`` (Nastran NELEM x MELEM, 10 x 10) equal elements on the smallest parallelogram with two sides
  along x that holds the aerodynamic points and the grids.  On a parallelogram the bicubic Hermite element
  (Bogner-Fox-Schmit; w, w_x, w_y, w_xy at each corner) is C1, the continuity the guide asks for.
* plate energy ``w_xx^2 + 2 w_xy^2 + w_yy^2`` (Poisson ratio 0), the energy whose infinite-plate limit is the IPS.
* ``dz`` [area] means the same as in the IPS (``dz = 16 pi D / k``); 0 makes the plate pass through the grids as
  far as its mesh can (more grids than the mesh resolves are fitted in the least-squares sense).
"""
from __future__ import annotations

import numpy as np

_RIGID = 1e-6                 # square root of the attachment flexibility that stands for "rigid"


def _hermite(t: np.ndarray, n: int, order: int) -> np.ndarray:
    """Cubic Hermite basis on [0, 1] cut into ``n`` elements: (P, 2 (n + 1)) values of the ``order``-th
    derivative; the unknowns per knot are the value and (slope x element length)."""
    t = np.asarray(t, float)
    e = np.clip((t * n).astype(int), 0, n - 1)
    s, o = t * n - e, np.ones_like(t)
    z = 0.0 * o
    f = {0: (1 - 3 * s**2 + 2 * s**3, s - 2 * s**2 + s**3, 3 * s**2 - 2 * s**3, s**3 - s**2),
         1: (6 * s**2 - 6 * s, 1 - 4 * s + 3 * s**2, 6 * s - 6 * s**2, 3 * s**2 - 2 * s),
         2: (12 * s - 6 * o, 6 * s - 4 * o, 6 * o - 12 * s, 6 * s - 2 * o)}[order]
    H = np.zeros((t.size, 2 * (n + 1)))
    r = np.arange(t.size)
    for k, fk in enumerate(f):
        H[r, 2 * e + k] = (fk + z) * float(n) ** order
    return H


class FinitePlate:
    """Finite plate through the points ``grids`` (n, 2) of the plane (x downstream, s).

    ``region``: further points the plate has to cover (the aerodynamic points).  ``slopes``: indices of the grids
    whose slopes dw/dx and dw/ds are given as well (SPLINE6 / FPS6).  :meth:`evaluate` returns matrices that act on
    ``[w(grids), dw/dx(grids[slopes]), dw/ds(grids[slopes])]``."""

    def __init__(self, grids, region=None, nx: int = 10, ny: int = 10, dz: float = 0.0, slopes=None):
        g = np.asarray(grids, float)[:, :2]
        pts = g if region is None else np.vstack([g, np.asarray(region, float)[:, :2]])
        self.nx, self.ny = int(nx), int(ny)
        if self.nx < 1 or self.ny < 1:
            raise ValueError("finite plate spline: at least one element in each direction")
        self.shear = _best_shear(pts)
        xi = pts[:, 0] - self.shear * pts[:, 1]
        self.origin = np.array([xi.min(), pts[:, 1].min()])
        size = np.array([np.ptp(xi), np.ptp(pts[:, 1])])
        self.size = np.maximum(size, 1e-6 * max(size.max(), 1e-12))
        L = float(self.size.max())
        a, b = self.size / L                                    # plate sides over the longer one
        # bending energy by Gauss integration, one row per strain and point
        q, w = np.polynomial.legendre.leggauss(4)
        X, WX = _gauss(q, w, self.nx)
        Y, WY = _gauss(q, w, self.ny)
        hx, hy = ([_hermite(X, self.nx, o) / a**o for o in range(3)],
                  [_hermite(Y, self.ny, o) / b**o for o in range(3)])
        wt = np.sqrt(np.kron(WX * a, WY * b))[:, None]
        t = self.shear
        xx, xy, yy = np.kron(hx[2], hy[0]), np.kron(hx[1], hy[1]), np.kron(hx[0], hy[2])
        rows = np.vstack([wt * xx, np.sqrt(2.0) * wt * (xy - t * xx), wt * (yy - 2 * t * xy + t * t * xx)])
        R = np.linalg.qr(rows, mode="r")
        # attachments: delta = D / (k L^2) = dz / (16 pi L^2); slopes are made dimensionless by L
        val, dx, ds = self._basis(g)
        blocks, n = [val], g.shape[0]
        idx = np.arange(0) if slopes is None else np.asarray(slopes, int)
        if idx.size:
            blocks += [L * dx[idx], L * ds[idx]]
        A = np.vstack(blocks)
        d = max(float(np.sqrt(dz / (16.0 * np.pi)) / L) if dz else 0.0, _RIGID)
        rhs = np.vstack([np.zeros((R.shape[0], A.shape[0])), np.eye(A.shape[0]) / d])
        self.motion = np.linalg.lstsq(np.vstack([R, A / d]), rhs, rcond=None)[0]
        self.motion[:, n:] *= L
        self.fit = A @ self.motion

    def _basis(self, p):
        p = np.asarray(p, float)[:, :2]
        u = (np.column_stack([p[:, 0] - self.shear * p[:, 1], p[:, 1]]) - self.origin) / self.size
        c = np.clip(u, 0.0, 1.0)
        h = [[_hermite(c[:, k], n, o) / self.size[k] ** o for o in (0, 1)] for k, n in enumerate((self.nx, self.ny))]
        kr = lambda P, Q: (P[:, :, None] * Q[:, None, :]).reshape(P.shape[0], -1)      # noqa: E731
        val, dxi, deta = kr(h[0][0], h[1][0]), kr(h[0][1], h[1][0]), kr(h[0][0], h[1][1])
        out = (u - c) * self.size                               # outside the plate: its edge continued straight
        if np.any(out):
            val = val + out[:, :1] * dxi + out[:, 1:] * deta
        return val, dxi, deta - self.shear * dxi

    def evaluate(self, pts):
        """(G, Gx): displacement and its x-derivative at ``pts``."""
        val, dx, _ = self._basis(pts)
        return val @ self.motion, dx @ self.motion


def _gauss(q, w, n):
    e = np.arange(n)[:, None]
    return ((e + 0.5 * (q + 1.0)) / n).ravel(), np.tile(0.5 * w / n, n)


def _best_shear(p) -> float:
    """dx/ds of the parallelogram with the smallest chord that holds the points (0 when nothing is gained)."""
    from scipy.optimize import minimize_scalar
    ds = np.ptp(p[:, 1])
    if ds < 1e-9 * max(np.ptp(p[:, 0]), 1e-12):
        return 0.0
    width = lambda t: np.ptp(p[:, 0] - t * p[:, 1])             # noqa: E731  (convex in t)
    lim = 2.0 * np.ptp(p[:, 0]) / ds
    if lim <= 0.0:
        return 0.0
    t = float(minimize_scalar(width, bounds=(-lim, lim), method="bounded", options={"xatol": 1e-9 * lim}).x)
    return t if width(t) < 0.999 * width(0.0) else 0.0
