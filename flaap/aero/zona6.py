"""Wing-body unsteady subsonic panel method (ZONA6-type).

Lifting surfaces keep the doublet-lattice boxes (unknown pressure jumps ``dCp``); bodies are closed 3-D
surfaces of flat quadrilateral panels carrying constant-strength unsteady **sources** ``sigma``.  The two sets
are solved together in the frequency domain (``exp(+i w t)``)::

    [ D_ww   V_wb ] [ dCp   ]   [ W_w ]      W_w = dh/dx + i k/b h              (wing normalwash / U)
    [ D_bw   V_bb ] [ sigma ] = [ W_b ]      W_b = n.dd/dx + i k/b n.d          (body normal velocity / U)

* ``D_ww`` is the DLM normalwash AIC, ``D_bw`` the same doublet-lattice kernel evaluated at the body panel
  centroids (normal component in the y-z plane; the steady part includes the axial velocity times ``n_x``).
* ``V_wb`` / ``V_bb`` are the velocities of unit source panels.  The compressible free-space source
  ``G = -exp(i W (M x0 - R)) / (4 pi R)``, ``R^2 = x0^2 + beta^2 (y0^2 + z0^2)``, ``W = w / (a beta^2)`` is split
  into its steady Prandtl-Glauert part, integrated exactly over the panel (Hess-Smith formulas in the stretched
  coordinates ``x / beta``), and the smooth unsteady remainder, integrated by Gauss quadrature.
* Body pressure: ``Cp = -2 (i k/b phi + dphi/dx) + Cp_doublet`` where ``Cp_doublet`` is the pressure field of
  the wing pressure-doublet sheets (acceleration potential, same kernel the DLM is derived from).
* Generalized forces: wing boxes ``h^T A dCp`` (boxes flagged ``interior`` -- carry-through boxes inside a
  body -- are left out: their load reaches the structure as body pressure); body panels ``-(n.d)^T A Cp``.

This follows the structure of ZONA6 (Chen, Lee & Liu, J. Aircraft 1993; ZAERO Theoretical Manual) with two
simplifications: the body carries sources only (no body doublets / body wake), and the unsteady remainder of
the source kernel uses Gauss points.  The method is linear about the free stream (no steady thickness effects).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from ..geometry import AeroMesh
from .dlm import DLM, _PairBlock, still_plane_boxes
from .vlm import induced_velocity_matrix

_GQ4_X, _GQ4_W = np.polynomial.legendre.leggauss(4)
_NEAR = 4.0          # receivers closer than _NEAR panel diameters use 4 x 4 Gauss points for the remainder


# ====================================================================== body panels
@dataclass
class BodyPanels:
    """Closed body surface(s) of flat quads; ``corners`` ordered so that the normal points outward."""

    corners: np.ndarray                  # (Nb,4,3)
    body_id: np.ndarray                  # (Nb,)
    names: list[str]
    symmetry: str = "none"               # 'none' | 'symmetric' | 'antisymmetric' (half body y >= 0)
    ring: np.ndarray | None = None       # (Nb,) axial station index (plots)
    struct_nodes: list = field(default_factory=list)   # per body: structural node indices (spline)
    sections: list | None = None         # per body: dict(xs, yc, zc, ry, rz) of its axial stations (slender body model);
    #                                      point sections also points (stations, m, 2) and half (points of y >= 0 only)

    def __post_init__(self):
        c = np.asarray(self.corners, float)
        self.corners = c
        self.n = c.shape[0]
        d1 = c[:, 2] - c[:, 0]
        d2 = c[:, 3] - c[:, 1]
        cr = np.cross(d1, d2)
        self.area = 0.5 * np.linalg.norm(cr, axis=1)
        self.normal = cr / np.maximum(2 * self.area, 1e-300)[:, None]
        self.centroid = c.mean(axis=1)
        self.diam = np.maximum(np.linalg.norm(d1, axis=1), np.linalg.norm(d2, axis=1))
        # collocation point: centroid moved a hair outward (keeps the self-influence on the fluid side)
        self.colloc = self.centroid + 1e-7 * self.diam[:, None] * self.normal

    def image(self) -> "BodyPanels":
        c = self.corners.copy()
        c[:, :, 1] *= -1
        c = c[:, ::-1]                    # reversed order keeps the normal outward
        return BodyPanels(c, self.body_id, self.names, "none", self.ring)

    @property
    def is_cap(self) -> np.ndarray:
        """Flat end-cap triangles (a repeated corner): they close the body but carry no side load."""
        return np.linalg.norm(self.corners[:, 0] - self.corners[:, 3], axis=1) < 1e-12 * np.maximum(self.diam, 1e-300)

    @property
    def wetted_area(self) -> float:
        return float(self.area.sum())

    @property
    def volume(self) -> float:
        """Enclosed volume of the whole body (divergence theorem; a half body counts twice)."""
        if self.symmetry in ("symmetric", "antisymmetric"):
            # V = int y n_y dA: the open cut at y = 0 adds nothing
            return 2.0 * float(np.sum(self.area * self.centroid[:, 1] * self.normal[:, 1]))
        return float(np.sum(self.area * np.einsum("ij,ij->i", self.centroid, self.normal)) / 3.0)


def _rings_to_panels(X, Y, Z, closed: bool):
    """Grid (na, nt) of section points -> quads (outward for counter-clockwise sections seen from +x)."""
    na, nt = X.shape
    quads, ring = [], []
    jmax = nt if closed else nt - 1
    for i in range(na - 1):
        for j in range(jmax):
            j2 = (j + 1) % nt
            p = [(X[i, j], Y[i, j], Z[i, j]), (X[i, j2], Y[i, j2], Z[i, j2]),
                 (X[i + 1, j2], Y[i + 1, j2], Z[i + 1, j2]), (X[i + 1, j], Y[i + 1, j], Z[i + 1, j])]
            quads.append(p)
            ring.append(i)
    return np.asarray(quads, float), np.asarray(ring, int)


def _axial_stations(n: int) -> np.ndarray:
    """0..1 with cosine clustering at both ends (nose and tail)."""
    return 0.5 * (1 - np.cos(np.linspace(0, np.pi, n + 1)))


def body_of_revolution(name: str, nose, length: float, radius, n_axial: int = 16, n_circ: int = 12,
                       half: bool = False, shape: str = "ellipsoid", body_id: int = 0, cap: bool = True) -> BodyPanels:
    """Axisymmetric body along +x from ``nose`` (x, y, z).

    ``radius``: maximum radius (with ``shape`` ellipsoid | ogive (tangent-ogive nose 25 %, cylinder,
    boat tail 15 %) | cylinder (blunt ends)) or a callable ``r(xi)`` of the axial fraction ``xi``.
    ``half``: only the y >= 0 half (symmetric aero models); ``n_circ`` then counts the half circle.
    ``cap``: close a blunt end (cylinder) by flat panels (config ``body_caps``).
    """
    xi = _axial_stations(n_axial)
    if callable(radius):
        r = np.asarray([float(radius(t)) for t in xi])
    else:
        R = float(radius)
        if shape == "ellipsoid":
            r = R * np.sqrt(np.clip(1 - (2 * xi - 1) ** 2, 0, None))
        elif shape == "ogive":
            fn, ft = 0.25, 0.15
            r = np.where(xi < fn, R * np.sqrt(np.clip(1 - ((fn - xi) / fn) ** 2, 0, None)),
                         np.where(xi > 1 - ft, R * (1 - 0.5 * ((xi - 1 + ft) / ft) ** 2), R))
        elif shape == "cylinder":
            r = np.full_like(xi, R)
        else:
            raise ValueError(f"unknown body shape {shape!r} (ellipsoid | ogive | cylinder)")
    return body_from_sections(name, np.asarray(nose, float)[0] + length * xi,
                              np.full_like(xi, float(nose[1])), np.full_like(xi, float(nose[2])),
                              r, r, n_circ, half, body_id, cap=cap)


def body_from_sections(name, xs, yc, zc, ry, rz, n_circ: int = 12, half: bool = False, body_id: int = 0,
                       cap: bool = True) -> BodyPanels:
    """Body from elliptic sections (centre ``yc, zc``, half-axes ``ry, rz`` at stations ``xs``).

    A blunt end (radius > 0 at the first / last station) is closed by a flat cap of panels.
    """
    xs, yc, zc, ry, rz = (np.asarray(a, float) for a in (xs, yc, zc, ry, rz))
    if half:
        th = np.linspace(-0.5 * np.pi, 0.5 * np.pi, n_circ + 1)
    else:
        th = np.linspace(0, 2 * np.pi, n_circ + 1)[:-1]
    # counter-clockwise seen from +x  (y = cos, z = sin) -> outward normals with the ordering below
    Y = yc[:, None] + ry[:, None] * np.cos(th)[None]
    Z = zc[:, None] + rz[:, None] * np.sin(th)[None]
    X = np.repeat(xs[:, None], th.size, axis=1)
    q, ring = _rings_to_panels(X, Y, Z, closed=not half)
    parts, rings = [q], [ring]
    if cap:
        for end, sgn in ((0, -1), (-1, 1)):
            if max(ry[end], rz[end]) > 1e-9 * max(1.0, float(np.ptp(xs))):
                cx, cy, cz = xs[end], yc[end], (zc[end])
                pts = np.c_[X[end], Y[end], Z[end]]
                ctr = np.array([cx, cy if not half else cy, cz])
                quads = []
                m = len(pts) if not half else len(pts) - 1
                for j in range(m):
                    a, b = pts[j], pts[(j + 1) % len(pts)]
                    quads.append([ctr, a, b, ctr] if sgn > 0 else [ctr, b, a, ctr])
                parts.append(np.asarray(quads))
                rings.append(np.full(len(quads), 0 if end == 0 else len(xs) - 2))
    q = np.concatenate(parts)
    bp = BodyPanels(q, np.full(len(q), body_id), [name], "symmetric" if half else "none",
                    np.concatenate(rings), sections=[dict(xs=xs, yc=yc, zc=zc, ry=np.abs(ry), rz=np.abs(rz))])
    # make sure the normals point outward (away from the local axis point)
    axis = np.c_[bp.centroid[:, 0], np.interp(bp.centroid[:, 0], xs, yc), np.interp(bp.centroid[:, 0], xs, zc)]
    rad = bp.centroid - axis
    rad[:, 0] = 0.0
    caps = np.linalg.norm(rad, axis=1) < 1e-9
    flip = np.einsum("ij,ij->i", rad, bp.normal) < 0
    if half:
        flip &= ~caps
    if np.mean(flip[~caps]) > 0.5:
        bp = BodyPanels(bp.corners[:, ::-1], bp.body_id, bp.names, bp.symmetry, bp.ring, sections=bp.sections)
    return bp


def body_from_points(name, X, Y, Z, half: bool = False, body_id: int = 0, cap: bool = False,
                     axis_y=None, axis_z=None) -> BodyPanels:
    """Body from section point lists (ZAERO SEGMESH ITYPE 3): ``X, Y, Z`` (n_stations, n_points).

    ``half``: the points of each section run over the y >= 0 half from the bottom to the top (a body on the
    symmetry plane of a half model; the section is open at y = 0); otherwise each section is a closed polygon.
    ``axis_y, axis_z`` (n_stations,): the section centres used to orient the normals outward and for the end
    caps (default: the mid of the section extents; y = 0 for a half section).  ``cap``: flat end panels at a
    blunt first / last section.
    """
    X, Y, Z = (np.asarray(a, float) for a in (X, Y, Z))
    ns = X.shape[0]
    if axis_y is None:
        axis_y = np.zeros(ns) if half else 0.5 * (Y.max(1) + Y.min(1))
    if axis_z is None:
        axis_z = 0.5 * (Z.max(1) + Z.min(1))
    axis_y, axis_z = np.asarray(axis_y, float), np.asarray(axis_z, float)
    q, ring = _rings_to_panels(X, Y, Z, closed=not half)
    parts, rings = [q], [ring]
    if cap:
        for end in (0, -1):
            pts = np.c_[X[end], Y[end], Z[end]]
            if np.ptp(pts[:, 1]) + np.ptp(pts[:, 2]) > 1e-9 * max(1.0, float(np.ptp(X))):
                ctr = np.array([X[end, 0], axis_y[end], axis_z[end]])
                m = len(pts) - 1 if half else len(pts)
                qs = [[ctr, pts[j], pts[(j + 1) % len(pts)], ctr] if end else
                      [ctr, pts[(j + 1) % len(pts)], pts[j], ctr] for j in range(m)]
                parts.append(np.asarray(qs))
                rings.append(np.full(m, 0 if end == 0 else ns - 2))
    q = np.concatenate(parts)
    xs = X[:, 0]
    sec = dict(xs=xs, yc=axis_y, zc=axis_z,
               ry=np.max(np.abs(Y - axis_y[:, None]), axis=1), rz=np.max(np.abs(Z - axis_z[:, None]), axis=1),
               points=np.stack([Y, Z], axis=2), half=bool(half))
    bp = BodyPanels(q, np.full(len(q), body_id), [name], "symmetric" if half else "none", np.concatenate(rings),
                    sections=[sec])
    axis = np.c_[bp.centroid[:, 0], np.interp(bp.centroid[:, 0], xs, axis_y), np.interp(bp.centroid[:, 0], xs, axis_z)]
    rad = bp.centroid - axis
    rad[:, 0] = 0.0
    ok = np.linalg.norm(rad, axis=1) > 1e-9
    flip = np.einsum("ij,ij->i", rad, bp.normal) < 0
    if ok.any() and np.mean(flip[ok]) > 0.5:
        bp = BodyPanels(bp.corners[:, ::-1], bp.body_id, bp.names, bp.symmetry, bp.ring, sections=bp.sections)
    return bp


def body_from_table(name: str, nose, kind: str, table, length: float, n_axial: int = 16, n_circ: int = 12,
                    half: bool = False, body_id: int = 0, cap: bool | None = None) -> BodyPanels:
    """Body of a section table (config ``body_sectionsN``; ZAERO BODY7 / SEGMESH).

    ``nose`` (x, y, z): the body axis point of bodyN; ``x`` of the table is measured from the nose, the section
    offsets from the axis (y, z).  ``kind`` / ``table`` (one row per station):

    * ``profile``  rows (x, r): radius profile, linear between the rows, sampled at the ``n_axial`` cosine stations
      of the built-in shapes (ends closed by flat caps where blunt unless ``cap`` False);
    * ``circle``   rows (x, r): circular sections at exactly these stations;
    * ``ellipse``  rows (x, dy, dz, ry, rz): elliptic sections, centre offset (dy, dz), half-axes ry, rz;
    * ``points``   rows (x, y_1 .. y_n, z_1 .. z_n): section point lists (offsets from the axis; on a half model
      the points of a body on the symmetry plane run over y >= 0 from the bottom to the top).

    ``circle`` / ``ellipse`` / ``points`` are open at both ends (as a ZAERO SEGMESH body) unless ``cap`` is True.
    ``n_circ``: panels around the section of circle / ellipse (the half section on a half model).
    """
    x0, y0, z0 = (float(c) for c in nose)
    T = np.asarray(table, float)
    if T.ndim != 2 or T.shape[0] < 2:
        raise ValueError(f"body {name}: a section table needs at least two stations")
    x = T[:, 0]
    if np.any(np.diff(x) <= 0):
        raise ValueError(f"body {name}: the section stations x must increase")
    kind = str(kind).lower()
    if kind == "profile":
        L = float(length) if length and length > 0 else float(x[-1])
        xi = _axial_stations(n_axial)
        r = np.interp(L * xi, x, T[:, 1])                   # constant beyond the last row
        xs = x0 + L * xi
        return body_from_sections(name, xs, np.full_like(xs, y0), np.full_like(xs, z0), r, r, n_circ, half, body_id,
                                  cap=True if cap is None else bool(cap))
    cap = bool(cap) if cap is not None else False
    if kind == "circle":
        r = T[:, 1]
        return body_from_sections(name, x0 + x, np.full_like(x, y0), np.full_like(x, z0), r, r, n_circ, half,
                                  body_id, cap=cap)
    if kind == "ellipse":
        return body_from_sections(name, x0 + x, y0 + T[:, 1], z0 + T[:, 2], T[:, 3], T[:, 4], n_circ, half,
                                  body_id, cap=cap)
    if kind == "points":
        npt = (T.shape[1] - 1) // 2
        if T.shape[1] != 2 * npt + 1 or npt < 2:
            raise ValueError(f"body {name}: points rows are x, y_1 .. y_n, z_1 .. z_n")
        Y = y0 + T[:, 1:1 + npt]
        Z = z0 + T[:, 1 + npt:]
        Xg = np.repeat((x0 + x)[:, None], npt, axis=1)
        return body_from_points(name, Xg, Y, Z, half, body_id, cap,
                                axis_y=np.full_like(x, y0) if half else None)
    raise ValueError(f"body {name}: unknown section kind {kind!r} (profile | circle | ellipse | points)")


def body_from_nodes(name: str, nodes: np.ndarray, n_axial: int = 20, n_circ: int = 12, half: bool = False,
                    body_id: int = 0) -> BodyPanels:
    """Elliptic-section body fitted to a fuselage node cloud (FE skin nodes).

    At each of ``n_axial + 1`` stations the nodes of the slice give the section centre (mid of the extents)
    and the half-axes (half extents in y and z); the nose and tail stations close to a point.
    """
    P = np.asarray(nodes, float)
    x0, x1 = float(P[:, 0].min()), float(P[:, 0].max())
    L = x1 - x0
    xs = x0 + L * _axial_stations(n_axial)
    w = 0.6 * L / max(n_axial, 1)
    yc, zc, ry, rz = (np.zeros_like(xs) for _ in range(4))
    for i, x in enumerate(xs):
        m = np.abs(P[:, 0] - x) <= w
        if m.sum() < 3:
            m = np.argsort(np.abs(P[:, 0] - x))[:8]
        S = P[m]
        ylo, yhi = (-S[:, 1].__abs__().max(), S[:, 1].__abs__().max()) if half else (S[:, 1].min(), S[:, 1].max())
        yc[i] = 0.0 if half else 0.5 * (ylo + yhi)
        ry[i] = 0.5 * (yhi - ylo)
        zc[i] = 0.5 * (S[:, 2].min() + S[:, 2].max())
        rz[i] = 0.5 * (S[:, 2].max() - S[:, 2].min())
    ry[0] = rz[0] = ry[-1] = rz[-1] = 0.0          # closed nose and tail
    if half:
        yc[:] = 0.0
    bp = body_from_sections(name, xs, yc, zc, ry, rz, n_circ, half, body_id, cap=False)
    return bp


def inside_body(points, bp: BodyPanels, chunk: int = 400) -> np.ndarray:
    """True for points enclosed by the body surface (solid angle ~ 4 pi; symmetry image included)."""
    P = np.atleast_2d(np.asarray(points, float))
    sets = [bp] + ([bp.image()] if bp.symmetry in ("symmetric", "antisymmetric") else [])
    om = np.zeros(len(P))
    for b in sets:
        C = b.corners
        for i0 in range(0, len(P), chunk):
            sl = slice(i0, min(len(P), i0 + chunk))
            R = C[None] - P[sl, None, None, :]
            om[sl] += np.sum(_solid_angle_tri(R[..., 0, :], R[..., 1, :], R[..., 2, :])
                             + _solid_angle_tri(R[..., 0, :], R[..., 2, :], R[..., 3, :]), axis=1)
    return np.abs(om) > 2 * np.pi


def merge_bodies(bodies: list[BodyPanels]) -> BodyPanels:
    names, parts, ids, rings, sn, secs = [], [], [], [], [], []
    for k, b in enumerate(bodies):
        secs += list(b.sections) if b.sections else [None]
        names += b.names
        parts.append(b.corners)
        ids.append(np.full(b.n, k))
        rings.append(b.ring if b.ring is not None else np.zeros(b.n, int))
        sn += list(b.struct_nodes) or [None]
    return BodyPanels(np.concatenate(parts), np.concatenate(ids), names, bodies[0].symmetry,
                      np.concatenate(rings), sn, sections=secs)


# ====================================================================== wake behind a blunt base
#: length of the wake tube in base diameters (the lift of a blunt body changes by about 0.4 % when it is doubled)
WAKE_LENGTH = 5.0


def _base_rings(bp: BodyPanels) -> dict:
    """``{body id: panel rows}`` of the last ring of side panels of every body with a blunt rear end (the rear edge of
    the ring has an extent above 2 % of the largest body section)."""
    out, cap = {}, bp.is_cap
    for i in np.unique(bp.body_id):
        rows = np.flatnonzero((bp.body_id == i) & ~cap)
        if not rows.size:
            continue
        c = bp.corners[rows]
        size = max(np.ptp(c[..., 1]), np.ptp(c[..., 2]))
        x_end = c[..., 0].max()
        last = rows[bp.ring[rows] == bp.ring[rows].max()]
        e = bp.corners[last].reshape(-1, 3)
        e = e[e[:, 0] > x_end - 1e-6 * max(np.ptp(c[..., 0]), 1e-300)]
        if max(np.ptp(e[:, 1]), np.ptp(e[:, 2])) > 0.02 * size:
            out[int(i)] = last
    return out


def open_base(bp: BodyPanels) -> BodyPanels:
    """The body without the flat cap at its rear end: the wake tube starts there.  A nose cap stays."""
    drop = np.zeros(bp.n, bool)
    for i, last in _base_rings(bp).items():
        x_end = bp.corners[last][..., 0].max()
        x0 = bp.corners[bp.body_id == i][..., 0].min()
        drop |= (bp.body_id == i) & bp.is_cap & (bp.centroid[:, 0] > x_end - 1e-6 * (x_end - x0))
    if not drop.any():
        return bp
    k = ~drop
    return BodyPanels(bp.corners[k], bp.body_id[k], bp.names, bp.symmetry, bp.ring[k], bp.struct_nodes, bp.sections)


def wake_tube(bp: BodyPanels, wu: float, mach: float = 0.0, length: float = WAKE_LENGTH):
    """Wake behind the blunt ends of the bodies as a tube of constant section, ``(panels, source)``: ``source`` is the
    body panel in front of each tube panel.  None without a blunt end.

    The flow separates at the edge of the base and leaves it as a tube that takes the cross flow of the base with it
    at the speed U, so the normalwash of a tube panel is that of the last body ring with the phase of the distance:
    ``w(x) = w_b exp(-i (w/U) (x - x_b))``.  The tube carries no load.  Its rear end is open."""
    base = _base_rings(bp)
    half = bp.symmetry in ("symmetric", "antisymmetric")
    # panels short against the convected wave and the upstream-running sound wave
    short = 2 * np.pi / (12.0 * wu * max(1.0, mach / (1.0 - mach))) if wu > 0 else np.inf
    quads, src, ids, rings = [], [], [], []
    for i, last in base.items():
        c = bp.corners[last]
        dx = c[..., 0] - c[..., 0].min(1)[:, None]
        rear = np.argsort(-dx, axis=1, kind="stable")[:, :2]          # the two rear corners, in the panel's order
        rear.sort(axis=1)
        a = np.take_along_axis(c, rear[:, 0][:, None, None], 1)[:, 0]
        b = np.take_along_axis(c, rear[:, 1][:, None, None], 1)[:, 0]
        e = np.vstack([a, b])
        on_plane = half and np.min(np.abs(e[:, 1])) < 1e-6 * np.ptp(e[:, 2])
        D = max(np.ptp(e[:, 1]) * (2 if on_plane else 1), np.ptp(e[:, 2]))
        step, xs = min(max(float(dx.max()), 0.1 * D), 0.5 * D, short), [0.0]
        while xs[-1] < length * D * (1 - 1e-9):
            xs.append(min(xs[-1] + step, length * D))
            step = min(1.4 * step, 0.75 * D, max(short, 0.05 * D))
        ex = np.array([1.0, 0.0, 0.0])
        for r in range(len(xs) - 1):
            q = np.stack([a + xs[r + 1] * ex, a + xs[r] * ex, b + xs[r] * ex, b + xs[r + 1] * ex], 1)
            quads.append(q)
            src.append(last)
            ids.append(np.full(len(last), i))
            rings.append(np.full(len(last), r))
    if not quads:
        return None
    q, src = np.concatenate(quads), np.concatenate(src)
    t = BodyPanels(q, np.concatenate(ids), bp.names, bp.symmetry, np.concatenate(rings))
    flip = np.einsum("ij,ij->i", t.normal, bp.normal[src]) < 0
    q[flip] = q[flip][:, ::-1]
    return BodyPanels(q, t.body_id, bp.names, bp.symmetry, t.ring), src


# ====================================================================== source kernel
def _solid_angle_tri(a, b, c):
    """Signed solid angle of triangles (??3) seen from the origin (van Oosterom & Strackee 1983)."""
    na, nb, nc = (np.linalg.norm(v, axis=-1) for v in (a, b, c))
    num = np.einsum("...i,...i->...", a, np.cross(b, c))
    den = na * nb * nc + np.einsum("...i,...i->...", a, b) * nc + np.einsum("...i,...i->...", a, c) * nb \
        + np.einsum("...i,...i->...", b, c) * na
    return 2.0 * np.arctan2(num, den)


def _source_incompressible(P, C):
    """Potential (Np,Nq) and velocity (Np,Nq,3) at points P of unit-density flat source quads C (Nq,4,3).

    ``phi = -1/(4 pi) int dA / r``.  Exact for planar polygons (edge logarithms + solid angle).
    """
    ctr = C.mean(axis=1)
    nrm = np.cross(C[:, 2] - C[:, 0], C[:, 3] - C[:, 1])
    nrm /= np.maximum(np.linalg.norm(nrm, axis=1), 1e-300)[:, None]
    # project the vertices on the mean plane
    Cp = C - np.einsum("qvk,qk->qv", C - ctr[:, None], nrm)[..., None] * nrm[:, None]
    R = P[:, None, None, :] - Cp[None]                       # (Np,Nq,4,3) vertex -> point
    r = np.linalg.norm(R, axis=-1)                           # (Np,Nq,4)
    z = np.einsum("pqk,qk->pq", P[:, None, :] - ctr[None], nrm)
    phi_I = np.zeros(z.shape)
    gt = np.zeros(z.shape + (3,))
    for i in range(4):
        j = (i + 1) % 4
        ed = Cp[:, j] - Cp[:, i]                             # (Nq,3)
        d = np.linalg.norm(ed, axis=-1)
        ok = d > 1e-12 * np.maximum(np.linalg.norm(Cp[:, 2] - Cp[:, 0], axis=-1), 1e-300)
        ds = np.where(ok, d, 1.0)
        t = ed / ds[:, None]
        nu = np.cross(t, nrm)                                # in-plane edge normal, outward for CCW about nrm
        s = r[..., i] + r[..., j]
        with np.errstate(divide="ignore", invalid="ignore"):
            L = np.log(np.maximum(s + ds[None], 1e-300) / np.maximum(s - ds[None], 1e-300 * ds[None] + 1e-300))
        L = np.where(ok[None], L, 0.0)
        sperp = -np.einsum("pqk,qk->pq", R[..., i, :], nu)  # distance to the edge line, + inside
        phi_I += sperp * L
        gt += L[..., None] * nu[None]
    # solid angle of the quad = two triangles
    om = _solid_angle_tri(-R[..., 0, :], -R[..., 1, :], -R[..., 2, :]) + \
        _solid_angle_tri(-R[..., 0, :], -R[..., 2, :], -R[..., 3, :])
    om_abs = np.abs(om)
    I = phi_I - np.abs(z) * om_abs                           # int dA / r
    phi = -I / (4 * np.pi)
    # grad I: in-plane = -sum nu L ; normal = -sign(z) |Omega|  ->  v = -grad(I)/(4 pi)
    sz = np.where(z >= 0, 1.0, -1.0)
    vel = gt / (4 * np.pi) + (sz * om_abs / (4 * np.pi))[..., None] * nrm[None]
    return phi, vel


def _source_steady(P, C, beta: float):
    """Prandtl-Glauert steady source panels: potential and velocity per unit physical source density."""
    Ps = P.copy()
    Ps[:, 0] /= beta
    Cs = C.copy()
    Cs[..., 0] /= beta
    area = 0.5 * np.linalg.norm(np.cross(C[:, 2] - C[:, 0], C[:, 3] - C[:, 1]), axis=1)
    area_s = 0.5 * np.linalg.norm(np.cross(Cs[:, 2] - Cs[:, 0], Cs[:, 3] - Cs[:, 1]), axis=1)
    f = area / np.maximum(beta * area_s, 1e-300)            # phi = f * Phi_stretched
    phi, v = _source_incompressible(Ps, Cs)
    phi = phi * f[None]
    v = v * f[None, :, None]
    v[..., 0] /= beta
    return phi, v


def _gauss_points(C, n):
    """Gauss points (Nq,n*n,3) and weights (Nq,n*n) of bilinear quads."""
    if n == 1:
        ctr = C.mean(axis=1)[:, None]
        area = 0.5 * np.linalg.norm(np.cross(C[:, 2] - C[:, 0], C[:, 3] - C[:, 1]), axis=1)
        return ctr, area[:, None]
    g, w = _GQ4_X, _GQ4_W
    s, t = np.meshgrid(g, g, indexing="ij")
    ws = np.outer(w, w).ravel()
    s, t = s.ravel(), t.ravel()
    N = np.stack([(1 - s) * (1 - t), (1 + s) * (1 - t), (1 + s) * (1 + t), (1 - s) * (1 + t)], 1) / 4
    dNs = np.stack([-(1 - t), (1 - t), (1 + t), -(1 + t)], 1) / 4
    dNt = np.stack([-(1 - s), -(1 + s), (1 + s), (1 - s)], 1) / 4
    X = np.einsum("gv,qvk->qgk", N, C)
    Xs = np.einsum("gv,qvk->qgk", dNs, C)
    Xt = np.einsum("gv,qvk->qgk", dNt, C)
    J = np.linalg.norm(np.cross(Xs, Xt), axis=-1)
    return X, J * ws[None]


def _rem_kernel(d, mach, wu):
    """Unsteady remainder G - G_steady of the source kernel and its field-point gradient for offsets d (...,3)."""
    b2 = 1.0 - mach * mach
    Om = wu * mach / b2                                      # w / (a beta^2) with wu = w / U
    x0 = d[..., 0]
    R = np.maximum(np.sqrt(x0 * x0 + b2 * (d[..., 1] ** 2 + d[..., 2] ** 2)), 1e-12)
    # E = exp(i Om (M x0 - R)) (M = 0: steady kernel, remainder 0), g = -(E - 1) / (4 pi R), in real arithmetic
    th = 0.5 * Om * (mach * x0 - R)
    sh, ch = np.sin(th), np.cos(th)
    s, c1 = 2.0 * sh * ch, -2.0 * sh * sh                    # Im E, Re E - 1
    q = 1.0 / (4 * np.pi * R)
    g = np.empty(R.shape, complex)
    g.real, g.imag = -c1 * q, -s * q
    # grad g = -(i E grad(th) - (E - 1) grad(R) / R) / (4 pi R), grad(th) = Om (M e_x - grad R), grad R = (x, b2 y, b2 z) / R
    a = Om * q
    er, ei = -s * a, (1.0 + c1) * a                          # i E Om / (4 pi R)
    q = q / R
    ar, ai = (er + c1 * q) / R, (ei + s * q) / R
    grad = np.empty(R.shape + (3,), complex)
    re, im = grad.real, grad.imag
    re[..., 0], im[..., 0] = ar * x0 - mach * er, ai * x0 - mach * ei
    for j in (1, 2):
        dj = b2 * d[..., j]
        re[..., j], im[..., j] = ar * dj, ai * dj
    return g, grad


def _remainder(P, X, W, mach, wu):
    """Remainder potential and velocity (Np,Nq) / (Np,Nq,3) with quadrature points X (Nq,ng,3), weights W."""
    g, grad = _rem_kernel(P[:, None, None, :] - X[None], mach, wu)
    return np.sum(g * W[None], axis=-1), np.sum(grad * W[None, :, :, None], axis=-2)


_DUF_X, _DUF_W = np.polynomial.legendre.leggauss(8)
_DUF_X = 0.5 * (_DUF_X + 1)
_DUF_W = 0.5 * _DUF_W


def _remainder_near(P, C, mach, wu):
    """Remainder for receiver/panel pairs P (n,3), C (n,4,3): the quad is split into four triangles at the
    projection of P, each integrated with a Duffy-transformed Gauss rule (removes the 1/R singularity of the
    gradient)."""
    ctr = C.mean(axis=1)
    nrm = np.cross(C[:, 2] - C[:, 0], C[:, 3] - C[:, 1])
    nrm /= np.maximum(np.linalg.norm(nrm, axis=1), 1e-300)[:, None]
    Cp = C - np.einsum("nvk,nk->nv", C - ctr[:, None], nrm)[..., None] * nrm[:, None]
    P0 = P - np.einsum("nk,nk->n", P - ctr, nrm)[:, None] * nrm
    u, v = np.meshgrid(_DUF_X, _DUF_X, indexing="ij")
    wuv = np.outer(_DUF_W, _DUF_W).ravel()
    u, v = u.ravel(), v.ravel()
    gs = np.zeros(len(P), complex)
    vs = np.zeros((len(P), 3), complex)
    for i in range(4):
        A, B = Cp[:, i], Cp[:, (i + 1) % 4]
        a2 = np.einsum("nk,nk->n", np.cross(A - P0, B - P0), nrm)          # 2 x signed area
        X = P0[:, None] + u[None, :, None] * ((A - P0)[:, None] + v[None, :, None] * (B - A)[:, None])
        w = (wuv * u)[None] * a2[:, None]
        g, grad = _rem_kernel(P[:, None] - X, mach, wu)
        gs += np.sum(g * w, axis=1)
        vs += np.sum(grad * w[..., None], axis=1)
    return gs, vs


def source_influence(P, bp: BodyPanels, mach: float, wu: float, chunk: int = 200, steady: dict | None = None):
    """Potential (Np,Nb) and velocity (Np,Nb,3) per unit source density (/U) of all body panels at P,
    symmetry images included.  ``wu = w / U``.  ``steady`` keeps the part without frequency for the next call
    with the same points, body and Mach number."""
    beta = np.sqrt(1.0 - mach * mach)
    sets = [(bp, 1.0)]
    if bp.symmetry in ("symmetric", "antisymmetric"):
        sets.append((bp.image(), 1.0 if bp.symmetry == "symmetric" else -1.0))
    Np = P.shape[0]
    phi = np.zeros((Np, bp.n), complex)
    vel = np.zeros((Np, bp.n, 3), complex)
    unsteady = wu != 0.0 and mach > 0.0
    for ib, (b, f) in enumerate(sets):
        if unsteady:
            X1, W1 = _gauss_points(b.corners, 1)
            X4, W4 = _gauss_points(b.corners, 4)
        for i0 in range(0, Np, chunk):
            sl = slice(i0, min(Np, i0 + chunk))
            if steady is not None and (ib, i0) in steady:
                p_, v_ = steady[ib, i0]
            else:
                p_, v_ = _source_steady(P[sl], b.corners, beta)
                if steady is not None:
                    steady[ib, i0] = p_, v_
            if unsteady:
                dist = np.linalg.norm(P[sl, None, :] - b.centroid[None], axis=-1) / b.diam[None]
                near = dist < _NEAR
                pr, vr = _remainder(P[sl], X1, W1, mach, wu)
                if near.any():
                    rows, cols = np.where(near)
                    mid = dist[rows, cols] >= 1.0                   # 1..4 diameters: 4 x 4 Gauss points
                    if mid.any():
                        g, grad = _rem_kernel(P[sl][rows[mid], None] - X4[cols[mid]], mach, wu)
                        pr[rows[mid], cols[mid]] = np.sum(g * W4[cols[mid]], axis=1)
                        vr[rows[mid], cols[mid]] = np.sum(grad * W4[cols[mid]][..., None], axis=1)
                    cl = ~mid                                       # closer: Duffy triangles
                    if cl.any():
                        g, gv = _remainder_near(P[sl][rows[cl]], b.corners[cols[cl]], mach, wu)
                        pr[rows[cl], cols[cl]] = g
                        vr[rows[cl], cols[cl]] = gv
                p_ = p_ + pr
                v_ = v_ + vr
            phi[sl] += f * p_
            vel[sl] += f * v_
    return phi, vel


# ====================================================================== doublet pressure field
def doublet_pressure(P, mesh: AeroMesh, mach: float, wu: float, nc: int = 4, ns: int = 6, chunk: int = 200):
    """Cp (Np,Nw) at points P per unit dCp of every DLM box (pressure-doublet sheets, symmetry included).

    ``Cp(P) = -(dCp / 4 pi) int_box beta^2 h (1 + i W R) exp(i W (M x0 - R)) / R^3 dA`` with ``h`` the
    height of P above the box plane; the box is integrated with ``nc x ns`` Gauss points.
    """
    b2 = 1.0 - mach * mach
    Om = wu * mach / b2
    gc, wc = np.polynomial.legendre.leggauss(nc)
    gs, ws = np.polynomial.legendre.leggauss(ns)
    sets = [(mesh, 1.0)]
    if mesh.symmetry in ("symmetric", "antisymmetric"):
        sets.append((mesh.image(), 1.0 if mesh.symmetry == "symmetric" else -1.0))
    out = np.zeros((P.shape[0], mesh.n), complex)
    for m, f in sets:
        C = m.corners
        s, t = np.meshgrid(gs, gc, indexing="ij")
        wgt = np.outer(ws, wc).ravel() / 4.0
        s, t = s.ravel(), t.ravel()
        N = np.stack([(1 - s) * (1 - t), (1 + s) * (1 - t), (1 + s) * (1 + t), (1 - s) * (1 + t)], 1) / 4
        X = np.einsum("gv,qvk->qgk", N, C)                   # (Nw,ng,3)
        Wq = m.area[:, None] * wgt[None]
        nrm = m.normal
        for i0 in range(0, P.shape[0], chunk):
            sl = slice(i0, min(P.shape[0], i0 + chunk))
            d = P[sl, None, None, :] - X[None]
            h = np.einsum("pqgk,qk->pqg", d, nrm)
            R = np.sqrt(d[..., 0] ** 2 + b2 * (d[..., 1] ** 2 + d[..., 2] ** 2))
            R = np.maximum(R, 1e-12)
            q = h * Wq[None] / (R * R * R) * (-f * b2 / (4 * np.pi))
            if Om == 0.0:
                out[sl] += np.sum(q, axis=-1)
                continue
            th, w = Om * (mach * d[..., 0] - R), Om * R
            c, s_ = np.cos(th), np.sin(th)
            out.real[sl] += np.sum(q * (c - w * s_), axis=-1)       # (1 + i w) exp(i th)
            out.imag[sl] += np.sum(q * (s_ + w * c), axis=-1)
    return out


# ====================================================================== coupled model
@dataclass
class BodyModes:
    """Mode shapes at the body panel centroids: displacement ``d`` and its x-derivative ``dx`` (Nb,3,nm)."""

    d: np.ndarray
    dx: np.ndarray


def rigid_body_modes(bp: BodyPanels, x_ref: float, kinds=("plunge", "pitch"), z_ref: float = 0.0,
                     y_ref: float = 0.0, bref: float = 1.0) -> BodyModes:
    """Body panels in the rigid / trim-parameter motions of :func:`flaap.aero.gaf.rigid_aero_modes` (same names,
    signs and ``bref`` of the rates), as the full 3-D rigid motion of the panel centroids:

    * ``plunge`` +z, ``sway`` +y; ``pitch`` nose up about y through (x_ref, z_ref); ``roll`` right side up about
      x through (y_ref, z = 0); ``yaw`` nose LEFT about z through (x_ref, y_ref)
    * ``alpha`` (slope -z, no displacement), ``beta`` (wind from the right: slope +y), ``pitch_rate``,
      ``roll_rate``, ``yaw_rate`` (surface velocity of the rotation rate / U per unit rate * bref, no
      displacement): the incidence / rotation-rate columns of the trim, so the body sees them like the wing
      (``trim_parameter_modes`` flips roll_rate / yaw_rate; the caller does the same here)."""
    c = bp.centroid
    x, y, z = c[:, 0] - x_ref, c[:, 1] - y_ref, c[:, 2]
    zero, one = np.zeros(bp.n), np.ones(bp.n)

    def v3(a, b, e):
        return np.stack([a + zero, b + zero, e + zero], 1)
    d, dx = [], []
    for k in kinds:
        if k == "plunge":
            dd, sl = v3(0, 0, one), v3(0, 0, 0)
        elif k == "pitch":
            dd, sl = v3(c[:, 2] - z_ref, 0, -x), v3(0, 0, -one)
        elif k == "sway":
            dd, sl = v3(0, one, 0), v3(0, 0, 0)
        elif k == "roll":
            dd, sl = v3(0, -z, y), v3(0, 0, 0)
        elif k == "yaw":
            dd, sl = v3(-y, x, 0), v3(0, one, 0)
        elif k == "alpha":
            dd, sl = v3(0, 0, 0), v3(0, 0, -one)
        elif k == "beta":
            dd, sl = v3(0, 0, 0), v3(0, one, 0)
        elif k == "pitch_rate":
            dd, sl = v3(0, 0, 0), v3((c[:, 2] - z_ref) / bref, 0, -x / bref)
        elif k == "roll_rate":
            dd, sl = v3(0, 0, 0), v3(0, -z / bref, y / bref)
        elif k == "yaw_rate":
            dd, sl = v3(0, 0, 0), v3(-y / bref, x / bref, 0)
        else:
            raise ValueError(f"rigid body mode {k!r}")
        d.append(dd)
        dx.append(sl)
    if not d:
        return BodyModes(np.zeros((bp.n, 3, 0)), np.zeros((bp.n, 3, 0)))
    return BodyModes(np.stack(d, -1), np.stack(dx, -1))


def trim_parameter_body_modes(bp: BodyPanels, ref, kinds, cref: float, span: float) -> BodyModes:
    """Body columns of :func:`flaap.trim.trim_parameter_modes` (same units and signs: alpha, beta, pitch_rate
    with bref = c_ref/2, roll_rate / yaw_rate with bref = b/2 and flipped to right-wing-down / nose-right)."""
    ref = np.atleast_1d(np.asarray(ref, float))
    x0, y0 = float(ref[0]), float(ref[1]) if ref.size > 1 else 0.0
    z0 = float(ref[2]) if ref.size > 2 else 0.0
    d, dx = [], []
    for k in kinds:
        if k in ("alpha", "beta"):
            m = rigid_body_modes(bp, x0, (k,), z0, y0)
        elif k == "pitch_rate":
            m = rigid_body_modes(bp, x0, (k,), z0, y0, bref=0.5 * cref)
        elif k in ("roll_rate", "yaw_rate"):
            m = rigid_body_modes(bp, x0, (k,), z0, y0, bref=0.5 * span)
            m = BodyModes(-m.d, -m.dx)
        else:
            raise ValueError(f"unknown trim parameter {k!r}")
        d.append(m.d)
        dx.append(m.dx)
    if not d:
        return BodyModes(np.zeros((bp.n, 3, 0)), np.zeros((bp.n, 3, 0)))
    return BodyModes(np.concatenate(d, -1), np.concatenate(dx, -1))


def pad_body_modes(bm: BodyModes, ncol: int) -> BodyModes:
    """Zero columns appended up to ``ncol`` (aero columns the body does not follow, e.g. control surfaces)."""
    n = bm.d.shape[2]
    if n >= ncol:
        return bm
    pad = ((0, 0), (0, 0), (0, ncol - n))
    return BodyModes(np.pad(bm.d, pad), np.pad(bm.dx, pad))


def wing_body_alpha(mesh: AeroMesh | None, bp: BodyPanels, mach: float, x_ref: float = 0.0,
                    interior: np.ndarray | None = None, z_ref: float = 0.0, wake: bool = False, flows=None) -> dict:
    """Steady (k = 0) wing-body solution per radian of incidence (``alpha`` on the wing boxes and on the body).

    Returns lift and nose-up moment about ``x_ref`` per unit q of the exposed wing boxes (``L_wing``,
    ``M_wing``), of the body panels (``L_body``, ``M_body``; the carry-through boxes inside the body lend
    their load to the body) and the pressures (``dcp`` per box, ``cp_body`` per panel).  On a half model the
    numbers are those of the modelled half.  ``wake``: with the wake tube behind blunt bases.  ``flows``: air through the
    bodies (:mod:`flaap.aero.inlet_flow`)."""
    from .gaf import rigid_aero_modes
    modes = rigid_aero_modes(mesh, x_ref, ("alpha",)) if mesh is not None else None
    bm = rigid_body_modes(bp, x_ref, ("alpha",), z_ref)
    zm = Zona6Model(mesh, modes, bp, bm, mach, 1.0, interior=interior, wake=wake)
    if flows is not None:
        from .inlet_flow import InletFlow
        zm.inlet = InletFlow(bp, bm, flows, zm.bref, zm.x_gust0)
    _, _, dcp, _, cpb = zm.solve(0.0, gust=False)
    cpb = np.real(cpb[:, 0])
    fb = -cpb * bp.area
    Fb = fb[:, None] * bp.normal                                            # force / q on each panel
    out = {"cp_body": cpb, "L_body": float(Fb[:, 2].sum()),
           "M_body": float(np.sum(Fb[:, 0] * (bp.centroid[:, 2] - z_ref) - Fb[:, 2] * (bp.centroid[:, 0] - x_ref))),
           "Y_body": float(Fb[:, 1].sum())}
    if mesh is None:
        out.update({"dcp": np.zeros(0), "L_wing": 0.0, "M_wing": 0.0})
        return out
    dcp = np.real(dcp[:, 0])
    fw = dcp * mesh.area * mesh.normal[:, 2] * ~zm.interior
    out.update({"dcp": dcp, "L_wing": float(fw.sum()),
                "M_wing": float(-(fw * (mesh.force_point[:, 0] - x_ref)).sum())})
    return out


def carry_through_links(mesh: AeroMesh, interior: np.ndarray) -> dict:
    """Circulation donors of the carry-through boxes: ``{box: [(exposed box, weight), ...]}``.

    A closed body sheds no vorticity, so the circulation of the wing at the body side continues across the body
    (Helmholtz).  From an interior box the mesh is followed over shared side edges, inboard and outboard, to the
    first exposed box; with an exposed box on both sides the circulation varies linearly between them.  Boxes
    whose edges do not match the neighbouring strip get no entry."""
    interior = np.asarray(interior, bool)
    if not interior.any():
        return {}
    c = mesh.corners
    tol = 1e-6 * max(float(np.ptp(c.reshape(-1, 3), axis=0).max()), 1e-12)
    ed = {(i, s): c[i][[0, 3] if s == 0 else [1, 2]] for i in range(mesh.n) for s in (0, 1)}
    table: dict = {}
    for k, e in ed.items():
        table.setdefault(tuple(np.round(e.ravel() / (10 * tol)).astype(np.int64)), []).append(k)

    def across(i, s):
        """Neighbour over side ``s`` -> (box, the side opposite to the shared one) or None."""
        key = np.round(ed[i, s].ravel() / (10 * tol)).astype(np.int64)
        near = [k for k in table.get(tuple(key), []) if k[0] != i]
        if not near:                                       # rounding boundary: direct search
            near = [k for k, e in ed.items() if k[0] != i and np.abs(e - ed[i, s]).max() < tol]
        if not near:
            return None
        j, sj = max(near, key=lambda k: abs(float(mesh.normal[k[0]] @ mesh.normal[i])))
        return j, 1 - sj

    out = {}
    for i in np.where(interior)[0]:
        ends = []
        for s in (0, 1):
            j, sj, dist, seen = int(i), s, float(mesh.e[i]), {int(i)}
            while True:
                nb = across(j, sj)
                if nb is None or nb[0] in seen:
                    break
                j, sj = nb
                seen.add(j)
                if not interior[j]:
                    ends.append((j, dist + float(mesh.e[j])))
                    break
                dist += 2.0 * float(mesh.e[j])
        if not ends:
            continue
        tot = sum(d for _, d in ends)
        w = [1.0] if len(ends) == 1 else [ends[1][1] / tot, ends[0][1] / tot]
        out[int(i)] = [(j, wt * (1.0 if mesh.normal[j] @ mesh.normal[i] >= 0 else -1.0)) for (j, _), wt in zip(ends, w)]
    return out


class Zona6Model:
    """Coupled wing (DLM) + body (source panel) aerodynamics; API of :class:`flaap.aero.gaf.AeroModel`."""

    #: air flowing through the bodies (flaap.aero.inlet_flow.InletFlow), its forces are added to the solution
    inlet = None

    def __init__(self, mesh: AeroMesh | None, modes, bodies: BodyPanels, body_modes: BodyModes,
                 mach: float, bref: float, x_gust0: float | None = None, interior: np.ndarray | None = None,
                 wake: bool = False, wake_length: float = WAKE_LENGTH):
        """``wake``: the blunt rear ends of the bodies continue as a wake tube (:func:`wake_tube`; the bodies must be
        open there, :func:`open_base`)."""
        if not 0.0 <= mach < 1.0:
            raise ValueError("the ZONA6-type panel method is subsonic (0 <= M < 1)")
        self.wake, self.wake_length = bool(wake), float(wake_length)
        if self.wake and open_base(bodies).n != bodies.n:
            raise ValueError("a body with a wake tube must be open at its blunt rear end (open_base)")
        self.mesh, self.modes, self.bodies, self.bm = mesh, modes, bodies, body_modes
        self.mach, self.bref = float(mach), float(bref)
        nw = 0 if mesh is None else mesh.n
        self.nw, self.nb = nw, bodies.n
        xs = [bodies.corners[:, :, 0].min()] + ([mesh.corners[:, :, 0].min()] if mesh is not None else [])
        self.x_gust0 = float(min(xs)) if x_gust0 is None else x_gust0
        self.interior = np.zeros(nw, bool) if interior is None else np.asarray(interior, bool)
        self.carry = {} if mesh is None else carry_through_links(mesh, self.interior)
        bp = bodies
        if mesh is not None:
            self.dlm = DLM(mesh, mach)
            gam = np.arctan2(-bp.normal[:, 1], bp.normal[:, 2])
            self.nyz = np.hypot(bp.normal[:, 1], bp.normal[:, 2])
            vel = induced_velocity_matrix(mesh, bp.colloc, mach)            # steady, full normal
            self.Dbw0 = np.einsum("bk,bwk->bw", bp.normal, vel)
            self.bw_blocks = [_PairBlock(bp.colloc, gam, mesh, 1.0)]
            if mesh.symmetry in ("symmetric", "antisymmetric"):
                self.bw_blocks.append(_PairBlock(bp.colloc, gam, mesh.image(),
                                                 1.0 if mesh.symmetry == "symmetric" else -1.0))
        self._cache: dict = {}
        self._steady: dict | None = {}                              # source influence without frequency
        #: steady AIC correction (flaap.aero.aic_correction.AICCorrection) of the wing boxes, see wing_operator
        self.correction = None

    # ---------------------------------------------------------------- correction of the wing part
    def wing_operator(self, k: float) -> np.ndarray:
        """Influence matrix of the wing boxes (Nw,Nw) in the presence of the bodies: the body unknowns are eliminated,
        ``D = Dww - Vwb Vbb^-1 Dbw``.  ``D dCp = w`` with ``w`` = wing normalwash plus the wash of the body alone.
        This is the matrix the ``correction`` acts on; the bodies then see the corrected wing pressures."""
        A = self._mats(k)[0]
        nw = self.nw
        return A[:nw, :nw] - A[:nw, nw:] @ np.linalg.solve(A[nw:, nw:], A[nw:, :nw])

    def pitch_pressure(self, k: float, x_ref: float = 0.0) -> np.ndarray:
        """Wing dCp (Nw,) of the unit nose-up pitch of wing and bodies together about ``x = x_ref`` (at k = 0 the lift
        slope loading of the angle of attack)."""
        return self.rigid_pressure(k, x_ref, "pitch")

    def rigid_pressure(self, k: float, x_ref: float = 0.0, kind: str = "pitch") -> np.ndarray:
        """Wing dCp (Nw,) of a unit rigid motion ``kind`` (:func:`rigid_body_modes`) of wing and bodies together about
        ``x = x_ref``, without the correction."""
        import copy
        from .gaf import rigid_aero_modes
        m = copy.copy(self)
        m.correction = None
        m.modes = rigid_aero_modes(self.mesh, x_ref, kinds=(kind,))
        m.bm = rigid_body_modes(self.bodies, x_ref, kinds=(kind,))
        return m.solve(k, gust=False)[2][:, 0]

    def _carry_pressures(self, D: np.ndarray, dcp: np.ndarray) -> np.ndarray:
        """Pressures of the carry-through boxes that go with the (corrected) pressures of the other boxes."""
        i = self.interior
        if i.any():
            dcp = np.array(dcp)
            dcp[i] = -np.linalg.solve(D[np.ix_(i, i)], D[np.ix_(i, ~i)] @ dcp[~i])
        return dcp

    # ---------------------------------------------------------------- matrices
    def _mats(self, k: float):
        key = round(float(k) / self.bref, 14)
        if key in self._cache:
            return self._cache[key]
        wu = float(k) / self.bref
        bp, mesh = self.bodies, self.mesh
        pts = bp.colloc if mesh is None else np.vstack([mesh.colloc, bp.colloc])
        if len(pts) * bp.n > 3_000_000:                             # about 200 MB: compute it anew at every k
            self._steady = None
        phi, vel = source_influence(pts, bp, self.mach, wu, steady=self._steady)
        nw = self.nw
        Vbb = np.einsum("bk,bjk->bj", bp.normal, vel[nw:])
        Pb = -2.0 * (1j * wu * phi[nw:] + vel[nw:, :, 0])                   # body Cp per sigma
        if mesh is None:
            A = Vbb
            Pbw = None
        else:
            Dww = self.dlm.aic(k, self.bref)
            Vwb = np.einsum("wk,wjk->wj", mesh.normal, vel[:nw])
            # Carry-through boxes inside a body lie in its fictitious interior flow; the body panels carry the
            # boundary condition.  The outer flow does not depend on the vorticity inside the body, except for
            # the trailing vortices that leave the body where it closes: a circulation that drops inside the
            # body would put root vortices of the wrong sign into the flow behind it (too little downwash at a
            # tail).  So the circulation of the exposed box at the body side continues through the body.
            # Boxes without a matching neighbour keep Dww x = 0 (the sheet continues the wing vorticity).
            Vwb[self.interior] = 0.0
            if self.carry:
                Dww = np.array(Dww, complex)
                for i, donors in self.carry.items():
                    Dww[i] = 0.0
                    Dww[i, i] = mesh.chord[i]
                    for j, wt in donors:
                        Dww[i, j] -= wt * mesh.chord[j]
            Dbw = self.Dbw0.astype(complex)
            for blk in self.bw_blocks:
                Dbw = Dbw + self.nyz[:, None] * blk.increment(wu, self.mach)
            A = np.block([[Dww, Vwb], [Dbw, Vbb]])
            Pbw = doublet_pressure(bp.colloc, mesh, self.mach, wu)
        if self.wake:
            A, Pb, Pbw = self._with_wake(wu, A, Pb, Pbw)
        out = (A, Pb, Pbw)
        self._cache[key] = out
        return out

    def _with_wake(self, wu: float, A, Pb, Pbw):
        """The matrices of :meth:`_mats` with the wake tubes behind the blunt bases.  The tube sources ``t`` follow
        from the unknowns x and the body normalwash ``r_b`` (which the tube carries downstream):
        ``Vtt t = E r_b - [Dtw Vtb] x``.  They are eliminated, so size and right-hand side stay as without a tube."""
        bp, mesh, nw = self.bodies, self.mesh, self.nw
        w = wake_tube(bp, wu, self.mach, self.wake_length)
        if w is None:
            return A, Pb, Pbw
        tube, src = w
        E = np.zeros((tube.n, bp.n), complex)
        E[np.arange(tube.n), src] = (np.exp(-1j * wu * (tube.centroid[:, 0] - bp.centroid[src, 0]))
                                     / np.hypot(bp.normal[src, 1], bp.normal[src, 2]))
        Vtb = np.einsum("tk,tjk->tj", tube.normal, source_influence(tube.colloc, bp, self.mach, wu)[1])
        pts = [tube.colloc, bp.colloc] + ([] if mesh is None else [mesh.colloc])
        phi, vel = source_influence(np.vstack(pts), tube, self.mach, wu)
        nt, nb = tube.n, bp.n
        Vtt = np.einsum("tk,tjk->tj", tube.normal, vel[:nt])
        Vbt = np.einsum("bk,bjk->bj", bp.normal, vel[nt:nt + nb])
        Pt = -2.0 * (1j * wu * phi[nt:nt + nb] + vel[nt:nt + nb, :, 0])
        At = Vtb
        if mesh is not None:
            gam = np.arctan2(-tube.normal[:, 1], tube.normal[:, 2])
            Dtw = np.einsum("tk,twk->tw", tube.normal, induced_velocity_matrix(mesh, tube.colloc, self.mach)).astype(complex)
            blocks = [(mesh, 1.0)]
            if mesh.symmetry in ("symmetric", "antisymmetric"):
                blocks.append((mesh.image(), 1.0 if mesh.symmetry == "symmetric" else -1.0))
            nyz = np.hypot(tube.normal[:, 1], tube.normal[:, 2])[:, None]
            for m, f in blocks:
                Dtw += nyz * _PairBlock(tube.colloc, gam, m, f).increment(wu, self.mach)
            At = np.hstack([Dtw, Vtb])
        Y = np.linalg.solve(Vtt, np.hstack([E, At]))
        G, H = Y[:, :nb], Y[:, nb:]
        Ab = np.linalg.solve(np.eye(nb) - Vbt @ G, A[nw:] - Vbt @ H)
        T = G @ Ab - H                                                      # tube sources per unknown
        out = np.vstack([np.array(A[:nw], complex), Ab])
        if nw:
            Vwt = np.einsum("wk,wjk->wj", mesh.normal, vel[nt + nb:])
            Vwt[self.interior] = 0.0
            out[:nw] += Vwt @ T
            Pbw = Pbw + Pt @ T[:, :nw]
        return out, Pb + Pt @ T[:, nw:], Pbw

    # ---------------------------------------------------------------- normalwash
    def body_normalwash(self, k: float) -> np.ndarray:
        n = self.bodies.normal
        return np.einsum("bk,bkm->bm", n, self.bm.dx) + 1j * (k / self.bref) * np.einsum("bk,bkm->bm", n, self.bm.d)

    def normalwash(self, k: float) -> np.ndarray:
        Wb = self.body_normalwash(k)
        if self.mesh is None:
            return Wb
        Ww = still_plane_boxes(self.modes.hx_c + 1j * (k / self.bref) * self.modes.h_c, self.mesh)
        return np.vstack([Ww, Wb])

    def gust_normalwash(self, k: float) -> np.ndarray:
        bp = self.bodies
        wb = -bp.normal[:, 2] * np.exp(-1j * (k / self.bref) * (bp.centroid[:, 0] - self.x_gust0))
        if self.mesh is None:
            return wb
        x = self.mesh.colloc[:, 0]
        ww = -np.cos(self.mesh.gamma) * np.exp(-1j * (k / self.bref) * (x - self.x_gust0))
        return np.concatenate([ww, wb])

    # ---------------------------------------------------------------- solution
    def solve_pressures(self, k: float, rhs: np.ndarray):
        """-> (dCp on the wing boxes (Nw,nr), Cp on the body panels (Nb,nr))."""
        A, Pb, Pbw = self._mats(k)
        if self.interior.any():
            rhs = np.array(rhs, complex)
            rhs[:self.nw][self.interior] = 0.0                              # carry-through boxes: see _mats
        nw = self.nw
        if self.correction is None or self.mesh is None:
            x = np.linalg.solve(A, rhs)
        else:                                                               # corrected wing boxes: wing_operator
            Y = np.linalg.solve(A[nw:, nw:], np.hstack([A[nw:, :nw], rhs[nw:]]))
            D = A[:nw, :nw] - A[:nw, nw:] @ Y[:, :nw]
            p = self.correction.solve(D, rhs[:nw] - A[:nw, nw:] @ Y[:, nw:], k, self.modes.names)
            p = self._carry_pressures(D, p)
            x = np.vstack([p, Y[:, nw:] - Y[:, :nw] @ p])
        cpb = Pb @ x[nw:]
        if Pbw is not None:
            cpb = cpb + Pbw @ x[:nw]
        return x[:nw], cpb

    def solve(self, k: float, gust: bool = True):
        W = self.normalwash(k)
        rhs = np.hstack([W, self.gust_normalwash(k)[:, None]]) if gust else W
        dcp, cpb = self.solve_pressures(k, rhs)
        bp = self.bodies
        hb = np.einsum("bk,bkm->bm", bp.normal, self.bm.d)                 # normal displacement
        Q = -(hb * bp.area[:, None]).T @ cpb
        if self.inlet is not None:
            q, c = self.inlet.add(k, gust)
            Q, cpb = Q + q, cpb + c
        if self.mesh is not None:
            HA = self.modes.h_f * (self.mesh.area * ~self.interior)[:, None]
            Q = Q + HA.T @ dcp
        if gust:
            return Q[:, :-1], Q[:, -1], dcp[:, :-1], dcp[:, -1], cpb
        return Q, None, dcp, None, cpb

    def table(self, kvals, gust: bool = True, keep_cp: bool = True, verbose=False):
        from .gaf import GAFTable
        kvals = np.atleast_1d(np.asarray(kvals, float))
        nm = self.bm.d.shape[2]
        Q = np.zeros((kvals.size, nm, nm), complex)
        Qg = np.zeros((kvals.size, nm), complex) if gust else None
        cp = np.zeros((kvals.size, self.nw, nm), complex) if (keep_cp and self.nw) else None
        cpg = np.zeros((kvals.size, self.nw), complex) if (keep_cp and gust and self.nw) else None
        self.body_cp = np.zeros((kvals.size, self.nb, nm), complex)          # body Cp per mode column
        self.body_cpg = np.zeros((kvals.size, self.nb), complex) if gust else None   # per unit gust velocity
        for i, k in enumerate(kvals):
            q, qg, c, cg, cb = self.solve(k, gust)
            Q[i] = q
            self.body_cp[i] = cb[:, :nm]
            if gust:
                Qg[i] = qg
                self.body_cpg[i] = cb[:, nm]
            if cp is not None:
                cp[i] = c
                if gust:
                    cpg[i] = cg
            if verbose:
                print(f"  ZONA6 GAF k={k:.4f} done")
        names = list(self.modes.names) if self.modes is not None else [f"mode{i + 1}" for i in range(nm)]
        return GAFTable(kvals, Q, Qg, self.mach, self.bref, names, cp, cpg)
