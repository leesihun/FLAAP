"""Structure-to-aerodynamics interpolation (splines).

Port / replacement of

* ``Thin_plate_spline.f90`` (Burkardt RBF library: ``phi1`` multiquadric,
  ``phi2`` inverse multiquadric, ``phi3`` thin-plate, ``phi4`` gaussian,
  ``rbf_weight`` / ``rbf_interp_nd`` with SVD solve) -> :func:`rbf_matrix`
* the inverse-distance 4-corner interpolation in ``calculation.f90``
  (``Zcp``/``Zxcp``/``Zf``) -> :func:`legacy_corner_matrices`
* new: infinite-plate spline (Harder & Desmarais 1972, Nastran SPLINE1)
  with analytic slopes, and a beam spline (Nastran SPLINE2-like) for
  stick models (Goland wing).

All splines return linear operators acting on the full structural DOF
vector ``u`` (6 per node: ux, uy, uz, rx, ry, rz)::

    h(points)    = G  @ u      (normal displacement)
    dh/dx(points)= Gx @ u      (streamwise slope)

so that for a modal model ``h_modes = G @ shapes.reshape(-1, nm)``.
"""
from __future__ import annotations

import functools
import hashlib
from contextlib import contextmanager
from dataclasses import dataclass
from typing import NamedTuple

import numpy as np

from ..errors import InputError

# ------------------------------------------------------------- spline cache
# Opt-in memo of the spline operators (IPS / RBF solves are O(n^3)).  Off by default; enabled inside
# ``with spline_cache(store):`` by flaap.margin, where many modal models share one node set and aero mesh.
_CACHE: dict | None = None


@contextmanager
def spline_cache(store: dict | None = None):
    """Reuse spline operators built for the same mesh, nodes and options while the block runs.  ``store``
    (a dict) keeps them across blocks; the previous cache state is restored on exit."""
    global _CACHE
    prev, _CACHE = _CACHE, ({} if store is None else store)
    try:
        yield _CACHE
    finally:
        _CACHE = prev


def _digest(*parts) -> str:
    h = hashlib.sha1()
    for p in parts:
        if isinstance(p, np.ndarray) or (p is not None and not isinstance(p, (str, int, float, bool))):
            a = np.ascontiguousarray(np.asarray(p))
            h.update(str((a.dtype, a.shape)).encode())
            h.update(a.tobytes())
        else:
            h.update(repr(p).encode())
        h.update(b"|")
    return h.hexdigest()


def _cached(fn):
    @functools.wraps(fn)
    def wrapper(mesh, nodes, *args, **kw):
        if _CACHE is None:
            return fn(mesh, nodes, *args, **kw)
        kws = [x for k in sorted(kw) for x in (k, kw[k])]
        key = _digest(fn.__name__, mesh.colloc, mesh.force_point, mesh.normal, mesh.gamma, nodes,
                      getattr(mesh, "spline_region", None), *args, *kws)
        if key not in _CACHE:
            _CACHE[key] = fn(mesh, nodes, *args, **kw)
        return _CACHE[key]
    return wrapper


# ---------------------------------------------------------------- RBF kernels
def phi1(r, r0):
    """Multiquadric sqrt(r^2 + r0^2)."""
    return np.sqrt(r * r + r0 * r0)


def phi2(r, r0):
    """Inverse multiquadric."""
    return 1.0 / np.sqrt(r * r + r0 * r0)


def phi3(r, r0):
    """Thin-plate spline r^2 log(r / r0) (0 at r = 0)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        v = r * r * np.log(r / r0)
    return np.where(r > 0, v, 0.0)


def phi4(r, r0):
    """Gaussian exp(-r^2 / (2 r0^2))."""
    return np.exp(-0.5 * r * r / (r0 * r0))


def wendland_c0(r, rc):
    """Wendland C0 function (1 - r / rc)^2 inside the support radius ``rc``, else 0 (Nastran FTYPE WF0)."""
    return np.maximum(1.0 - r / rc, 0.0) ** 2


def wendland_c2(r, rc):
    """Wendland C2 function (1 - r / rc)^4 (4 r / rc + 1) inside the support radius ``rc``, else 0 (WF2)."""
    return np.maximum(1.0 - r / rc, 0.0) ** 4 * (4.0 * r / rc + 1.0)


_PHI = {"multiquadric": phi1, "inverse_multiquadric": phi2, "tps": phi3, "gaussian": phi4,
        1: phi1, 2: phi2, 3: phi3, 4: phi4, "wf0": wendland_c0, "wf2": wendland_c2}
COMPACT_KINDS = ("wf0", "wf2")            # need a support radius (``radius``), there is no default


def rbf_matrix(xd: np.ndarray, xi: np.ndarray, kind="tps", r0: float | None = None,
               polynomial: bool = True, rcond: float = 1e-12, dz: float = 0.0) -> np.ndarray:
    """Interpolation operator ``fi = G @ fd`` (rbf_weight + rbf_interp_nd).

    ``xd`` (nd, m) data sites, ``xi`` (ni, m) evaluation sites.  With
    ``polynomial=True`` a linear polynomial is appended (exact for rigid
    body motion), which the Fortran version lacked.  ``dz`` (area, 'tps' only) is the attachment flexibility
    of :func:`ips_factor`; the kernel here is r^2 ln(r) = half of r^2 ln(r^2), hence ``dz / 2``.
    """
    if dz and kind not in ("tps", 3):
        raise ValueError(f"the attachment flexibility dz is defined for ips and tps, not for {kind!r}")
    if kind in COMPACT_KINDS and not (r0 and r0 > 0.0):
        raise ValueError(f"spline {kind!r} needs the radius of its support")
    xd = np.atleast_2d(xd)
    xi = np.atleast_2d(xi)
    phi = _PHI[kind]
    if r0 is None:
        ext = xd.max(axis=0) - xd.min(axis=0)
        r0 = float(np.prod(ext[ext > 0]) / xd.shape[0]) ** (1.0 / max(1, np.sum(ext > 0)))
    rdd = np.linalg.norm(xd[:, None, :] - xd[None, :, :], axis=-1)
    rid = np.linalg.norm(xi[:, None, :] - xd[None, :, :], axis=-1)
    A = phi(rdd, r0)
    B = phi(rid, r0)
    nd = xd.shape[0]
    if dz:
        c = max(1.0, dz / max(float(np.max(np.ptp(xd, axis=0))), 1e-12) ** 2)      # keeps a large dz well scaled
        A, B = (A + 0.5 * dz * np.eye(nd)) / c, B / c
    if polynomial:
        P = np.hstack([np.ones((nd, 1)), xd])
        Pi = np.hstack([np.ones((xi.shape[0], 1)), xi])
        npoly = P.shape[1]
        big = np.zeros((nd + npoly, nd + npoly))
        big[:nd, :nd] = A
        big[:nd, nd:] = P
        big[nd:, :nd] = P.T
        inv = np.linalg.pinv(big, rcond=rcond)
        return np.hstack([B, Pi]) @ inv[:, :nd]
    return B @ np.linalg.pinv(A, rcond=rcond)


# ----------------------------------------------------------- infinite plate
def _ips_kernel(r2):
    with np.errstate(divide="ignore", invalid="ignore"):
        v = r2 * np.log(r2)
    return np.where(r2 > 0, v, 0.0)


class IPSFactor(NamedTuple):
    """Node-only part of the infinite-plate spline (:func:`ips_factor`): the O(nd^3) pseudo-inverse of the
    bordered kernel matrix.  It does not depend on the evaluation points, so one factor serves any number
    of point sets through :func:`ips_evaluate`."""

    scale: float              # length scale of the node set
    xs: np.ndarray            # (nd, 2) scaled nodes
    inv: np.ndarray           # (nd + 3, nd) pseudo-inverse columns acting on the nodal values


def ips_factor(xd: np.ndarray, rcond: float = 1e-13, dz: float = 0.0) -> IPSFactor:
    """Factor the infinite-plate spline of the nodes ``xd`` once (dense (nd+3)^2 pinv).

    ``dz`` [area] is the attachment flexibility of the Nastran surface splines: every node hangs on a spring,
    which adds ``dz = 16 pi D / k`` to the diagonal of the kernel ``r^2 ln(r^2)`` (MSC Aeroelastic Analysis
    User's Guide 2023.1, eqs. 2-61 .. 2-63).  0 passes through every node, a value far above the area of the
    node set gives the least-squares plane."""
    xd = np.asarray(xd, float)[:, :2]
    scale = max(np.ptp(xd[:, 0]), np.ptp(xd[:, 1]), 1e-12)
    xs = xd / scale
    nd = xs.shape[0]
    d = xs[:, None, :] - xs[None, :, :]
    A = _ips_kernel(np.sum(d * d, -1))
    c = 1.0
    if dz:
        c = max(1.0, dz / scale ** 2)                       # keeps a large dz well scaled
        A = (A + dz / scale ** 2 * np.eye(nd)) / c
    P = np.hstack([np.ones((nd, 1)), xs])
    big = np.zeros((nd + 3, nd + 3))
    big[:nd, :nd] = A
    big[:nd, nd:] = P
    big[nd:, :nd] = P.T
    inv = np.linalg.pinv(big, rcond=rcond)[:, :nd]
    if c != 1.0:
        inv[:nd] /= c
    return IPSFactor(scale, xs, inv)


def ips_matrices(xd: np.ndarray, xi: np.ndarray, rcond: float = 1e-13, dz: float = 0.0):
    """Infinite-plate spline on the (x, y) plane: returns (G, Gx)
    acting on nodal values (nd,), giving value and d/dx at ``xi``.

    For several point sets on the same nodes use :func:`ips_factor` once and :func:`ips_evaluate` per
    set (same numbers, one pinv)."""
    return ips_evaluate(ips_factor(xd, rcond, dz), xi)


def ips_evaluate(fac: IPSFactor, xi: np.ndarray):
    """(G, Gx) of :func:`ips_matrices` at the points ``xi`` from a node factor (:func:`ips_factor`)."""
    scale, xs, inv = fac
    xi = np.asarray(xi, float)[:, :2]
    xis = xi / scale
    di = xis[:, None, :] - xs[None, :, :]
    r2 = np.sum(di * di, -1)
    B = np.hstack([_ips_kernel(r2), np.ones((xi.shape[0], 1)), xis])
    with np.errstate(divide="ignore", invalid="ignore"):
        dk = np.where(r2 > 0, 2 * di[..., 0] * (np.log(r2) + 1.0), 0.0)
    Bx = np.hstack([dk, np.zeros((xi.shape[0], 1)), np.ones((xi.shape[0], 1)),
                    np.zeros((xi.shape[0], 1))]) / scale
    return B @ inv, Bx @ inv


# ------------------------------------------------------------ spline object
@dataclass
class SplineOperator:
    """Linear maps from the structural DOF vector to aero box quantities."""

    h_colloc: np.ndarray      # (N, 6Nn) normal displacement at 3/4-chord points
    hx_colloc: np.ndarray     # (N, 6Nn) streamwise slope at 3/4-chord points
    h_force: np.ndarray       # (N, 6Nn) normal displacement at 1/4-chord (force) points
    force_to_struct: np.ndarray | None = None  # (6Nn, 3N) transfer of box forces (optional)

    def modal(self, shapes: np.ndarray):
        """Return (h_c, hx_c, h_f), each (N, nm), for mode shapes (Nn,6,nm)."""
        U = shapes.reshape(-1, shapes.shape[-1])
        return self.h_colloc @ U, self.hx_colloc @ U, self.h_force @ U


def _expand(Gnode: np.ndarray, nn: int, comp: int) -> np.ndarray:
    G = np.zeros((Gnode.shape[0], 6 * nn))
    G[:, comp::6] = Gnode
    return G


@_cached
def surface_spline(mesh, nodes: np.ndarray, method: str = "ips", box_mask=None,
                   node_mask=None, eps_x: float | None = None, dz: float = 0.0,
                   radius: float | None = None, plate_mesh=None, slopes=None) -> SplineOperator:
    """Plate-type spline (IPS, finite plate or RBF) from nodal translations to the boxes.

    ``method`` 'fps' is the finite plate of :mod:`flaap.structures.finite_plate` on the parallelogram round the
    boxes and nodes; ``plate_mesh`` its elements (along x, along the span; 10, 10) and ``slopes`` the nodes (mask)
    whose rotations the plate follows too (Nastran SPLINE6 FPS6).

    ``dz`` [m^2] smooths ``ips`` / ``tps`` (:func:`ips_factor`); ``radius`` [m] is the support radius that the
    Wendland functions ``wf0`` / ``wf2`` need (Nastran SPLINE4 METH RIS, FTYPE, RCORE).

    The normal displacement is ``h = n_y u_y + n_z u_z``; the slope is taken
    analytically (IPS) or by central differences (RBF).
    """
    nodes = np.asarray(nodes, float)
    nn = nodes.shape[0]
    bm = np.ones(mesh.n, bool) if box_mask is None else np.asarray(box_mask)
    nm = np.ones(nn, bool) if node_mask is None else np.asarray(node_mask)
    xd = nodes[nm]
    Hc = np.zeros((mesh.n, 6 * nn))
    Hx = np.zeros((mesh.n, 6 * nn))
    Hf = np.zeros((mesh.n, 6 * nn))
    # planar coordinates: project onto each surface's (x, s) plane where s is the
    # in-plane spanwise coordinate (handles dihedral/vertical surfaces)
    gam = np.median(mesh.gamma[bm])
    sproj = lambda p: np.stack([p[:, 0], p[:, 1] * np.cos(gam) + p[:, 2] * np.sin(gam)], 1)  # noqa
    xs = sproj(xd)
    pc, pf = sproj(mesh.colloc[bm]), sproj(mesh.force_point[bm])
    if xs.shape[0] >= 2 and node_line(xs).ratio < COLLINEAR_TOL:
        from ..notices import warn
        warn(f"{method} spline on collinear nodes (s2/s1 = {node_line(xs).ratio:.1e}): the plate spline "
             "drops torsion about the node line; use a beam spline (plate_or_line_spline / 'spline beam')",
             stacklevel=3)
    if method == "ips":
        fac = ips_factor(xs, dz=dz)                         # one pinv for both point sets
        Gc, Gcx = ips_evaluate(fac, pc)
        Gf, _ = ips_evaluate(fac, pf)
    elif method == "fps":
        from .finite_plate import FinitePlate
        region = getattr(mesh, "spline_region", None)       # points at which only a part of the panel is asked
        if region is None:
            corners = getattr(mesh, "corners", None)
            region = np.vstack([pc, pf]) if corners is None else \
                sproj(np.asarray(corners, float)[bm].reshape(-1, 3))
        else:
            region = sproj(np.asarray(region, float))
        turn = np.nonzero(np.asarray(slopes, bool)[nm])[0] if slopes is not None else np.arange(0)
        plate = FinitePlate(xs, region, *(plate_mesh or (10, 10)), dz=dz, slopes=turn)
        Gc, Gcx = plate.evaluate(pc)
        Gf, _ = plate.evaluate(pf)
    else:
        kind = "tps" if method == "rbf" else method
        opt = {"r0": radius, "dz": dz}
        Gc = rbf_matrix(xs, pc, kind, **opt)
        Gf = rbf_matrix(xs, pf, kind, **opt)
        h = eps_x or 1e-4 * np.ptp(xs[:, 0])
        Gcx = (rbf_matrix(xs, pc + [h, 0], kind, **opt) - rbf_matrix(xs, pc - [h, 0], kind, **opt)) / (2 * h)
    idx = np.where(nm)[0]
    ny = mesh.normal[bm, 1][:, None]
    nz = mesh.normal[bm, 2][:, None]
    rows = np.where(bm)[0]
    if method == "fps" and turn.size:                       # dh/dx = -(cos g r_y + sin g r_z), dh/ds = r_x
        n0, nt = xs.shape[0], turn.size
        cg, sg = np.cos(gam), np.sin(gam)
        up = ny * -sg + nz * cg                             # +1, or -1 for a panel whose normal points down
        at = 6 * idx[turn]
        for H, G in ((Hc, Gc), (Hx, Gcx), (Hf, Gf)):
            gx, gs = up * G[:, n0:n0 + nt], up * G[:, n0 + nt:]
            H[np.ix_(rows, at + 3)] += gs
            H[np.ix_(rows, at + 4)] -= cg * gx
            H[np.ix_(rows, at + 5)] -= sg * gx
        Gc, Gcx, Gf = Gc[:, :n0], Gcx[:, :n0], Gf[:, :n0]
    for comp, nvec in ((1, ny), (2, nz)):
        cols = 6 * idx + comp
        Hc[np.ix_(rows, cols)] += nvec * Gc
        Hx[np.ix_(rows, cols)] += nvec * Gcx
        Hf[np.ix_(rows, cols)] += nvec * Gf
    return SplineOperator(Hc, Hx, Hf)


@_cached
def beam_spline(mesh, nodes: np.ndarray, box_mask=None, axis: int = 1,
                hermite: bool = True) -> SplineOperator:
    """Beam (stick-model) spline: boxes are rigidly attached to the beam
    line, ``h(x, y) = w(y) - (x - x_ea(y)) * ry(y)``.

    ``w`` is interpolated with cubic Hermite polynomials using the bending
    slope ``dw/dy = rx - ry tan(sweep)`` of the beam line (``hermite=True``;
    ``rx`` alone for an unswept line) or linearly, ``ry`` (torsion,
    nose-up positive) linearly.  Rotations are global: on a beam swept by
    ``sweep`` with bending slope ``w_s`` and torsion ``theta`` about its axis,
    ``ry = theta cos(sweep) - w_s sin(sweep)``, so the streamwise slope
    ``-ry`` of the boxes is the swept-wing incidence
    ``theta cos(sweep) - w_s sin(sweep)``.
    """
    nodes = np.asarray(nodes, float)
    nn = nodes.shape[0]
    bm = np.ones(mesh.n, bool) if box_mask is None else np.asarray(box_mask)
    # the interpolation walks the beam from small to large s; a mirrored / rotated model may list the
    # nodes the other way round -> work on the sorted line and map the columns back
    order = np.argsort(nodes[:, axis], kind="stable")
    col = np.empty(nn, int)
    col[order] = np.arange(nn)
    nodes = nodes[order]
    s_n = nodes[:, axis]
    Hc = np.zeros((mesh.n, 6 * nn))
    Hx = np.zeros((mesh.n, 6 * nn))
    Hf = np.zeros((mesh.n, 6 * nn))

    def fill(H, pts, rows, slope=False):
        for r, p in zip(rows, pts):
            s = p[axis]
            j = int(np.clip(np.searchsorted(s_n, s) - 1, 0, nn - 2))
            L = s_n[j + 1] - s_n[j]
            t = (s - s_n[j]) / L
            t = min(max(t, 0.0), 1.0) if s <= s_n[-1] else t
            xea = nodes[j, 0] * (1 - t) + nodes[j + 1, 0] * t
            dx = p[0] - xea
            if slope:
                H[r, 6 * j + 4] += -(1 - t)
                H[r, 6 * (j + 1) + 4] += -t
                continue
            if hermite:
                h00 = 2 * t ** 3 - 3 * t ** 2 + 1
                h10 = t ** 3 - 2 * t ** 2 + t
                h01 = -2 * t ** 3 + 3 * t ** 2
                h11 = t ** 3 - t ** 2
                H[r, 6 * j + 2] += h00
                H[r, 6 * j + 3] += h10 * L
                H[r, 6 * (j + 1) + 2] += h01
                H[r, 6 * (j + 1) + 3] += h11 * L
                if axis == 1 and nodes[j + 1, 0] != nodes[j, 0]:
                    # swept beam line: dw/dy along the line is rx - ry tan(sweep) (= (dw/ds) / cos(sweep)),
                    # not rx alone (rx, ry are global rotations: rx = w' cos + theta sin, ry = theta cos - w' sin)
                    tan_sw = (nodes[j + 1, 0] - nodes[j, 0]) / L
                    H[r, 6 * j + 4] += -h10 * L * tan_sw
                    H[r, 6 * (j + 1) + 4] += -h11 * L * tan_sw
            else:
                H[r, 6 * j + 2] += 1 - t
                H[r, 6 * (j + 1) + 2] += t
            H[r, 6 * j + 4] += -dx * (1 - t)
            H[r, 6 * (j + 1) + 4] += -dx * t

    rows = np.where(bm)[0]
    fill(Hc, mesh.colloc[bm], rows)
    fill(Hf, mesh.force_point[bm], rows)
    fill(Hx, mesh.colloc[bm], rows, slope=True)
    if not np.array_equal(order, np.arange(nn)):        # sorted-node columns -> input-node columns
        cols = (6 * order[:, None] + np.arange(6)[None, :]).ravel()
        Hc, Hx, Hf = Hc[:, np.argsort(cols)], Hx[:, np.argsort(cols)], Hf[:, np.argsort(cols)]
    return SplineOperator(Hc, Hx, Hf)


# ------------------------------------------------- collinear node sets (stick models)
# A plate spline (IPS / RBF) interpolates the nodal translations only, with the polynomial [1, x, s].
# On nodes along one line that polynomial is rank deficient: the pseudo-inverse silently drops the
# component across the line, i.e. a torsion of a stick model gives no incidence at all.
#
# Criterion (in-plane coordinates (x, s) of the spline nodes, centred; singular values s1 >= s2):
#   collinear  if  s2 / s1 < COLLINEAR_TOL  or  2 max|d_perp| < COLLINEAR_BAND * chord
# where d_perp is the node distance from the fitted line and chord the median strip chord of the boxes
# splined.  0.01 is far below any real plate node set (two spar rows at 0.25c / 0.65c on an AR 20 wing
# give s2/s1 ~ 0.03) and the band test catches long stick models with a little scatter.
COLLINEAR_TOL = 0.01
COLLINEAR_BAND = 0.05


class NodeLine(NamedTuple):
    ratio: float              # s2 / s1 of the centred in-plane coordinates
    band: float               # 2 max distance of a node from the fitted line
    direction: np.ndarray     # (2,) unit vector of the fitted line in (x, s)
    centre: np.ndarray        # (2,)


def node_line(xs: np.ndarray) -> NodeLine:
    """Least-squares line through the in-plane node coordinates ``xs`` (n, 2)."""
    xs = np.asarray(xs, float)[:, :2]
    c = xs.mean(axis=0)
    d = xs - c
    if xs.shape[0] < 2 or not np.any(d):
        return NodeLine(0.0, 0.0, np.array([0.0, 1.0]), c)
    _, sv, vt = np.linalg.svd(d, full_matrices=False)
    t = vt[0] / np.linalg.norm(vt[0])
    ratio = float(sv[1] / sv[0]) if sv.size > 1 and sv[0] > 0 else 0.0
    perp = d @ np.array([-t[1], t[0]])
    return NodeLine(ratio, float(2 * np.max(np.abs(perp))), t, c)


def rotations_present(shapes, extent: float, node_mask=None, rel: float = 1e-6) -> bool:
    """True if the mode shapes (Nn, 6, nm) or DOF vectors (6 Nn, nm) carry rotations: max|r| * extent
    above ``rel`` times the largest translation."""
    S = np.asarray(shapes, float)
    if S.ndim == 2:
        S = S.reshape(-1, 6, S.shape[-1])
    elif S.ndim == 1:
        S = S.reshape(-1, 6, 1)
    if node_mask is not None:
        S = S[np.asarray(node_mask)]
    if S.size == 0:
        return False
    t = float(np.max(np.abs(S[:, :3])))
    r = float(np.max(np.abs(S[:, 3:])))
    return r > 0 and r * max(extent, 1e-12) > rel * max(t, 1e-300)


def _local_frame(gam: float):
    cg, sg = np.cos(gam), np.sin(gam)
    return cg, sg, (lambda p: np.stack([p[:, 0], p[:, 1] * cg + p[:, 2] * sg,
                                        -p[:, 1] * sg + p[:, 2] * cg], 1))


def _strip_chord(mesh, bm) -> float:
    ch = [float(np.sum(mesh.chord[(mesh.strip_id == s) & bm])) for s in np.unique(mesh.strip_id[bm])]
    return float(np.median(ch)) if ch else 0.0


def node_set_line(mesh, nodes, box_mask=None, node_mask=None):
    """(NodeLine, collinear flag, chord) of the spline nodes in the plane of the boxes ``box_mask``."""
    nodes = np.asarray(nodes, float)
    bm = np.ones(mesh.n, bool) if box_mask is None else np.asarray(box_mask)
    nmk = np.ones(nodes.shape[0], bool) if node_mask is None else np.asarray(node_mask)
    _, _, loc = _local_frame(float(np.median(mesh.gamma[bm])))
    line = node_line(loc(nodes[nmk])[:, :2])
    chord = _strip_chord(mesh, bm)
    collinear = line.ratio < COLLINEAR_TOL or (chord > 0 and line.band < COLLINEAR_BAND * chord)
    return line, bool(collinear), chord


def _axis_beam_spline(mesh, nodes: np.ndarray, bm, nmk, axis) -> SplineOperator:
    """Beam spline along a given direction ``axis`` (projected into the plane of the boxes ``bm``): the frame
    (a, b, n) with b = the beam axis, n = the box normal and a = b x n is right handed like (x, s, n), so
    :func:`beam_spline` applies there unchanged (w along b, theta_a = dw/db, theta_b = torsion: h = w - a theta_b);
    the chordwise slope dh/dx is the central difference of h along x (the beam need not run spanwise)."""
    from types import SimpleNamespace
    nn = nodes.shape[0]
    n_box = np.median(mesh.normal[bm], axis=0)
    n_box /= np.linalg.norm(n_box)
    b = np.asarray(axis, float)
    b = b - (b @ n_box) * n_box
    if not np.linalg.norm(b) > 1e-9:
        raise ValueError("the beam axis is normal to the boxes")
    b /= np.linalg.norm(b)
    a = np.cross(b, n_box)
    R = np.stack([a, b, n_box])                            # rows: local axes in global coordinates

    def loc(p):
        return np.asarray(p, float) @ R.T

    idx = np.where(nmk)[0]
    ln = loc(nodes[idx])
    order = np.argsort(ln[:, 1], kind="stable")
    s_sorted = ln[order, 1]
    tol = 1e-9 * max(np.ptp(s_sorted), 1e-12)
    keep = np.r_[True, np.diff(s_sorted) > tol]
    sel = idx[order][keep]
    if sel.size < 2:
        raise InputError("a beam spline needs at least two nodes at different stations along its axis",
                         field_name="spline")
    span = max(float(np.ptp(loc(nodes[sel])[:, 1])), 1e-12)
    dx = 1e-4 * span
    ex = np.array([1.0, 0.0, 0.0])
    ops = []
    for shift in (0.0, dx, -dx):
        proxy = SimpleNamespace(n=mesh.n, colloc=loc(mesh.colloc + shift * ex), force_point=loc(mesh.force_point))
        ops.append(beam_spline.__wrapped__(proxy, loc(nodes[sel]), bm))
    Hl_c = ops[0].h_colloc
    Hl_f = ops[0].h_force
    Hl_x = (ops[1].h_colloc - ops[2].h_colloc) / (2.0 * dx)
    out = []
    for Hl in (Hl_c, Hl_x, Hl_f):
        H = np.zeros((mesh.n, 6 * nn))
        w, ta, tb = Hl[:, 2::6], Hl[:, 3::6], Hl[:, 4::6]
        for c in range(3):
            H[:, 6 * sel + c] = n_box[c] * w
            H[:, 6 * sel + 3 + c] = a[c] * ta + b[c] * tb
        H[~bm] = 0.0
        out.append(H)
    return SplineOperator(*out)


@_cached
def line_beam_spline(mesh, nodes: np.ndarray, box_mask=None, node_mask=None, axis=None) -> SplineOperator:
    """Beam spline along the line fitted through (nearly) collinear nodes, in the plane of the boxes.

    The boxes are rotated into the surface frame (e_x, e_s, n), e_s = (0, cos g, sin g), n = (0, -sin g,
    cos g) with the median dihedral g, the stick spline :func:`beam_spline` is applied there with the local
    DOFs (normal translation n.u, rotation about x, rotation about e_s) and mapped back to the global DOFs.
    The line may be swept (``beam_spline`` handles dw/ds = rx - ry tan(sweep)); it may not run chordwise.
    For a flat surface (g = 0) it is :func:`beam_spline` on the selected nodes.

    ``axis`` (x, y, z): the beam runs along this direction instead (config ``spline_axisN``, ZAERO SPLINE2 with
    a CID), which may be chordwise (a launcher rail); see :func:`_axis_beam_spline`.
    """
    from types import SimpleNamespace
    nodes = np.asarray(nodes, float)
    nn = nodes.shape[0]
    bm = np.ones(mesh.n, bool) if box_mask is None else np.asarray(box_mask)
    nmk = np.ones(nn, bool) if node_mask is None else np.asarray(node_mask)
    if axis is not None:
        return _axis_beam_spline(mesh, nodes, bm, nmk, axis)
    cg, sg, loc = _local_frame(float(np.median(mesh.gamma[bm])))
    idx = np.where(nmk)[0]
    ln = loc(nodes[idx])
    line = node_line(ln[:, :2])
    if abs(line.direction[1]) < np.cos(np.radians(75.0)):
        raise InputError("the spline nodes lie on a line within 15 deg of the chordwise direction; "
                         "a beam spline needs nodes spread along the span", field_name="spline",
                         hint="spline ips   # for nodes spread over the surface")
    order = np.argsort(ln[:, 1], kind="stable")
    s_sorted = ln[order, 1]
    tol = 1e-9 * max(np.ptp(s_sorted), 1e-12)
    keep = np.r_[True, np.diff(s_sorted) > tol]          # one node per span station
    sel = idx[order][keep]
    if sel.size < 2:
        raise InputError("a beam spline needs at least two nodes at different span stations", field_name="spline")
    proxy = SimpleNamespace(n=mesh.n, colloc=loc(mesh.colloc), force_point=loc(mesh.force_point))
    op = beam_spline.__wrapped__(proxy, loc(nodes[sel]), bm)
    out = []
    for Hl in (op.h_colloc, op.hx_colloc, op.h_force):
        H = np.zeros((mesh.n, 6 * nn))
        w, a, b = Hl[:, 2::6], Hl[:, 3::6], Hl[:, 4::6]
        H[:, 6 * sel + 1] = -sg * w
        H[:, 6 * sel + 2] = cg * w
        H[:, 6 * sel + 3] = a
        H[:, 6 * sel + 4] = cg * b
        H[:, 6 * sel + 5] = sg * b
        out.append(H)
    return SplineOperator(*out)


def plate_or_line_spline(mesh, nodes: np.ndarray, method: str = "ips", box_mask=None, node_mask=None,
                         rotations: bool | None = None, label: str = "", dz: float = 0.0,
                         radius: float | None = None, plate_mesh=None, slopes=None):
    """Plate spline (:func:`surface_spline`) unless the spline nodes are (nearly) collinear.

    Collinear nodes (see ``COLLINEAR_TOL``): with ``rotations`` True the beam spline along the fitted line
    (:func:`line_beam_spline`) is used and a notice is returned; with ``rotations`` False a ValueError
    explains why the torsion cannot be recovered; ``None`` (unknown) keeps the plate spline, which warns.
    Returns ``(SplineOperator, notice or None)``.  ``method`` 'volume' is the 3-D spline
    :func:`flaap.structures.spline3d.volume_spline` (no plane; collinear / coplanar nodes handled there).
    ``dz`` / ``radius`` / ``plate_mesh`` / ``slopes`` go to :func:`surface_spline`; the beam spline of collinear
    nodes does not use them.  A finite plate that follows the nodal rotations (``slopes``) needs no beam spline.
    """
    more = {k: x for k, x in (("dz", dz), ("radius", radius), ("plate_mesh", plate_mesh)) if x}
    if method == "fps" and slopes is not None and np.any(slopes):
        return surface_spline(mesh, nodes, method, box_mask, node_mask, slopes=np.asarray(slopes, bool), **more), None
    if method == "volume":
        from .spline3d import volume_spline
        op = volume_spline(mesh, nodes, box_mask, node_mask, bool(rotations))
        where = f" for {label}" if label else ""
        return op, (f"volume spline{where}: {op.notice}" if op.notice else None)
    if method not in ("ips", "fps", "rbf", "tps", "multiquadric", "inverse_multiquadric", "gaussian", *COMPACT_KINDS) \
            or rotations is None:
        return surface_spline(mesh, nodes, method, box_mask, node_mask, **more), None
    line, collinear, chord = node_set_line(mesh, nodes, box_mask, node_mask)
    if not collinear:
        return surface_spline(mesh, nodes, method, box_mask, node_mask, **more), None
    where = f" for {label}" if label else ""
    geo = (f"s2/s1 = {line.ratio:.2e} (limit {COLLINEAR_TOL}), band {line.band:.3g} m vs chord "
           f"{chord:.3g} m (limit {COLLINEAR_BAND} chord)")
    if not rotations:
        raise InputError(
            f"spline nodes{where} are collinear ({geo}): a plate spline ({method}) on a line cannot "
            "recover torsion and the mode shapes carry no rotations for a beam spline.  Provide mode "
            "shapes with rotations (rx, ry, rz), or structural nodes spread over the chord (e.g. leading/"
            "trailing-edge nodes), or use 'spline beam' with a stick model that has rotations", field_name="spline")
    op = line_beam_spline(mesh, nodes, box_mask, node_mask)
    sweep = np.degrees(np.arctan2(line.direction[0], line.direction[1]))
    sweep = (sweep + 90.0) % 180.0 - 90.0
    return op, (f"spline nodes{where} are collinear ({geo}); using a beam spline along the fitted line "
                f"(sweep {sweep:.1f} deg) with the nodal rotations instead of '{method}'")


def legacy_corner_matrices(mesh, nodes: np.ndarray) -> SplineOperator:
    """Fortran ``calculation.f90`` scheme: inverse-distance weighting of the
    four lattice-corner nodes for displacement, and the finite-difference
    chordwise slope ``-((zur+zul)/2-(zlr+zll)/2)/chord``.

    Kept for one-to-one regression against the original program.  Nodes
    must coincide with box corners (legacy mode-shape grids do); corners
    without a node (clamped root row) are taken as zero displacement.
    """
    nodes = np.asarray(nodes, float)
    nn = nodes.shape[0]
    Hc = np.zeros((mesh.n, 6 * nn))
    Hx = np.zeros((mesh.n, 6 * nn))
    Hf = np.zeros((mesh.n, 6 * nn))
    tol = 1e-5 * max(1.0, np.ptp(nodes[:, :2]))

    def find(p):
        d = np.hypot(nodes[:, 0] - p[0], nodes[:, 1] - p[1])
        j = int(np.argmin(d))
        return j if d[j] < tol else None

    for b in range(mesh.n):
        c = mesh.corners[b]
        ids = [find(c[i]) for i in range(4)]
        for H, p in ((Hc, mesh.colloc[b]), (Hf, mesh.force_point[b])):
            r = np.hypot(c[:, 0] - p[0], c[:, 1] - p[1])
            w = (1.0 / r) / np.sum(1.0 / r)
            for i, j in enumerate(ids):
                if j is not None:
                    H[b, 6 * j + 2] += w[i]
        ch = mesh.chord[b]
        # LE corners 0,1 ; TE corners 2,3
        for i, j in enumerate(ids):
            if j is not None:
                Hx[b, 6 * j + 2] += (0.5 if i in (2, 3) else -0.5) / ch
    return SplineOperator(Hc, Hx, Hf)
