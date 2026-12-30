"""Steady background flow of the time-linearised TSD solver taken from a flow-field file (key ``tsd_mean_file``).

The unsteady operator of :mod:`flaap.aero.tsd` needs the steady flow only through its streamwise perturbation velocity
``phi_x`` (local coefficient ``A = 1 - M^2 - beta_x phi_x``, zero at the local sonic point).  Here that field comes from
a CFD solution of the whole configuration instead of the TSD steady solver: the shocks, the other surfaces and the
bodies of the CFD model are then in the background flow of every wing that is treated.  With ``tsd_increment`` and
``tsd_interaction`` the unsteady pressures of several wings and bodies are coupled as before (:mod:`.tsd_coupling`).

File: plain text.  ``%`` / ``#`` lines are comments.  One line ``mach 0.85`` (Mach number of the CFD run, required), one
line with the column names, then one line per point (blank or comma separated).  Columns ``x y z`` in the axes and units
of the FLAAP model and one of

* ``mach``   local Mach number (inviscid flow; inside a boundary layer it falls to zero: use ``cp`` there),
* ``cp``     pressure coefficient; the local Mach number follows from the isentropic relation (the pressure passes
  through a boundary layer unchanged, so this is the choice for RANS solutions; the loss of total pressure behind a
  shock is neglected),
* ``phi_x``  perturbation velocity / free-stream velocity, used as it is.

Or a PLOT3D pair (:mod:`flaap.io.plot3d`): the solution file (Q) with its grid file.  Cp comes from the pressure of the
flow variables, the Mach number from the file.  Axes, unit and origin of the CFD model that differ from those of the
FLAAP model are given with :class:`Placement`, for both formats.

Other columns are ignored.  ``phi_x = (M_local^2 - M^2) / beta_x`` makes ``A = 1 - M_local^2``: the sonic surface of the
TSD operator is the one of the CFD solution.

Sides: the points above and below the wing are kept apart.  The hollow that the wing thickness leaves in the point cloud
gives the two surfaces (``hollow_surfaces``); where there is none the wing plane divides the points.  The TSD solver has
the wing on a plane, so the point at height ``zeta`` above that plane takes the value at ``zeta`` above the upper
surface.  A file without points below the wing is a symmetric flow.

Limits: subsonic free stream, attached flow, frozen shock (small motion about it), no change of the steady flow with the
structural deformation.
"""
from __future__ import annotations

import dataclasses
import re
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.spatial import cKDTree

from ..io import plot3d
from .tsd_transfer import coordinates

NEIGHBOURS = 16
ROW = 8
QUANTITIES = ("mach", "cp", "phi_x")
_POINTS = {"points:0": "x", "points:1": "y", "points:2": "z", "points_0": "x", "points_1": "y", "points_2": "z"}
EXAMPLE = "mach 0.85, then a line with the column names (x y z cp), then the points"


class BackgroundError(ValueError):
    """The flow-field file cannot be used."""


@dataclass
class FlowField:
    mach: float
    points: np.ndarray      # (n, 3)
    value: np.ndarray       # (n,)
    quantity: str           # mach, cp or phi_x
    source: str = ""
    plot3d: dict | None = None   # blocks, blanked and repeated points of a PLOT3D pair

    def phi_x(self, beta_x: float, gamma: float = 1.4) -> np.ndarray:
        """Perturbation velocity with the sonic point where the field has it (``A = 1 - M_local^2``)."""
        if self.quantity == "phi_x":
            return self.value
        m2 = self.mach ** 2
        if self.quantity == "mach":
            loc = self.value ** 2
        else:
            g = gamma
            ratio = 1.0 + 0.5 * g * m2 * self.value
            if np.any(ratio <= 0):
                raise BackgroundError(f"{self.source}: Cp {self.value.min():.3g} is below the vacuum limit "
                                      f"{-2 / (g * m2):.3g} at Mach {self.mach:g}")
            loc = ((1 + 0.5 * (g - 1) * m2) * ratio ** (-(g - 1) / g) - 1.0) * 2.0 / (g - 1)
        return (loc - m2) / beta_x


@dataclass(frozen=True)
class Placement:
    """FLAAP point = ``scale`` x (axes of the file) + ``shift`` [m].  ``axes``: the axis of the file along x, y and z of
    FLAAP, for example ``x -z y`` for a CFD model with y up."""
    axes: str | tuple = "x y z"                 # a list when the config gives the axes with commas
    scale: float = 1.0
    shift: tuple = (0.0, 0.0, 0.0)

    def columns(self) -> tuple[list[int], list[float]]:
        text = self.axes if isinstance(self.axes, str) else " ".join(map(str, np.atleast_1d(self.axes)))
        words = text.lower().replace(",", " ").split()
        names = [w.lstrip("+-") for w in words]
        if sorted(names) != ["x", "y", "z"]:
            raise BackgroundError(f"axes '{text}': give the axis of the file along x, y and z, for example x -z y")
        return ["xyz".index(n) for n in names], [-1.0 if w[0] == "-" else 1.0 for w in words]

    def place(self, pts: np.ndarray) -> np.ndarray:
        cols, signs = self.columns()
        if self == Placement():
            return pts
        return pts[:, cols] * (self.scale * np.array(signs)) + np.asarray(self.shift, float)


def flow_mach(path, grid=None) -> float:
    """Mach number of a flow-field file (text) or of a PLOT3D solution (``grid`` given; the grid file must exist)."""
    if not grid:
        return read_header(path)[0]
    if not Path(grid).is_file():
        raise BackgroundError(f"cannot read {grid}: no such file")
    try:
        mach = plot3d.read_mach(path)
    except plot3d.Plot3dError as exc:
        raise BackgroundError(str(exc)) from None
    if not 0 < mach < 1:
        raise BackgroundError(f"{Path(path).name}: Mach {mach:g} is outside 0 .. 1")
    return mach


def read_header(path) -> tuple[float, str, list[int], int]:
    """``(mach, quantity, columns of x y z and the quantity, lines before the points)`` of a flow-field file."""
    path = Path(path)
    mach, names, skip = None, None, 0
    try:
        if not plot3d.is_text(path):
            raise BackgroundError(f"{path.name} is a binary file. A PLOT3D solution needs its grid file too; other formats: "
                                  f"export a text file. Expected: {EXAMPLE}")
        with open(path, encoding="utf-8-sig", errors="replace") as fh:
            for skip, raw in enumerate(fh, 1):
                line = raw.split("#")[0].strip()
                if not line or line.startswith("%"):
                    continue
                words = line.replace(",", " ").replace('"', " ").replace("=", " ").lower().split()
                try:
                    numbers = [float(w) for w in words]
                except ValueError:
                    numbers = None
                if numbers is not None:
                    raise BackgroundError(f"{path.name}, line {skip}: the points start before the line with the column "
                                          f"names. Expected: {EXAMPLE}")
                if len(words) == 2 and words[0] == "mach":
                    try:
                        mach = float(words[1])
                    except ValueError:
                        raise BackgroundError(f"{path.name}, line {skip}: '{words[1]}' is not a Mach number") from None
                    continue
                names = [_POINTS.get(w, w) for w in words]
                break
    except OSError as exc:
        raise BackgroundError(f"cannot read {path}: {exc.strerror or exc}") from None
    if mach is None:
        raise BackgroundError(f"{path.name}: the Mach number of the flow is missing. Expected: {EXAMPLE}")
    if not 0 < mach < 1:
        raise BackgroundError(f"{path.name}: Mach {mach:g} is outside 0 .. 1")
    if names is None:
        raise BackgroundError(f"{path.name}: no line with column names. Expected: {EXAMPLE}")
    missing = [c for c in "xyz" if c not in names]
    given = [q for q in QUANTITIES if q in names]
    if missing or not given:
        raise BackgroundError(f"{path.name}: column {' '.join(missing) if missing else 'mach, cp or phi_x'} is missing "
                              f"(columns: {' '.join(names)})")
    if len(given) > 1:
        raise BackgroundError(f"{path.name}: columns {' and '.join(given)} are both there: keep one of them")
    return mach, given[0], [names.index(c) for c in ("x", "y", "z", given[0])], skip


def read_field(path, grid=None, placement: Placement = Placement()) -> FlowField:
    """Read a flow-field file, or a PLOT3D solution with its ``grid`` (formats in the module text). The file read last
    is kept: several wings share it."""
    files = [Path(p).resolve() for p in (path, grid) if p]
    try:
        stats = [p.stat() for p in files]
    except OSError as exc:
        raise BackgroundError(f"cannot read {exc.filename or path}: {exc.strerror or exc}") from None
    fld = _read_field(*files, *(None,) * (2 - len(files)), tuple((s.st_mtime_ns, s.st_size) for s in stats))
    return dataclasses.replace(fld, points=placement.place(fld.points))


def _bad_line(path, skip: int, cols) -> str | None:
    """Text for the first point line that cannot be read."""
    with open(path, encoding="utf-8-sig", errors="replace") as fh:
        for i, ln in enumerate(fh, 1):
            t = re.split("[#%]", ln, maxsplit=1)[0].replace(",", " ").split()
            if i <= skip or not t:
                continue
            if len(t) <= max(cols):
                return f", line {i}: {len(t)} values, but the column names ask for {max(cols) + 1} or more"
            for c in cols:
                try:
                    float(t[c])
                except ValueError:
                    return f", line {i}: {t[c]!r} is not a number"
    return None


@lru_cache(maxsize=1)
def _read_field(path, grid, _stamp) -> FlowField:
    if grid is not None:
        flow_mach(path, grid)
        try:
            mach, pts, cp, facts = plot3d.read_flow(grid, path)
        except plot3d.Plot3dError as exc:
            raise BackgroundError(str(exc)) from None
        if len(pts) < NEIGHBOURS:
            raise BackgroundError(f"{path.name}: {len(pts)} points are not a flow field")
        return FlowField(mach, pts, cp, "cp", path.name, facts)
    mach, quantity, cols, skip = read_header(path)
    try:
        with open(path, encoding="utf-8-sig", errors="replace") as fh:
            lines = (ln.replace(",", " ") for i, ln in enumerate(fh, 1) if i > skip)
            data = np.loadtxt(lines, comments=("#", "%"), usecols=cols, ndmin=2)
    except (ValueError, IndexError) as exc:
        raise BackgroundError(f"{path.name}{_bad_line(path, skip, cols) or f': a point line cannot be read ({exc})'}") from None
    if len(data) < NEIGHBOURS:
        raise BackgroundError(f"{path.name}: {len(data)} points are not a flow field")
    if not np.isfinite(data).all():
        raise BackgroundError(f"{path.name}: some values are not finite numbers")
    if quantity == "mach" and data[:, 3].min() < 0:
        raise BackgroundError(f"{path.name}: negative local Mach number")
    data.flags.writeable = False
    return FlowField(mach, data[:, :3], data[:, 3], quantity, path.name)


def field_of(solver) -> FlowField:
    """The steady flow that ``solver`` (lifting TSD, converged) computed, as a point cloud: for checks and examples."""
    mean, L = solver.mean_flow, solver.Lref
    uf = 0.5 * (solver.u[1:] + solver.u[:-1])
    x = (solver.a[None, :] + solver.b[None, :] * uf[:, None]) * L
    y = np.broadcast_to(solver.y0 + solver.eta * L, x.shape)
    rows = []
    for phi, side in ((mean.phi, 1.0), (mean.phi_lower, -1.0)):
        p = ((solver.Du @ phi.ravel()) / solver.b_uf).reshape(*x.shape, -1)
        z = float(solver.surface.root_le[2]) + side * (solver.zeta * L + 1e-6 * L)
        rows.append(np.column_stack([a.ravel() for a in np.broadcast_arrays(x[..., None], y[..., None], z, p)]))
    data = np.vstack(rows)
    return FlowField(solver.mach, data[:, :3], data[:, 3], "phi_x", "TSD")


def write_field(path, fld: FlowField, comment: str = "") -> None:
    """Write a flow-field file."""
    head = [f"% {line}" for line in comment.splitlines()] + [f"mach {fld.mach:.10g}", f"x y z {fld.quantity}"]
    # nine digits: the first points above and below a wing that is not at z = 0 must not round to the same height
    body = (" ".join([*(f"{v:.9g}" for v in p), f"{q:.6g}"]) for p, q in zip(fld.points, fld.value))
    Path(path).write_text("\n".join([*head, *body, ""]), encoding="utf-8")


def interpolate(tree, points, values, query):
    """Moving least squares with a linear basis over the nearest points, held between their extremes (a shock is not
    overshot).  Directions in which the neighbours do not spread keep a zero gradient."""
    k = min(NEIGHBOURS, len(points))
    out = np.empty(len(query))
    for start in range(0, len(query), 20000):
        q = query[start:start + 20000]
        d, idx = tree.query(q, k=k)
        d, idx = d.reshape(len(q), k), idx.reshape(len(q), k)
        h = np.maximum(d[:, -1:], 1e-300)
        r = (points[idx] - q[:, None]) / h[..., None]
        w = 1.0 / ((d / h) ** 2 + 1e-8)
        w /= w.sum(1, keepdims=True)
        v = values[idx]
        rm, vm = np.einsum("nk,nkd->nd", w, r), np.einsum("nk,nk->n", w, v)
        dr, dv = r - rm[:, None], v - vm[:, None]
        G = np.einsum("nk,nkd,nke->nde", w, dr, dr)
        G += (1e-6 * np.trace(G, axis1=1, axis2=2) + 1e-300)[:, None, None] * np.eye(3)
        grad = np.linalg.solve(G, np.einsum("nk,nkd,nk->nd", w, dr, dv)[..., None])[..., 0]
        out[start:start + 20000] = np.clip(vm - np.einsum("nd,nd->n", grad, rm), v.min(1), v.max(1))
    return out


def hollow_surfaces(solver, points):
    """Heights ``(lower, upper)`` of the wing surfaces at the wing nodes, (nspan, nchord) each, and the share of the
    nodes where the point cloud shows them.

    Around each node the heights of the points are sorted, points of one grid layer counted once.  The wing is the empty
    interval that is widest compared with the height the next ``ROW`` layers take on either side of it (CFD cells are
    finest at a wall; fewer layers when the cloud has few), and wider than that height.  Nodes without such a hollow (thin edges) continue the surfaces of the nodes next to them on the same chord,
    or take the nearest chord that has a hollow.
    """
    z0, L = float(solver.surface.root_le[2]), solver.Lref
    X, Y = solver.wing_x, solver.wing_y[:, None] * np.ones(solver.nchord)
    chord = (solver.b[:solver.nspan] / solver.gmap * L)[:, None] * np.ones(solver.nchord)
    lo, up = np.full(X.shape, z0), np.full(X.shape, z0)
    near = points[np.abs(points[:, 2] - z0) < 0.3 * L]
    if len(near) < NEIGHBOURS:
        return lo, up, 0.0
    # one cell of the wing grid is one unit in both directions
    sx, sy = float(np.median(chord)) / solver.nchord, solver.dy * L
    tree = cKDTree(near[:, :2] / (sx, sy))
    found = np.zeros(X.shape, bool)
    k = min(400, len(near))
    d, idx = tree.query(np.column_stack((X.ravel() / sx, Y.ravel() / sy)), k=k)
    for n, (dist, ids) in enumerate(zip(d, idx)):
        j, m = divmod(n, solver.nchord)
        z = np.sort(near[ids[dist <= dist[min(60, k - 1)] + 1e-9], 2])
        z = z[np.abs(z - z0) < 0.25 * chord[j, m]]
        z = z[np.r_[True, np.diff(z) > 1e-4 * chord[j, m]][:len(z)]]
        r = min(ROW, (len(z) - 2) // 4)
        if r < 3:
            continue
        i = np.arange(r, len(z) - r - 1)                        # interval z[i] .. z[i + 1]
        gap = z[i + 1] - z[i]
        row = np.maximum(z[i] - z[i - r], z[i + 1 + r] - z[i + 1])
        best = int(np.argmax(gap / np.maximum(row, 1e-9 * L)))
        if gap[best] > row[best] and gap[best] > 2e-3 * chord[j, m]:
            lo[j, m], up[j, m], found[j, m] = z[i[best]], z[i[best] + 1], True
    rows = np.flatnonzero(found.sum(1) >= 3)
    if not len(rows):
        return np.full(X.shape, z0), np.full(X.shape, z0), 0.0
    xi = solver.wing_xi[0]
    for j in rows:
        at = np.flatnonzero(found[j])
        for edge in (lo, up):
            line = np.interp(xi, xi[at], edge[j, at])
            for ends, use in ((np.arange(at[0]), at[:3]), (np.arange(at[-1] + 1, len(xi)), at[-3:])):
                if len(ends):
                    line[ends] = np.polyval(np.polyfit(xi[use], edge[j, use], 1), xi[ends])
            edge[j] = line
        cross = up[j] < lo[j]
        lo[j, cross] = up[j, cross] = 0.5 * (lo[j] + up[j])[cross]
    for j in np.setdiff1d(np.arange(solver.nspan), rows):
        near_j = rows[np.argmin(np.abs(rows - j))]
        scale = chord[j, 0] / chord[near_j, 0]
        lo[j], up[j] = z0 + (lo[near_j] - z0) * scale, z0 + (up[near_j] - z0) * scale
    return lo, up, float(found.mean())


def apply(solver, fld: FlowField, to_local=None):
    """Give ``solver`` (:class:`flaap.aero.tsd_lifting.LiftingTSDSolver`) the background flow ``fld`` as its converged
    mean flow and return the diagnostics.  ``to_local`` turns the points into the frame of a tilted region
    (:meth:`flaap.aero.tsd_region.Frame.local`)."""
    if abs(fld.mach - solver.mach) > 1e-3:
        raise BackgroundError(f"{fld.source} is a flow at Mach {fld.mach:g}, the analysis is at Mach {solver.mach:g}")
    if solver.viscous is not None or not getattr(solver, "lifting", False):
        raise BackgroundError("the background flow needs the inviscid two-field solver")
    pts, L = fld.points if to_local is None else to_local(fld.points), solver.Lref
    p = fld.phi_x(solver.beta_x, solver.gamma)
    surf, z0 = solver.surface, float(solver.surface.root_le[2])
    keep = pts[:, 1] > solver.y0 - 0.1 * L           # a full-span solution: the +y half and a strip across the plane
    pts, p = pts[keep], p[keep]
    xw, yw = solver.wing_x, solver.wing_y[:, None] * np.ones(solver.nchord)
    NU, NY, NZ = solver.shape
    if len(pts) < NEIGHBOURS:
        raise BackgroundError(f"{fld.source}: no points on the +y side of the wing")

    lo, up, seen = hollow_surfaces(solver, pts)
    axes = solver.wing_eta, solver.wing_xi[0]

    def on_wing(z, x, y):
        pos = coordinates(surf, x, y)
        pos = np.stack([np.clip(pos[..., i], a[0], a[-1]) for i, a in enumerate(axes)], axis=-1)
        return RegularGridInterpolator(axes, z)(pos)

    mid = on_wing(0.5 * (lo + up), pts[:, 0], pts[:, 1])
    with np.errstate(divide="ignore", invalid="ignore"):        # points beyond the tip of a tapered wing
        pos = coordinates(surf, pts[:, 0], pts[:, 1])
    over = (pos[:, 0] <= 1) & (pos[:, 1] >= 0) & (pos[:, 1] <= 1)
    above, below = pts[:, 2] >= mid, pts[:, 2] <= mid
    if not (over & above).any():
        raise BackgroundError(f"{fld.source}: no points above the wing '{surf.name}' (x {xw.min():.4g} .. "
                              f"{xw.max():.4g}, y {solver.y0:.4g} .. {yw.max():.4g}, z {z0:.4g}). Check the axes and the units")
    symmetric = not (over & (pts[:, 2] < mid)).any()
    # the operator needs the flow around the wing (the supersonic zone reaches about half a chord up), not only the skin
    height = (pts[:, 2] - on_wing(up, pts[:, 0], pts[:, 1]))[over & above] / float(np.median(solver.b[:solver.nspan]
                                                                                  / solver.gmap * L))
    if np.count_nonzero((height > 0.1) & (height < 1.0)) < NEIGHBOURS:
        raise BackgroundError(f"{fld.source}: the points lie on the surface of the wing '{surf.name}' only. Export the "
                              "flow around it too, at least one chord above and below")

    uf = 0.5 * (solver.u[1:] + solver.u[:-1])
    xf = (solver.a[None, :] + solver.b[None, :] * uf[:, None]) * L          # x of the u faces
    yf = np.broadcast_to(solver.y0 + solver.eta * L, xf.shape)
    box = pts.min(0), pts.max(0)

    def side(use, edge, sign):
        cloud, val = pts[use], p[use]
        tree = cKDTree(cloud)
        base = on_wing(edge, xf, yf)
        q = np.stack(np.broadcast_arrays(xf[..., None], yf[..., None], base[..., None] + sign * solver.zeta * L),
                     axis=-1).reshape(-1, 3)
        f = interpolate(tree, cloud, val, q)
        # outside the box of the file: fades into the free stream over half a root chord
        far = np.linalg.norm(np.maximum(0.0, np.maximum(box[0] - q, q - box[1])) * ((1, 1, 1) if sign > 0 or
                             not symmetric else (1, 1, 0)), axis=1)
        f = (f * np.exp(-(far / (0.5 * L)) ** 2)).reshape(NU - 1, NY, NZ)
        phi = np.zeros(solver.shape)
        phi[1:] = np.cumsum(f * (solver.b[None, :, None] * np.diff(solver.u)[:, None, None]), axis=0)
        gap = tree.query(np.column_stack((xw.ravel(), yw.ravel(), edge.ravel())))[0]
        return phi.ravel(), gap

    u, gap = side(above | ~over, up, 1.0)
    if symmetric:
        low = u
    else:
        low, gap_l = side(below | ~over, lo, -1.0)
        gap = np.maximum(gap, gap_l)
    chord = np.repeat(solver.b[:solver.nspan] / solver.gmap * L, solver.nchord)
    bare = float(np.mean(gap > 0.1 * chord))
    if bare > 0.2:
        raise BackgroundError(f"{fld.source}: {100 * bare:.0f} % of the wing '{surf.name}' has no point of the file "
                              "within a tenth of the chord. Check the axes and the units, or export a finer field")
    sup = [int(np.count_nonzero((solver._node_A(f) < 0) & solver.interior)) for f in (u, low)]
    solver.background = dict(file=fld.source, quantity=fld.quantity, points=int(len(pts)), symmetric=bool(symmetric),
                             surface_found=seen, uncovered=bare)
    solver._mean = solver._result(u, low, sup[0], sup[1], True, 0, [0.0])
    solver._mean.alpha_deg = float("nan")            # the incidence is in the file
    return solver.background
