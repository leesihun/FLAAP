"""Integrated loads at monitor stations.

A :class:`MonitorStation` is a cutting plane through ``point`` with
normal ``normal``; everything on the positive side (``(r - point) . normal
> 0``) is the "outboard" free body.  The station load is the resultant of
the external forces on that free body, expressed in global axes about
``point``::

    [Fx, Fy, Fz, Mx, My, Mz]

For a right wing root cut (normal ``+y``) ``Fz`` is the vertical shear,
``Mx`` the bending moment (positive = tip up) and ``My`` the torque
(positive = nose up... about +y, i.e. nose *down* is negative).

Two recovery methods are provided:

* **summation of forces** (force summation, FSM): aerodynamic box forces
  ``q dCp A n`` plus nodal inertia forces ``-M_fe Phi eta''`` (and any
  gravity / rigid-body acceleration field),
* **mode displacement** (MDM): elastic forces ``K_fe Phi eta``.

A :class:`MonitorPoint` (Nastran MONPNT1 + AECOMP, :mod:`flaap.io.nastran_monitors`) is a set of grids /
boxes instead of a cut: aero rows through the spline transpose ``G_f^T`` (grids) or the box forces (boxes),
inertia of the set grids, about the monitor point in its output frame; :func:`monitor_output_group` /
:func:`monitor_file_data` attach and write them (``<name>.<comp>.aero / .inertia / .total``).

Both are linear in the modal / aerodynamic quantities and therefore are
supplied as matrices that can be attached to frequency-domain responses
or to the time-domain state-space model as output rows
(:class:`flaap.timedomain.OutputGroup`).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp

COMPONENTS = ("Fx", "Fy", "Fz", "Mx", "My", "Mz")


@dataclass
class MonitorStation:
    name: str
    point: np.ndarray
    normal: np.ndarray = None
    components: tuple = COMPONENTS
    tol: float = 1e-9
    surfaces: tuple | None = None     # aero boxes only on surfaces whose name starts with one of these
    box_mask: np.ndarray | None = None    # (N,) aero boxes allowed in the free body (automatic span stations)
    node_mask: np.ndarray | None = None   # (Nn,) FE nodes allowed in the free body

    def __post_init__(self):
        self.point = np.asarray(self.point, float)
        self.normal = np.array([0.0, 1.0, 0.0]) if self.normal is None else np.asarray(self.normal, float)
        self.normal = self.normal / np.linalg.norm(self.normal)

    def outboard(self, pts: np.ndarray) -> np.ndarray:
        return (np.asarray(pts, float) - self.point) @ self.normal > self.tol

    @property
    def labels(self) -> list[str]:
        return [f"{self.name}.{c}" for c in self.components]

    def _sel(self):
        return [COMPONENTS.index(c) for c in self.components]


MONITOR_PARTS = ("aero", "inertia", "total")


@dataclass
class MonitorPoint:
    """Nastran-style monitor point (MONPNT1 + AECOMP / AECOMPL, :mod:`flaap.io.nastran_monitors`): the resultant,
    about ``point`` and in the output axes ``axes``, of the loads applied to a set of structural grids (aero box
    forces moved onto the grids by the spline transpose ``G_f^T``, plus the inertia of those grids) and / or a set
    of aero boxes (their box forces).  Unlike a :class:`MonitorStation` there is no cutting plane: the set is
    given by ids.

    ``aero6`` (6, N): Fx Fy Fz Mx My Mz in the case axes about ``point`` per unit box dCp (q = 1);
    ``node_xyz`` (ng, 3) / ``node_index`` (ng,): the set grids (coordinates, index in ``case.modal.nodes``);
    ``axes`` (3, 3) rows = unit output axes (Nastran CD frame) in the case axes; ``mdet`` = +-1 the sign of the
    moments (-1 when the structure was mirrored into the case axes).  ``part`` selects one output view:
    ``aero`` (inertia rows zero), ``inertia`` (aero rows zero), ``total`` or ``None`` (both, labels without a
    part suffix).  The functions of this module that take stations (:func:`aero_load_matrix`,
    :func:`nodal_load_matrix`, :func:`modal_load_matrices`, :func:`aero_load_table`) accept monitor points."""
    name: str
    point: np.ndarray
    axes: np.ndarray
    components: tuple
    aero6: np.ndarray
    node_xyz: np.ndarray
    node_index: np.ndarray
    n_nodes: int = 0
    part: str | None = None
    label: str = ""
    info: dict | None = None
    mdet: float = 1.0
    grid_ids: np.ndarray | None = None          # deck ids of the set grids (node_index order)
    is_monitor = True
    surfaces = None
    box_mask = None
    node_mask = None

    def __post_init__(self):
        self.point = np.asarray(self.point, float)
        self.axes = np.asarray(self.axes, float).reshape(3, 3)
        self.aero6 = np.asarray(self.aero6, float)
        self.node_xyz = np.asarray(self.node_xyz, float).reshape(-1, 3)
        self.node_index = np.asarray(self.node_index, int).ravel()

    @property
    def labels(self) -> list[str]:
        suf = f".{self.part}" if self.part else ""
        return [f"{self.name}.{c}{suf}" for c in self.components]

    def _sel(self):
        return [COMPONENTS.index(c) for c in self.components]

    def view(self, part):
        from dataclasses import replace
        return replace(self, part=part)

    def _rot6(self) -> np.ndarray:
        R = np.zeros((6, 6))
        R[:3, :3] = self.axes
        R[3:, 3:] = self.mdet * self.axes
        return R

    def outboard(self, pts) -> np.ndarray:            # no cutting plane (zona6 body panels: none belong to the set)
        return np.zeros(len(np.asarray(pts)), bool)

    def aero_rows(self, mesh) -> np.ndarray:
        n = mesh.n
        if self.aero6.shape[1] != n:
            raise ValueError(f"monitor {self.name}: built for {self.aero6.shape[1]} aero boxes, the mesh has {n}")
        if self.part == "inertia":
            return np.zeros((len(self.components), n))
        return (self._rot6() @ self.aero6)[self._sel()]

    def nodal_rows(self, nodes, ids=None) -> np.ndarray:
        """(ncomp, 6 Nn) resultant of nodal loads at the set grids among ``nodes`` (matched by grid id when
        ``ids`` and :attr:`grid_ids` are given, else by coordinates)."""
        nodes = np.asarray(nodes, float)
        nn = nodes.shape[0]
        T = np.zeros((6, 6 * nn))
        if self.part != "aero" and self.node_index.size:
            for j in self._match(nodes, ids):
                b = 6 * j
                dx, dy, dz = nodes[j] - self.point
                T[0:3, b:b + 3] = np.eye(3)
                T[3:6, b:b + 3] = np.array([[0.0, -dz, dy], [dz, 0.0, -dx], [-dy, dx, 0.0]])
                T[3:6, b + 3:b + 6] = np.eye(3)
        return (self._rot6() @ T)[self._sel()]

    def _match(self, nodes, ids=None) -> np.ndarray:
        """Indices of the set grids in ``nodes`` (the case nodes, or an FE node list in the same axes)."""
        idx = self.node_index
        if ids is not None and self.grid_ids is not None and len(ids) == nodes.shape[0]:
            pos = {int(g): j for j, g in enumerate(np.asarray(ids).ravel())}
            if all(int(g) in pos for g in self.grid_ids):
                return np.array([pos[int(g)] for g in self.grid_ids], int)
        if nodes.shape[0] == self.n_nodes and idx.max() < nodes.shape[0] and \
                np.allclose(nodes[idx], self.node_xyz, rtol=0.0, atol=1e-9 * max(1.0, float(np.abs(nodes).max()))):
            return idx
        from scipy.spatial import cKDTree
        d, j = cKDTree(nodes).query(self.node_xyz)
        tol = 1e-6 * max(1.0, float(np.ptp(nodes, axis=0).max()) if nodes.size else 1.0)
        if np.any(d > tol):
            raise ValueError(f"monitor {self.name}: {int(np.sum(d > tol))} of its {len(d)} grids are not nodes of the "
                             "FE model that carries the mass (inertia part not available)")
        return j


def _cross_rows(d: np.ndarray, f_dir: np.ndarray) -> np.ndarray:
    """(N,3) moment arms x (N,3) unit forces -> (N,3) moments."""
    return np.cross(d, f_dir)


def station_boxes(mesh, station: MonitorStation) -> np.ndarray:
    """(N,) True for the aero boxes in the free body of a cut (outboard of it, on its surfaces)."""
    on = station.outboard(mesh.center)
    if station.surfaces:
        names = [sf.name or "" for sf in mesh.surfaces]
        keep = np.array([any(n.startswith(p) for p in station.surfaces) for n in names], bool)
        if not keep.any():
            raise ValueError(f"station {station.name}: no surface name starts with {', '.join(station.surfaces)}; "
                             f"the surfaces are {', '.join(n for n in names if n)}")
        on = on & keep[np.asarray(mesh.surface_id)]
    if station.box_mask is not None and len(station.box_mask) == len(on):
        on = on & np.asarray(station.box_mask, bool)
    return on


def pad_columns(rows, ns: int) -> np.ndarray:
    """(nr, nmodes) -> (nr, ns): zero columns for coordinates behind the structural modes (hinge rotations)."""
    rows = np.atleast_2d(rows)
    out = np.zeros((rows.shape[0], ns))
    n = min(ns, rows.shape[1])
    out[:, :n] = rows[:, :n]
    return out


def with_hinge_inertia(Ti, ns: int, mesh, stations, nc: int = 0) -> np.ndarray:
    """Inertia rows ``Ti`` (nr, nmodes) of ``stations`` with a column for each of the ``ns`` coordinates: the
    hinge degrees of freedom, which follow the structural modes, get the inertia of the control's own mass
    (:func:`flaap.hinge.station_rows`).  ``nc`` controls that are inputs add ``nc`` more columns, the loads per unit
    control acceleration, when their mass is known (``mesh.control_inertia``)."""
    from .hinge import station_rows
    n, out = np.atleast_2d(Ti).shape[1], pad_columns(Ti, ns)
    nh = len(getattr(mesh, "hinge_inertia", None) or ())
    if nh and ns - n == nh:
        out[:, n:] = np.vstack([station_rows(mesh, s) for s in stations])
    if nc and len(getattr(mesh, "control_inertia", None) or ()) == nc:
        out = np.hstack([out, np.vstack([station_rows(mesh, s, controls=True) for s in stations])])
    return out


def aero_load_matrix(mesh, station: MonitorStation) -> np.ndarray:
    """(ncomp, N) matrix T with station loads = q T dCp (dCp per box).

    ``station.surfaces`` (name prefixes) restricts the free body to the boxes of those surfaces, e.g.
    the right wing panels for a wing-root cut that the V-tail also crosses.  A :class:`MonitorPoint` gives its
    own rows (set grids through the spline transpose, set boxes)."""
    if getattr(station, "is_monitor", False):
        return station.aero_rows(mesh)
    on = station_boxes(mesh, station)
    F =(mesh.area[:, None] * mesh.normal) * on[:, None]          # per unit dCp
    Mo = _cross_rows(mesh.force_point - station.point, F)
    T = np.vstack([F.T, Mo.T])
    return T[station._sel()]


def nodal_load_matrix(nodes: np.ndarray, station: MonitorStation) -> np.ndarray:
    """(ncomp, 6 Nn) matrix summing nodal forces/moments of outboard nodes (of the set grids of a
    :class:`MonitorPoint`)."""
    if getattr(station, "is_monitor", False):
        return station.nodal_rows(nodes)
    nodes = np.asarray(nodes, float)
    nn = nodes.shape[0]
    on = station.outboard(nodes)
    if station.node_mask is not None and len(station.node_mask) == nn:
        on = on & np.asarray(station.node_mask, bool)
    d = nodes - station.point
    T = np.zeros((6, 6 * nn))
    for j in np.where(on)[0]:
        b = 6 * j
        T[0:3, b:b + 3] = np.eye(3)
        # moment of a unit force e_i at arm d: d x e_i
        dx, dy, dz = d[j]
        T[3:6, b:b + 3] = np.array([[0.0, -dz, dy], [dz, 0.0, -dx], [-dy, dx, 0.0]])
        T[3:6, b + 3:b + 6] = np.eye(3)
    return T[station._sel()]


def _matmul(A, B):
    return np.asarray(A @ B) if not sp.issparse(A) else np.asarray((A @ B))


SUPPORT_SHARE_MIN = 0.02


def _diagonal(K):
    return np.asarray(K.diagonal() if hasattr(K, "diagonal") else np.diag(K), float)


def warn_support_beyond_cut(nodes, reactions, station) -> float:
    """Supports on both sides of the cut: a warning that the station loads (aero + inertia, or ``K u``, of the part
    outboard of the cut) leave out the reaction of the supports outboard of it.  ``reactions`` (6 Nn, nm): ``K Phi`` at
    the constrained DOFs, zero elsewhere.  Returns the largest share, over the modes, of the support forces that acts
    outboard; 0 when every loaded support is on one side (a cut at the root: the station is the total load)."""
    if getattr(station, "is_monitor", False):
        return 0.0
    nodes = np.asarray(nodes, float)
    R = np.linalg.norm(np.asarray(reactions, float).reshape(len(nodes), 6, -1)[:, :3], axis=1)      # (Nn, nm)
    d = (nodes - station.point) @ station.normal
    far = 1e-3 * max(float(np.ptp(d)), 1e-12)
    out = d > far
    if station.node_mask is not None and len(station.node_mask) == len(out):
        out = out & np.asarray(station.node_mask, bool)
    a, b = R[out].sum(axis=0), R[d < -far].sum(axis=0)
    big = a + b > 1e-3 * max(float((a + b).max(initial=0.0)), 1e-300)
    s = a[big] / (a + b)[big]
    share = float(s.max(initial=0.0))
    if share < SUPPORT_SHARE_MIN or float(s.min(initial=1.0)) > 1.0 - SUPPORT_SHARE_MIN:
        return 0.0
    from .notices import warn
    j = int(np.argmax(np.where(out, R.sum(axis=1), -1.0)))
    warn(f"Station {station.name}: the structure is also supported outboard of this cut (at "
         f"({', '.join(f'{x:.4g}' for x in nodes[j])}) m among others). The station loads are the air and inertia loads "
         "outboard of the cut without the reaction of that support, so they are not the internal load at the cut. Put the "
         "station outboard of the support, or take the internal load from the element stresses.")
    return share


def ground_spring_forces(nodes, mul_K, Phi, diag=None):
    """Forces of the springs to ground in the modes ``Phi`` (6 Nn, nm), as an array of the same shape.  A rigid
    translation strains nothing but them, so ``K`` times the three translations is the spring matrix of each grid;
    moments are left at zero.  ``diag``: diagonal of ``K`` (the scale below which a value is round-off)."""
    n = len(nodes)
    E = np.zeros((6 * n, 3))
    for i in range(3):
        E[i::6, i] = 1.0
    G = np.asarray(mul_K(E)).reshape(n, 6, 3)[:, :3]                                        # (Nn, 3, 3)
    scale = float(np.abs(diag).reshape(n, 6)[:, :3].max(initial=0.0)) if diag is not None else float(np.abs(G).max(initial=0.0))
    G = np.where(np.linalg.norm(G, axis=(1, 2))[:, None, None] > 1e-8 * max(scale, 1e-300), G, 0.0)
    F = np.zeros((n, 6, np.asarray(Phi).shape[1]))
    F[:, :3] = np.einsum("nij,njk->nik", G, np.asarray(Phi, float).reshape(n, 6, -1)[:, :3])
    return F.reshape(6 * n, -1)


def _beyond(nodes, station):
    """(outboard of the cut, inboard of it): the structural nodes that are not on the cutting plane."""
    d = (nodes - station.point) @ station.normal
    far = 1e-3 * max(float(np.ptp(d)), 1e-12)
    out = d > far
    if station.node_mask is not None and len(station.node_mask) == len(out):
        out = out & np.asarray(station.node_mask, bool)
    return out, d < -far


def warn_ground_spring_beyond_cut(nodes, springs, reactions, station) -> float:
    """The same for springs to ground (``springs``: :func:`ground_spring_forces`; ``reactions``: the constrained DOFs):
    a warning when they carry load outboard of the cut.  Returns the largest share, over the modes, of the support
    forces; 0 without such a spring, and 0 when nothing lies inboard and nothing else holds the structure (total load)."""
    if getattr(station, "is_monitor", False):
        return 0.0
    nodes = np.asarray(nodes, float)
    size = lambda R: np.linalg.norm(np.asarray(R, float).reshape(len(nodes), 6, -1)[:, :3], axis=1)
    S, R = size(springs), size(reactions)
    out, inb = _beyond(nodes, station)
    a, total = S[out].sum(axis=0), S.sum(axis=0) + R.sum(axis=0)
    big = total > 1e-3 * max(float(total.max(initial=0.0)), 1e-300)
    share = float((a[big] / total[big]).max(initial=0.0))
    if share < SUPPORT_SHARE_MIN or not (inb.any() or R.any()):
        return 0.0
    from .notices import warn
    j = int(np.argmax(np.where(out, S.sum(axis=1), -1.0)))
    warn(f"Station {station.name}: a spring to ground outboard of this cut (at "
         f"({', '.join(f'{x:.4g}' for x in nodes[j])}) m) carries part of the load. The station loads are the air and "
         "inertia loads outboard of the cut without the force of that spring, so they are not the internal load at the "
         "cut. Put the station outboard of the spring, or take the internal load from the element stresses.")
    return share


def warn_ground_element_beyond_cut(name, node, nodes, station) -> bool:
    """A nonlinear element between grid ``node`` (its position) and ground: the warning of
    :func:`warn_ground_spring_beyond_cut` for an element that is not in the stiffness matrix."""
    if getattr(station, "is_monitor", False):
        return False
    P = np.vstack([np.asarray(node, float)[None], np.asarray(nodes, float)])
    d = (P - station.point) @ station.normal
    if not d[0] > 1e-3 * max(float(np.ptp(d)), 1e-12):
        return False
    from .notices import warn
    warn(f"Station {station.name}: the nonlinear element {name} holds the structure to ground outboard of this cut (at "
         f"({', '.join(f'{x:.4g}' for x in P[0])}) m). The station loads are the air and inertia loads outboard of the cut "
         "without the force of that element, so they are not the internal load at the cut. Put the station outboard of "
         "the element.")
    return True


def modal_load_matrices(modal, station: MonitorStation, fe=None):
    """Inertia and stiffness load matrices for a modal model.

    Returns ``(T_inertia, T_stiffness)`` (ncomp, nm) such that the station
    load is ``T_inertia @ eta''`` (FSM inertia part, ``-T M Phi``) and
    ``T_stiffness @ eta`` (MDM, ``T K Phi``).  ``fe`` defaults to
    ``modal.fe``.
    """
    fe = fe or modal.fe
    if fe is None:
        raise ValueError("modal_load_matrices needs the FE model (modal.fe)")
    Phi = modal.dof_vectors()
    T = nodal_load_matrix(fe.nodes, station)
    MPhi = _matmul(fe.M, Phi)
    KPhi = _matmul(fe.K, Phi)
    springs = ground_spring_forces(fe.nodes, lambda X: _matmul(fe.K, X), Phi, _diagonal(fe.K))
    if springs.any():
        held = np.zeros_like(KPhi)
        held[fe.fixed] = KPhi[fe.fixed]
        warn_ground_spring_beyond_cut(fe.nodes, springs, held, station)
    if len(fe.fixed):
        # forces at constrained DOFs go straight into the supports and are
        # not loads on the free body (consistent-mass inertia at a clamped
        # node, reactions)
        R = np.zeros_like(KPhi)
        R[fe.fixed] = KPhi[fe.fixed]
        warn_support_beyond_cut(fe.nodes, R, station)
        KPhi = KPhi.copy()
        MPhi = MPhi.copy()
        KPhi[fe.fixed] = 0.0
        MPhi[fe.fixed] = 0.0
    return -T @ MPhi, T @ KPhi


def gravity_load(fe, station: MonitorStation, nz: float = 1.0, g: float = 9.80665) -> np.ndarray:
    """Station load of the outboard mass under a vertical load factor
    ``nz`` (inertia + gravity: nodal force ``-nz g m`` along z)."""
    nn = fe.nodes.shape[0]
    a = np.zeros(6 * nn)
    a[2::6] = -nz * g          # downward body force per unit mass
    T = nodal_load_matrix(fe.nodes, station)
    return T @ _matmul(fe.M, a)


def aero_load_table(table, mesh, stations):
    """Tabulated aerodynamic station loads per unit q.

    Returns ``(labels, rows (nk, nr, nm), rows_g (nk, nr) | None)`` from the
    box pressures stored in a :class:`GAFTable` (``keep_cp=True``).
    """
    if table.cp is None:
        raise ValueError("the loads need the panel pressures, and this aerodynamic table holds none "
                         "(GAFTable.cp: build the table with keep_cp=True)")
    T = np.vstack([aero_load_matrix(mesh, s) for s in stations])
    labels = sum((s.labels for s in stations), [])
    zb = getattr(table, "zona6_bodies", None)
    if zb is not None:                      # wing-body table: carry-through boxes carry no load of their own
        T = T * ~zb["interior"][None, :]
    rows = np.einsum("rn,knm->krm", T, table.cp)
    rows_g = None if table.cpg is None else np.einsum("rn,kn->kr", T, table.cpg)
    if zb is not None:
        Tb = body_load_matrix(zb, mesh, stations)
        cb, cbg = _body_pressures(zb, table)
        rows = rows + np.einsum("rb,kbm->krm", Tb, cb[:, :, :rows.shape[2]])
        if rows_g is not None and cbg is not None:
            rows_g = rows_g + np.einsum("rb,kb->kr", Tb, cbg)
    return labels, rows, rows_g


def zona6_body_info(zm, nodes=None) -> dict:
    """What :func:`aero_load_table` needs of a wing-body (zona6) table: the body panels, their pressures per mode
    column ``cp`` (nk, Nb, nm) and gust ``cpg``, the carry-through boxes (``interior``) and ``on_structure`` (Nb,)
    bool, the panels of the bodies that are part of the structure (attached to a grid, fitted to >= 4 structural nodes
    or moving with the modes; a body held fixed is not) and ``anchor`` (Nb, 3), the point that decides on which side of
    a cut a panel lies: the grid of an attached body (its whole load goes there), the point of the line for a body
    fitted to grids on one line (its sections are rigid: the line carries their load, as it carries the mass of the
    grids), else the panel centroid.  ``nodes``: the structural node coordinates the attach indices refer to.  Set it
    as ``table.zona6_bodies``."""
    bp = zm.bodies
    attach = getattr(bp, "attach", {}) or {}
    sn = getattr(bp, "struct_nodes", None) or []
    keep = np.array([(i in attach) or (len(idx) >= 4) for i, idx in enumerate(sn)], bool)
    on = keep[bp.body_id] if keep.size else np.zeros(bp.n, bool)
    d = getattr(getattr(zm, "bm", None), "d", None)
    if d is not None and np.size(d):                       # rigid-body modes of a model without grids in the body
        moves = np.abs(d).max(axis=(1, 2)) > 0.0
        for i in np.unique(bp.body_id):
            on[bp.body_id == i] |= bool(moves[bp.body_id == i].any())
    anchor = np.array(bp.centroid, float)
    if nodes is not None:
        from .launcher.builder import _collinear
        for i, idx in enumerate(sn):
            line = _collinear(np.asarray(nodes, float)[idx]) if i not in attach and len(idx) >= 4 else None
            if line is not None:
                s = (np.asarray(nodes, float)[idx] - line[0]) @ line[1]
                p = np.clip((anchor[bp.body_id == i] - line[0]) @ line[1], s.min(), s.max())
                anchor[bp.body_id == i] = line[0] + np.outer(p, line[1])
        for i, j in attach.items():
            anchor[bp.body_id == i] = np.asarray(nodes, float)[j]
    return {"bodies": bp, "anchor": anchor, "cp": np.asarray(zm.body_cp), "cpg": None if zm.body_cpg is None else np.asarray(zm.body_cpg),
            "interior": np.asarray(zm.interior, bool), "on_structure": on}


def _body_pressures(zb, table):
    cb, cbg = zb["cp"], zb.get("cpg")
    if cb.shape[0] != len(table.k):
        raise ValueError("the zona6 body pressures do not belong to this GAF table (other reduced frequencies)")
    return cb, cbg


def body_load_matrix(zb, mesh, stations) -> np.ndarray:
    """(nr, Nb) matrix: station loads from the zona6 body panel pressures, ``q T_b Cp_b`` (Cp positive outward, the
    force on the panel is ``-Cp A n``).  A panel belongs to the outboard free body of a station when its anchor
    (:func:`zona6_body_info`) lies on the positive side and its body is part of the
    structure (``zb['on_structure']``); the moment is taken about the station point from the panel centroid; stations restricted
    to named surfaces (``surfaces``) or to a box set (``box_mask``, automatic span stations) take lifting-surface
    boxes only."""
    bp = zb["bodies"]
    f = -(bp.area[:, None] * bp.normal)                          # per unit Cp
    rows = []
    for s in stations:
        on = s.outboard(zb["anchor"]) & zb["on_structure"]
        if s.surfaces or s.box_mask is not None:
            on = np.zeros_like(on)
        Fb = f * on[:, None]
        Mo = _cross_rows(bp.centroid - s.point, Fb)
        rows.append(np.vstack([Fb.T, Mo.T])[s._sel()])
    return np.vstack(rows)


def station_output_group(system, table, mesh, modal, stations, method: str = "fsm", nm=None):
    """Attach station loads to an :class:`~flaap.timedomain.AeroelasticSystem`.

    ``method``: ``'fsm'`` (aero + inertia, summation of forces),
    ``'mdm'`` (mode displacement), ``'both'`` (two groups, suffixes
    ``.fsm`` / ``.mdm``) or ``'aero'`` (aerodynamic part only, suffix
    ``.aero`` - for modal models without FE matrices, e.g. a Nastran
    f06 import, whose inertia / elastic loads cannot be recovered).
    ``nm`` (:class:`flaap.loads_net.NodalMass`) gives the mass and stiffness of a modal model without
    ``modal.fe`` (a Nastran bulk deck, a re-oriented FE model).
    """
    from .timedomain import OutputGroup
    labels = sum((s.labels for s in stations), [])
    ns = system.ns
    groups = []

    def matrices(s):
        if nm is None:
            return modal_load_matrices(modal, s)
        from .loads_net import station_ops
        ops, r = station_ops(nm, s, False), [COMPONENTS.index(c) for c in s.components]
        return ops.Ti[r], ops.Tk[r]

    if method == "aero":
        lab, rows, rows_g = aero_load_table(table, mesh, stations)
        groups.append(system.add_aero_output([l + ".aero" for l in labels], table.k, rows, rows_g))
        return groups
    if method in ("fsm", "both"):
        lab, rows, rows_g = aero_load_table(table, mesh, stations)
        Ti = with_hinge_inertia(np.vstack([matrices(s)[0] for s in stations]), ns, mesh, stations, system.nc)
        lab = [l + (".fsm" if method == "both" else "") for l in labels]
        groups.append(system.add_aero_output(lab, table.k, rows, rows_g, inertia=Ti))
    if method in ("mdm", "both"):
        Tk = pad_columns(np.vstack([matrices(s)[1] for s in stations]), ns)
        lab = [l + (".mdm" if method == "both" else "") for l in labels]
        groups.append(system.add_output(OutputGroup(lab, stiffness=Tk)))
    return groups


def monitor_views(monitors, with_inertia: bool) -> list:
    """Output views of monitor points: ``aero``, ``inertia`` and ``total`` per monitor (``with_inertia``), else
    the ``aero`` view only."""
    parts = MONITOR_PARTS if with_inertia else ("aero",)
    return [m.view(p) for m in monitors for p in parts]


def monitor_inertia_rows(views, nm=None, modal=None) -> np.ndarray:
    """(nr, ns) inertia rows ``-T Z M Phi`` of monitor views from a nodal mass model ``nm``
    (:class:`flaap.loads_net.NodalMass`: FE of the modal model, re-oriented FE or Nastran bulk-deck FE; grids
    matched by id), or from ``modal.fe`` (:func:`modal_load_matrices`)."""
    if nm is not None:
        MPhi = nm.zero(nm.mul_M(nm.Phi))
        return np.vstack([-(s.nodal_rows(nm.nodes, nm.node_ids) @ MPhi) for s in views])
    return np.vstack([modal_load_matrices(modal, s)[0] for s in views])


def monitor_output_group(system, table, mesh, modal, monitors, with_inertia: bool | None = None, nm=None):
    """Attach the monitor points to an :class:`~flaap.timedomain.AeroelasticSystem` as ONE output group with the
    labels ``<monitor>.<comp>.aero`` / ``.inertia`` / ``.total`` (aero part only without a mass model).  The
    inertia comes from ``nm`` (:func:`flaap.loads_net.nodal_mass_model`) or ``modal.fe``.  Returns
    ``(group, views)``."""
    if with_inertia is None:
        with_inertia = nm is not None or getattr(modal, "fe", None) is not None
    views = monitor_views(monitors, with_inertia)
    labels, rows, rows_g = aero_load_table(table, mesh, views)
    Ti = None
    if with_inertia:
        Ti = with_hinge_inertia(monitor_inertia_rows(views, nm, modal), system.ns, mesh, views, system.nc)
    g = system.add_aero_output(labels, table.k, rows, rows_g, inertia=Ti)
    return g, views


def monitor_definitions(monitors) -> list:
    """Records of the monitor definitions for the monitors file (``table monitors``)."""
    rec = []
    for m in monitors:
        i = m.info or {}
        rec.append({"monitor": m.name, "card": i.get("card", "MONPNT1"), "aecomp": i.get("aecomp", ""),
                    "set": i.get("kind", ""), "n_grids": int(m.node_index.size), "n_boxes": int(i.get("n_boxes", 0)),
                    "x": float(m.point[0]), "y": float(m.point[1]), "z": float(m.point[2]),
                    "cp": int(i.get("cp", 0)), "cd": int(i.get("cd", 0)), "components": " ".join(m.components),
                    "missing_grids": int(len(i.get("missing", ()))), "label": m.label or ""})
    return rec


def monitor_file_data(monitors, *, t=None, get=None, static=None, stats=None, kind_note="", meta=None) -> dict:
    """Contract dictionary of ``monitors_<run>.txt`` (kind ``monitors``).

    Time response: ``t`` and ``get(label) -> (nt,)``; table ``peaks`` (``monitor component part max t_max min
    t_min``).  Static (trim): ``static`` = ``{label: value}``; table ``values`` (``monitor component aero inertia
    total``).  Statistics (continuous turbulence): ``stats`` = ``{label: {name: value}}``; table ``statistics``
    (``monitor component part`` + the names)."""
    d = {"meta": dict({"axes": "components in the monitor's output frame (Nastran CD; CD 0 = the case axes, x "
                               "downstream, y right, z up), about the monitor point; N and N m",
                       "parts": "aero = aerodynamic box forces of the set (SET1 grids: box forces moved onto the "
                                "grids by FLAAP's spline transpose G_f^T; CAERO / AELIST: the box forces); inertia "
                                "= -M Phi eta'' of the set grids (rigid-body and n_z g included); total = aero + "
                                "inertia (Nastran AEROSG2D / INERTIAL / TOTAL)",
                       "note": kind_note}, **(meta or {})),
         "monitors": monitor_definitions(monitors)}
    rows = []
    if static is not None:
        for m in monitors:
            for c in m.components:
                r = {"monitor": m.name, "component": c}
                for p in MONITOR_PARTS:
                    x = static.get(f"{m.name}.{c}.{p}")
                    r[p] = None if x is None else float(x)
                rows.append(r)
        d["values"] = rows
        return d
    if stats is not None:
        for m in monitors:
            for p in MONITOR_PARTS:
                for c in m.components:
                    s = stats.get(f"{m.name}.{c}.{p}")
                    if s is not None:
                        rows.append(dict({"monitor": m.name, "component": c, "part": p},
                                         **{k: (None if x is None else float(x)) for k, x in s.items()}))
        d["statistics"] = rows
        if t is None:
            return d
        rows = []
    tt = np.asarray(t, float)
    for m in monitors:
        for p in MONITOR_PARTS:
            for c in m.components:
                try:
                    y = np.asarray(get(f"{m.name}.{c}.{p}"), float)
                except (KeyError, ValueError):
                    continue
                if y.size == 0:
                    continue
                i1, i2 = int(np.argmax(y)), int(np.argmin(y))
                rows.append({"monitor": m.name, "component": c, "part": p, "max": float(y[i1]),
                             "t_max": float(tt[i1]), "min": float(y[i2]), "t_min": float(tt[i2])})
    d["peaks"] = rows
    return d


def correlated_loads(y: np.ndarray, labels, pair) -> dict:
    """Peak values and correlated (time-consistent) values of two load
    components from a time history ``y`` (nt, nout), e.g. bending vs torque
    for loads envelopes / potato plots."""
    i, j = labels.index(pair[0]), labels.index(pair[1])
    out = {}
    for name, idx in (("max_" + pair[0], np.argmax(y[:, i])), ("min_" + pair[0], np.argmin(y[:, i])),
                      ("max_" + pair[1], np.argmax(y[:, j])), ("min_" + pair[1], np.argmin(y[:, j]))):
        out[name] = (float(y[idx, i]), float(y[idx, j]))
    return out
