"""Net structural loads: aerodynamic + inertial loads on any FE model with nodal mass, three load recovery
methods, dynamic (time-correlated / phased) loads and net nodal load sets at the critical time points.

Nodal mass model (:func:`nodal_mass_model`)
    The routes recover the inertia part of a station load from the FE mass matrix (``-T M Phi eta''``).  Until
    now that needed ``case.modal.fe``, which a structure transform (``struct_mirror`` / ``struct_rotate``),
    ``rigid_body_axes`` and the Nastran bulk-deck FE (``structure nastran`` with ``.bdf``) do not carry, so
    those cases printed aerodynamic-only loads.  :class:`NodalMass` gathers ``M``, ``K``, the constrained
    DOFs and the mode shapes ``Phi`` (columns = ``case.names``) on the FE nodes, in the aerodynamic axes and
    SI, from (in this order)

    a. ``case.modal.fe`` (FE beam / plate / shell / solid models built by FLAAP);
    b. ``case.extra["fe_model"]``: the same FE before the structure transform or the body-axes model
       (re-oriented here: ``M' = R M R^T``, ``R = blkdiag(Q, det(Q) Q)`` per node);
    c. ``case.extra["nastran_fe"]``: the Nastran bulk-deck FE (all grids, CONM2 / CMASS / RBE included;
       deck units -> SI through ``length_scale`` / ``mass_scale``).  The case shapes are expanded to all
       grids by a least-squares fit on the six rigid motions and the full elastic shapes
       (``fe.info["modes_full"]``); the fit residual is reported.

    A modal-only import (``.f06``, OpenRadioss / CalculiX ``.frd`` without the deck, legacy decks) has no
    nodal mass: :func:`nodal_mass_model` returns ``(None, reason)`` and every output says that the loads are
    the aerodynamic part only (labelled ``aero``, never ``net``).

Load recovery (``loads_method``)
    ``fsm``  force summation: box pressure forces of the outboard boxes + nodal inertia ``-T Z M Phi eta''``
             (the existing ``station_output_group`` method ``fsm``, here with any of the mass sources a-c).
    ``mdm``  mode displacement: ``T Z K Phi eta`` (elastic forces of the retained modes).
    ``mam``  mode acceleration: quasi-static solution with the full stiffness and the modal inertia,
             ``u = S (F - M Phi eta'')``, station load ``W (F - M Phi eta'')`` with ``W = T Z K S``; ``F`` are
             the spline-transposed nodal aerodynamic forces (control and gust columns included).  Restrained
             models: ``S`` is the static flexibility of the FE (FLAAP's sparse LU, or the Nastran FE's own
             solver with its MPC / RBE constraints).  Free-free models: inertia relief,
             ``u = (K + M Phi_r Phi_r^T M)^-1 P x`` with ``P = I - M Phi_r (Phi_r^T M Phi_r)^-1 Phi_r^T``; since
             ``K Phi_r = 0`` this gives ``K u = P x`` and ``W = T Z P`` (no solve).
             Rigid elements (RBE2 / RBE3 / RBAR / MPC) across the cut: the elastic forces ``K u`` of the
             retained elements leave out the load carried by the rigid elements, ``K u = x - f_c`` with the
             constraint forces ``f_c = (I - K S) x`` (self-equilibrated over the whole element).  The cut
             load is ``T Z (K u + f_c)``, so ``W = T Z K S + T Z (I - K S)`` (:func:`station_ops` evaluates the
             two parts and reports the constraint share ``|T Z (I - K S)| / |T Z|`` of the station; it is zero
             without a rigid element across the cut).
    ``T`` sums the forces / moments of the outboard nodes about the station point (global axes), ``Z`` zeroes
    the constrained DOFs (their loads go into the supports).  Modal damping forces are not in any of the three
    (they are not section loads of the free body).  The routes' own outputs keep their method; these methods
    apply to the new ``loads_*`` files only.

Station components
    ``Fx Fy Fz Mx My Mz`` in global (aerodynamic) axes about the station point (the sign convention of
    :mod:`flaap.loads`), plus ``Mb`` and ``Mt``: bending and torsion about the station axes,
    ``e_t = normal``, ``e_b = normal x e_z / |normal x e_z|`` (``Mb = M . e_b``, ``Mt = M . e_t``); for the
    root cut of a right wing (normal +y) ``Mb = Mx`` (tip up positive) and ``Mt = My`` (nose up positive).  A
    swept station gives its normal along the swept reference axis (``stationN name, x, y, z, nx, ny, nz``).

Files (all read back with :func:`flaap.io.results_txt.read_result`):

    ``loads_gust.txt``        discrete gust: peaks with time and the correlated loads of the same station,
                              the +/- gust envelope, critical nodal load sets
    ``loads_turbulence.txt``  continuous turbulence: sigma (A_bar), N_0, correlation coefficients, design
                              values with their correlated loads, equal-probability ellipses
    ``loads_trim.txt``        static trim (free-free / restrained): aero, inertia and net totals, equilibrium
                              residual, station loads by method
    ``loads_<run>.txt``       maneuver / transient: peaks with time and correlated loads of the routes' own
                              station outputs
    ``timehist_loads_gust.txt`` station load time histories of every method
    ``loads_set_<station>_<comp>_<max|min>.bdf | .inp``   net nodal load sets (Nastran FORCE / MOMENT or ccx
                              *CLOAD); the inertia forces are explicit nodal forces (no GRAV card to add)
"""
from __future__ import annotations

import copy
import math
from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp

from .loads import (COMPONENTS, MonitorStation, aero_load_matrix, nodal_load_matrix,
                    ground_spring_forces, warn_ground_spring_beyond_cut, warn_support_beyond_cut)

G0 = 9.80665
DERIVED = ("Mb", "Mt")
SET_COMPONENTS = ("Fz", "Mb", "Mt")      # station components whose extremes get a nodal load set
ALL_COMPONENTS = COMPONENTS + DERIVED
METHODS = ("fsm", "mdm", "mam")
RIGID_NAMES = ("plunge", "pitch", "roll", "yaw", "surge", "lateral", "sway")

INCLUDED = ("aerodynamic box pressure forces (structural modes, control and gust columns) and nodal inertia "
            "-M Phi eta'' (elastic and rigid-body accelerations; gravity enters through the trim load factor)")
EXCLUDED = "modal (structural) damping forces; loads on bodies / fuselage panels"


# ============================================================================ nodal mass model
@dataclass
class NodalMass:
    nodes: np.ndarray                  # (Nn, 3) aero axes, SI
    M0: object                         # (6Nn, 6Nn) sparse, SI, original (structure) axes
    K0: object
    rot: object                        # sparse (6Nn, 6Nn) original -> aero axes, or None
    keep: np.ndarray                   # (6Nn,) bool, False at constrained DOFs (original axes)
    Phi: np.ndarray                    # (6Nn, ns) aero axes, columns = case.names[:ns]
    node_ids: np.ndarray
    case_rows: np.ndarray              # rows of case.modal.nodes in ``nodes``
    source: str
    free_free: bool
    rigid: list = field(default_factory=list)    # indices of the rigid-body modes in case.names
    solver: object = None              # F (6Nn,) aero SI -> u (6Nn,) or None
    solver_note: str = ""
    mass_factor: float = 1.0           # half-model factor of a full-span structure (totals only)
    fit_residual: float = 0.0
    notes: list = field(default_factory=list)

    @property
    def nn(self) -> int:
        return self.nodes.shape[0]

    def _to0(self, X):
        return X if self.rot is None else self.rot.T @ X

    def _from0(self, X):
        return X if self.rot is None else self.rot @ X

    def mul_M(self, X):
        return np.asarray(self._from0(self.M0 @ self._to0(X)))

    def mul_K(self, X):
        return np.asarray(self._from0(self.K0 @ self._to0(X)))

    def zero(self, X):
        """Loads at the constrained DOFs removed (they go into the supports)."""
        X0 = np.asarray(self._to0(X))
        X0 = X0 * (self.keep[:, None] if X0.ndim == 2 else self.keep)
        return np.asarray(self._from0(X0))

    def case_dofs(self) -> np.ndarray:
        return (6 * self.case_rows[:, None] + np.arange(6)[None, :]).ravel()


def _rot_matrix(T, nn):
    if T is None or T.identity:
        return None
    Q = T.matrix
    b = np.zeros((6, 6))
    b[:3, :3] = Q
    b[3:, 3:] = T.det * Q
    return sp.kron(sp.identity(nn, format="csr"), sp.csr_matrix(b), format="csr")


def rigid_indices(case) -> list:
    names = list(case.names)
    try:
        Md = np.diag(np.atleast_2d(case.M))[:len(names)]
        Kd = np.diag(np.atleast_2d(case.K))[:len(names)]
        f = np.sqrt(np.maximum(Kd / Md, 0.0)) / (2 * np.pi)
    except Exception:                                                    # noqa: BLE001
        f = np.ones(len(names))
    return [i for i, n in enumerate(names) if n in RIGID_NAMES or str(n).startswith("rigid") or f[i] < 0.05]


def _fe_solver(K0, keep, rot):
    """Static solution of a restrained FEModel (sparse LU on the DOFs with stiffness)."""
    import scipy.sparse.linalg as spla
    K = sp.csr_matrix(K0)
    Kd = K.diagonal()
    free = np.where(keep & (np.abs(Kd) > 0))[0]
    lu = spla.splu(K[free][:, free].tocsc())

    def solve(F):
        F0 = F if rot is None else rot.T @ F
        u = np.zeros(K.shape[0])
        u[free] = lu.solve(np.asarray(F0, float)[free])
        return u if rot is None else rot @ u
    return solve


def _from_matrix(case, im):
    """Imported modes with a mass matrix from a file (:class:`flaap.io.mass_matrix.ImportedMass`)."""
    from .maneuver import rigid_transform
    from .structures.transform import transform_points
    T = case.extra.get("transform")
    ns = np.atleast_2d(case.M).shape[0]
    nn = len(im.ids)
    nodes = im.nodes if T is None or T.identity else transform_points(im.nodes, T)
    rot = _rot_matrix(T, nn)
    cids = getattr(case.modal, "node_ids", None)
    if cids is None:
        return None, "mass matrix file: the modal model has no node ids"
    order = np.argsort(im.ids)
    rows = order[np.clip(np.searchsorted(im.ids[order], np.asarray(cids, int)), 0, nn - 1)]
    if np.any(im.ids[rows] != np.asarray(cids, int)):
        return None, "mass matrix file: nodes of the modal model missing from the file's nodes"
    Pr = im.Phi if rot is None else np.asarray(rot @ im.Phi)
    Pc = np.asarray(case.modal.dof_vectors(), float)[:, :ns]
    cd = (6 * rows[:, None] + np.arange(6)[None, :]).ravel()
    B = np.hstack([Pr, rigid_transform(nodes, np.zeros(3)).reshape(-1, 6)])
    c = np.linalg.lstsq(B[cd] / np.maximum(np.linalg.norm(B[cd], axis=0), 1e-300), Pc, rcond=1e-10)[0]
    c /= np.maximum(np.linalg.norm(B[cd], axis=0), 1e-300)[:, None]
    res = float(np.linalg.norm(B[cd] @ c - Pc) / max(np.linalg.norm(Pc), 1e-300))
    Phi = B @ c
    Phi[cd] = Pc
    M0, K0 = im.operators()
    nm = NodalMass(nodes, M0, K0, rot, im.free_dofs(), Phi, im.ids, rows,
                   f"mass matrix {im.source} with the imported modes", False, rigid_indices(case),
                   mass_factor=float(case.extra.get("half_model_mass_factor", 1.0)), fit_residual=res)
    nm.notes += list(im.notes) + ["elastic forces of the modes from K Phi = M Phi omega^2 (no stiffness matrix in the "
                                  "import); a degree of freedom that moves in no imported mode counts as constrained"]
    if res > 1e-6:
        nm.notes.append(f"mode shapes of the case rebuilt from the imported ones with a residual {res:.2e}")
    nm.free_free = any(np.linalg.norm(Phi[~nm.keep, i]) <= 1e-8 * max(np.linalg.norm(Phi[:, i]), 1e-300)
                       for i in nm.rigid if i < ns)
    nm.solver_note = ("free-free: inertia relief about the case's rigid modes (W = T Z P)" if nm.free_free else
                      "imported modes carry no stiffness matrix; use loads_method fsm or mdm")
    return nm, ""


def _is_free_free(nm, n_fixed) -> bool:
    """Free-flying FE: no constraint at all, or a rigid mode of the case that the constraints leave free (a
    half model on its symmetry plane: plunge / pitch vanish on the fixed DOFs).  The restrained stiffness is
    then singular and the MAM uses inertia relief.  A rigid mode added on top of a clamped FE (it moves the
    clamped DOFs) leaves the model restrained."""
    if n_fixed == 0:
        return True
    for i in nm.rigid:
        if i < nm.Phi.shape[1]:
            p = nm.Phi[:, i]
            if np.linalg.norm(p[~nm.keep]) <= 1e-8 * max(np.linalg.norm(p), 1e-300):
                return True
    return False


def _from_femodel(case, fe, T, source):
    modal = case.modal
    ns = np.atleast_2d(case.M).shape[0]
    cn = np.asarray(modal.nodes, float)
    if fe.nodes.shape[0] != cn.shape[0]:
        return None, f"{source}: {fe.nodes.shape[0]} FE nodes but {cn.shape[0]} modal nodes"
    from .structures.transform import transform_points
    nodes = np.asarray(fe.nodes, float) if T is None or T.identity else transform_points(fe.nodes, T)
    if np.abs(nodes - cn).max() > 1e-6 * max(1.0, float(np.abs(cn).max())):
        return None, f"{source}: FE nodes do not coincide with the modal nodes"
    Phi = np.asarray(modal.dof_vectors(), float)
    if Phi.shape[1] < ns:
        return None, f"{source}: {Phi.shape[1]} shapes for {ns} generalized coordinates"
    Phi = Phi[:, :ns]
    nn = cn.shape[0]
    rot = _rot_matrix(T, nn)
    keep = np.ones(6 * nn, bool)
    keep[np.asarray(fe.fixed, int)] = False
    M0, K0 = sp.csr_matrix(fe.M), sp.csr_matrix(fe.K)
    ids = getattr(modal, "node_ids", None)
    ids = np.arange(1, nn + 1) if ids is None else np.asarray(ids, int)
    nm = NodalMass(cn, M0, K0, rot, keep, Phi, ids, np.arange(nn), source, False, rigid_indices(case),
                   mass_factor=float(case.extra.get("half_model_mass_factor", 1.0)))
    ff = nm.free_free = _is_free_free(nm, len(fe.fixed))
    if not ff:
        try:
            nm.solver = _fe_solver(K0, keep, rot)
            nm.solver_note = "sparse LU of the restrained FE stiffness"
        except Exception as e:                                           # noqa: BLE001
            nm.solver_note = f"static solution unavailable ({e})"
    else:
        nm.solver_note = ("free-free: inertia relief about the case's rigid modes (W = T Z P; the static part "
                          "T Z K K^+ P F of the MAM reduces to T Z P F)")
    return nm, ""


def _from_nastran(case, nfe):
    from .maneuver import rigid_transform
    from .structures.transform import transform_points
    v = case.values
    ls, ms = float(v.get("length_scale", 1.0)), float(v.get("mass_scale", 1.0))
    T = case.extra.get("transform")
    modal = case.modal
    ns = np.atleast_2d(case.M).shape[0]
    nn = len(nfe.node_ids)
    s6 = np.tile([1.0, 1, 1, ls, ls, ls], nn)
    S = sp.diags(s6)
    M0 = (ms * (S @ sp.csr_matrix(nfe.M) @ S)).tocsr()
    K0 = (ms * (S @ sp.csr_matrix(nfe.K) @ S)).tocsr()
    nodes = np.asarray(nfe.nodes, float) * ls
    if T is not None and not T.identity:
        nodes = transform_points(nodes, T)
    rot = _rot_matrix(T, nn)
    cids = getattr(modal, "node_ids", None)
    if cids is None:
        return None, "nastran FE: the modal model has no grid ids"
    order = np.argsort(nfe.node_ids)
    pos = np.searchsorted(nfe.node_ids[order], np.asarray(cids, int))
    rows = order[np.clip(pos, 0, nn - 1)]
    if np.any(nfe.node_ids[rows] != np.asarray(cids, int)):
        return None, "nastran FE: modal grids missing from the FE grid list"
    # basis on all grids (aero axes, SI): six rigid motions + full elastic shapes
    B = [rigid_transform(nodes, np.zeros(3)).reshape(-1, 6)]
    mf = nfe.info.get("modes_full") or {}
    unit = np.tile([ls, ls, ls, 1.0, 1.0, 1.0], nn)
    for lab in sorted(mf, key=lambda s: int("".join(c for c in s if c.isdigit()) or 0)):
        x = np.asarray(mf[lab], float).reshape(-1) * unit
        B.append((x if rot is None else rot @ x)[:, None])
    B = np.hstack(B)
    Pc = np.asarray(modal.dof_vectors(), float)[:, :ns]
    cd = (6 * rows[:, None] + np.arange(6)[None, :]).ravel()
    c, *_ = np.linalg.lstsq(B[cd], Pc, rcond=None)
    res = float(np.linalg.norm(B[cd] @ c - Pc) / max(np.linalg.norm(Pc), 1e-300))
    Phi = B @ c
    Phi[cd] = Pc                       # exact on the modal grids
    keep = np.ones(6 * nn, bool)
    keep[np.asarray(nfe.spc_dofs, int)] = False
    nm = NodalMass(nodes, M0, K0, rot, keep, Phi, np.asarray(nfe.node_ids, int), rows,
                   "Nastran bulk-deck FE (all grids, CONM2 / RBE included)", False, rigid_indices(case),
                   mass_factor=float(case.extra.get("half_model_mass_factor", 1.0)), fit_residual=res)
    ff = nm.free_free = _is_free_free(nm, int(nfe.spc_dofs.size))
    if res > 1e-6:
        nm.notes.append(f"mode shapes expanded to all grids with a fit residual {res:.2e} (rigid motions + full "
                        "elastic shapes); off-structure grids (CONM2 / RBE reference points) carry this error")
    if np.any(nfe.T.diagonal() != 1) if hasattr(nfe.T, "diagonal") and nfe.T.shape[0] == nfe.T.shape[1] else False:
        pass
    if not ff:
        Lf = np.tile([1.0 / (ms * ls), 1 / (ms * ls), 1 / (ms * ls), 1 / (ms * ls * ls), 1 / (ms * ls * ls),
                      1 / (ms * ls * ls)], nn)

        def solve(F):
            F0 = F if rot is None else rot.T @ F
            u = np.asarray(nfe.static(np.asarray(F0, float) * Lf), float).reshape(-1) * unit
            return u if rot is None else rot @ u
        nm.solver = solve
        nm.solver_note = "Nastran FE static solution (MPC / RBE constraints, SPC set of the deck)"
    else:
        nm.solver_note = ("free-free: inertia relief about the case's rigid modes (W = T Z P; the static part "
                          "T Z K K^+ P F of the MAM reduces to T Z P F)")
    nm.notes.append("constrained DOFs taken from the deck's SPC set in the grids' CD components (CD = basic "
                    "assumed for the zeroing of support loads)")
    if nm.solver is not None:
        nm.notes.append("mam: a rigid element (RBE2 / RBE3 / MPC) that crosses a station cut carries a load the "
                        "elastic forces K u do not see; its constraint forces (I - K S) F are added, so the cut load "
                        "is the force summation of the net nodal loads there (station_ops reports the share)")
    return nm, ""


def nodal_mass_model(case):
    """``(NodalMass | None, reason)`` for ``case`` (cached in ``case.extra["loads_net_mass"]``)."""
    hit = case.extra.get("loads_net_mass")
    if hit is not None:
        return hit
    why = []
    res = None
    fe = getattr(case.modal, "fe", None)
    if fe is not None and hasattr(fe, "M") and getattr(fe, "nodes", None) is not None:
        nm, w = _from_femodel(case, fe, None, "FE model of the modal model")
        res = nm or None
        if w:
            why.append(w)
    if res is None and case.extra.get("fe_model") is not None:
        nm, w = _from_femodel(case, case.extra["fe_model"], case.extra.get("transform"),
                              "FE model (re-oriented to the aero axes / body-axes model)")
        res = nm
        if w:
            why.append(w)
    if res is None and case.extra.get("nastran_fe") is not None:
        try:
            nm, w = _from_nastran(case, case.extra["nastran_fe"])
        except Exception as e:                                           # noqa: BLE001
            nm, w = None, f"nastran FE: {e}"
        res = nm
        if w:
            why.append(w)
    if res is None and case.extra.get("imported_mass") is not None:
        res, w = _from_matrix(case, case.extra["imported_mass"])
        if w:
            why.append(w)
    if res is None:
        why.append("modal-only structure (no nodal mass / FE matrices: e.g. a .f06 / .frd modal import or a "
                    "legacy deck): only the aerodynamic part of the loads can be recovered; give mass_matrix_file")
    out = (res, "; ".join(why))
    case.extra["loads_net_mass"] = out
    return out


# ============================================================================ stations
def full_station(st: MonitorStation) -> MonitorStation:
    return MonitorStation(st.name, st.point, st.normal, COMPONENTS, st.tol, st.surfaces, st.box_mask, st.node_mask)


def station_axes(st: MonitorStation):
    """(e_b, e_t): bending axis (horizontal, perpendicular to the normal) and torsion axis (the normal)."""
    et = np.asarray(st.normal, float) / np.linalg.norm(st.normal)
    eb = np.cross(et, [0.0, 0.0, 1.0])
    if np.linalg.norm(eb) < 1e-9:
        eb = np.array([1.0, 0.0, 0.0])
    return eb / np.linalg.norm(eb), et


def with_derived(st: MonitorStation, y6: np.ndarray) -> np.ndarray:
    """(..., 6) global components -> (..., 8) with Mb, Mt appended."""
    eb, et = station_axes(st)
    M = y6[..., 3:6]
    return np.concatenate([y6, (M @ eb)[..., None], (M @ et)[..., None]], axis=-1)


def axes_text(stations) -> dict:
    out = {}
    for s in stations:
        eb, et = station_axes(s)
        out[s.name] = (f"point {np.round(s.point, 6).tolist()}, normal (torsion axis e_t) {np.round(et, 6).tolist()}, "
                       f"bending axis e_b {np.round(eb, 6).tolist()}")
    return out


@dataclass
class StationOps:
    """Station load operators (rows: Fx..Mz) on the generalized coordinates for one station."""
    T: np.ndarray            # (6, 6Nn) nodal summation
    Ti: np.ndarray           # (6, ns) -T Z M Phi
    Tk: np.ndarray           # (6, ns)  T Z K Phi
    W: np.ndarray | None     # (6, 6Nn) MAM operator, or None
    W_note: str = ""
    constraint_share: float = 0.0   # |T Z (I - K S)| / |T Z|: a norm RATIO (not a share, can exceed 1), rigid elements across the cut


def station_ops(nm: NodalMass, st: MonitorStation, want_mam: bool = True) -> StationOps:
    st6 = full_station(st)
    T = nodal_load_matrix(nm.nodes, st6)
    MPhi = nm.zero(nm.mul_M(nm.Phi))
    KP = nm.mul_K(nm.Phi)
    KPhi = nm.zero(KP)
    if not nm.free_free:
        warn_support_beyond_cut(nm.nodes, KP - KPhi, st)
    if sp.issparse(nm.K0):                    # imported modes give K on the modes only: no spring can be read from it
        springs = ground_spring_forces(nm.nodes, nm.mul_K, nm.Phi, nm.K0.diagonal())
        if springs.any():
            warn_ground_spring_beyond_cut(nm.nodes, springs, KP - KPhi, st)
    Ti, Tk = -T @ MPhi, T @ KPhi
    W, note, share = None, "", 0.0
    if want_mam:
        TZ = nm.zero(T.T).T                                 # T Z (Z symmetric)
        if nm.free_free:
            r = [i for i in nm.rigid if i < nm.Phi.shape[1]]
            if r:
                Pr = nm.Phi[:, r]
                MPr = nm.mul_M(Pr)
                mr = Pr.T @ MPr
                W = TZ - (TZ @ MPr) @ np.linalg.solve(mr, Pr.T)
                note = "inertia relief about the rigid modes " + ", ".join(str(i) for i in r)
            else:
                W = TZ
                note = "free-free FE without rigid-body modes in the case: no inertia relief (W = T Z)"
        elif nm.solver is not None:
            KZT = nm.mul_K(TZ.T)                              # K Z T^T  (6Nn, 6)
            We = np.column_stack([nm.solver(KZT[:, j]) for j in range(KZT.shape[1])]).T      # T Z K S
            Wc = TZ - We                                      # T Z (I - K S): constraint (rigid element) forces
            share = float(np.linalg.norm(Wc) / max(np.linalg.norm(TZ), 1e-300))
            W = We + Wc if share > 1e-4 else We
            note = nm.solver_note
            if share > 1e-4:
                note += (f"; rigid elements / MPC cross the cut of this station: their constraint forces (norm "
                         f"{share:.3g} x that of the nodal force summation, a ratio that can exceed 1) are added to "
                         "the elastic forces K u")
        else:
            note = "no static solution of the FE model: " + nm.solver_note
    return StationOps(T, Ti, Tk, W, note, share)


# ============================================================================ state-space groups
def _nodal_aero_rows(case, nm, W, cp):
    """W (6, 6Nn) applied to the spline-transposed box forces of ``cp`` (N, ...) per unit q."""
    from .nodal_loads import force_transfer
    Gf = force_transfer(case)                                # (6 Ncase, N)
    Wc = W[:, nm.case_dofs()]                                # (6, 6 Ncase)
    B = np.asarray((Gf.T @ Wc.T).T) * case.mesh.area[None, :]  # (6, N)
    return B


def _mam_aero(case, nm, Ws, tab):
    """Aerodynamic rows of the mode-acceleration stations: ``W`` of every station (list of (nr_i, 6 Nn)) applied to
    the spline-transposed box forces (carry-through boxes of a wing-body table left out) and to the zona6 body
    panel forces through the body force transfer.  Returns ``(rows (nk, nr, m), rows_g (nk, nr) | None)``."""
    B = np.vstack([_nodal_aero_rows(case, nm, w, None) for w in Ws])
    zb = getattr(tab, "zona6_bodies", None)
    if zb is not None:
        B = B * ~zb["interior"][None, :]
    rows = np.einsum("rn,knm->krm", B, tab.cp)
    rows_g = None if tab.cpg is None else np.einsum("rn,kn->kr", B, tab.cpg)
    if zb is not None:
        from .loads import _body_pressures
        from .nodal_loads import body_transfer
        Gb, on = body_transfer(case)
        bp = zb["bodies"]
        nb = bp.n
        Wc = np.vstack(Ws)[:, nm.case_dofs()]
        WG = np.asarray((Gb.T @ Wc.T).T).reshape(Wc.shape[0], nb, 3)          # (nr, Nb, 3) per unit panel force
        Bb = -np.einsum("rbk,bk->rb", WG, bp.normal) * bp.area[None, :] * on[None, :]
        cb, cbg = _body_pressures(zb, tab)
        rows = rows + np.einsum("rb,kbm->krm", Bb, cb[:, :, :rows.shape[2]])
        if rows_g is not None and cbg is not None:
            rows_g = rows_g + np.einsum("rb,kb->kr", Bb, cbg)
    return rows, rows_g


def add_pressure_outputs(system, tab, case):
    """Pressure differences on exposed boxes, then attached body surface pressures (Pa)."""
    cp, cg = tab.cp, tab.cpg
    if cp is None:
        raise ValueError("Nodal load sets require box pressure outputs.")
    zb = getattr(tab, "zona6_bodies", None)
    labels = [f"dp:{i}" for i in range(case.mesh.n)]
    if zb is not None:
        from .loads import _body_pressures
        cb, cbg = _body_pressures(zb, tab)
        exposed = ~np.asarray(zb["interior"], bool)
        if cg is not None and cbg is None:
            raise ValueError("Gust load sets require the body gust pressures.")
        if cb.shape[2] < cp.shape[2]:
            raise ValueError("Missing body pressure columns for this response.")
        cp = np.concatenate((cp * exposed[None, :, None], cb[:, :, :cp.shape[2]]), axis=1)
        if cg is not None:
            cg = np.concatenate((cg * exposed[None, :], cbg), axis=1)
        labels.extend(f"body_dp:{i}" for i in range(cb.shape[1]))
    elif _has_bodies(case):
        raise ValueError("Wing-body nodal sets need the coupled body pressure table.")
    system.add_aero_output(labels, tab.k, cp, cg)


def _pressure_indices(case, labels):
    """Locate the exact pressure columns, independent of output group order."""
    lookup = {s:i for i,s in enumerate(labels)}
    names = [f"dp:{i}" for i in range(case.mesh.n)]
    if _has_bodies(case):
        names.extend(f"body_dp:{i}" for i in range(case.extra["zona6_model"].bodies.n))
    if not all(s in lookup for s in names):
        raise ValueError("Missing pressure output for a nodal load set.")
    return [lookup[s] for s in names]


def build_groups(sysm, tab, case, stations, methods, nm, log=print, box_dp=False):
    """Copy of ``sysm`` whose outputs are the net station loads (labels ``<st>.<comp>.<method>``, comp in
    Fx..Mz) of every method in ``methods`` (``aero`` when ``nm`` is None) and, ``box_dp``, the box pressure
    differences ``dp:<i>`` [Pa].  Returns ``(system, methods_used, notes)``."""
    s2 = copy.copy(sysm)
    s2.groups = []
    used, notes = add_groups(s2, tab, case, stations, methods, nm)
    if box_dp:
        add_pressure_outputs(s2, tab, case)
    return s2, used, notes


def add_groups(s2, tab, case, stations, methods, nm):
    """Add the station-load output groups of ``methods`` (labels ``<st>.<comp>.<method>``) to the system
    ``s2`` in place (the maneuver / transient routes keep their other output groups).  Returns
    ``(methods_used, notes)``."""
    from .loads import aero_load_table, pad_columns, with_hinge_inertia
    ns = s2.ns
    st6 = [full_station(s) for s in stations]
    notes = []
    used = []
    if nm is None:
        lab, rows, rows_g = aero_load_table(tab, case.mesh, st6)
        s2.add_aero_output([l + ".aero" for l in lab], tab.k, rows, rows_g)
        used = ["aero"]
    else:
        ops = [station_ops(nm, s, "mam" in methods) for s in stations]
        for m in methods:
            labs = [f"{s.name}.{c}.{m}" for s in stations for c in COMPONENTS]
            if m == "fsm":
                _, rows, rows_g = aero_load_table(tab, case.mesh, st6)
                Ti = with_hinge_inertia(np.vstack([o.Ti for o in ops]), ns, case.mesh, st6, s2.nc)
                s2.add_aero_output(labs, tab.k, rows, rows_g, inertia=Ti)
            elif m == "mdm":
                from .timedomain import OutputGroup
                s2.add_output(OutputGroup(labs, stiffness=pad_columns(np.vstack([o.Tk for o in ops]), ns)))
            elif m == "mam":
                if any(o.W is None for o in ops):
                    notes.append("mam not available: " + "; ".join(o.W_note for o in ops if o.W is None))
                    continue
                try:
                    rows, rows_g = _mam_aero(case, nm, [o.W for o in ops], tab)
                except ValueError as e:
                    notes.append(f"mam not available: {e}")
                    continue
                Wi = with_hinge_inertia(-np.vstack([o.W @ nm.mul_M(nm.Phi) for o in ops]), ns, case.mesh, st6,
                                        s2.nc)
                s2.add_aero_output(labs, tab.k, rows, rows_g, inertia=Wi)
                notes.append("mam operator: " + "; ".join(dict.fromkeys(o.W_note for o in ops)))
            used.append(m)
    return used, notes


def mam_terms(case, nm, stations, tab=None):
    """Mode-acceleration pieces for a route that assembles its own output groups (transient): for the
    stations' own components ``labels`` (``<st>.<comp>``), the aerodynamic rows per unit q ``rows`` (nk, nr, m)
    (None without ``tab``), the inertia matrix ``Wi = -W M Phi`` (nr, ns) and ``Wc = W`` restricted to the
    case nodes (nr, 6 Ncase) for forces applied at nodes (stores, applied loads).  Raises ValueError when
    the operator is not available."""
    ops = [station_ops(nm, s, True) for s in stations]
    bad = [o.W_note for o in ops if o.W is None]
    if bad:
        raise ValueError("; ".join(dict.fromkeys(bad)))
    Ws = [o.W[[COMPONENTS.index(c) for c in s.components]] for o, s in zip(ops, stations)]
    W = np.vstack(Ws)
    from .loads import with_hinge_inertia
    Wi = -(W @ nm.mul_M(nm.Phi))
    if case.mesh is not None:
        Wi = with_hinge_inertia(Wi, np.asarray(case.M).shape[0], case.mesh, stations,
                                len(getattr(case.mesh, "control_inertia", None) or ()))
    out = {"labels": sum((s.labels for s in stations), []), "Wc": W[:, nm.case_dofs()],
           "Wi": Wi, "note": "; ".join(dict.fromkeys(o.W_note for o in ops)),
           "rows": None, "rows_g": None}
    if tab is not None and getattr(tab, "cp", None) is not None:
        out["rows"], out["rows_g"] = _mam_aero(case, nm, Ws, tab)
    return out


def station_series(labels, Y, stations, method):
    """{station: (nt, 8) array Fx..Mz, Mb, Mt} from outputs ``Y`` (nt, nout)."""
    idx = {l: i for i, l in enumerate(labels)}
    out = {}
    for s in stations:
        cols = [idx.get(f"{s.name}.{c}.{method}") for c in COMPONENTS]
        if any(c is None for c in cols):
            continue
        out[s.name] = with_derived(s, np.asarray(Y)[:, cols])
    return out


# ============================================================================ peaks and correlated loads
def peaks_correlated(t, series: dict, comps=ALL_COMPONENTS, method="", extra=None):
    """Records: for each station and component the max and the min with their time and the values of all
    other components of the same station at that time (correlated / phased loads)."""
    rec = []
    for name, Y in series.items():
        for j, c in enumerate(comps):
            if j >= Y.shape[1]:
                continue
            for ext, i in (("max", int(np.argmax(Y[:, j]))), ("min", int(np.argmin(Y[:, j])))):
                r = {"method": method, "station": name, "component": c, "extreme": ext,
                     "t": float(t[i]), "value": float(Y[i, j])}
                r.update({k: float(Y[i, jj]) for jj, k in enumerate(comps) if jj < Y.shape[1]})
                if extra:
                    r.update(extra)
                rec.append(r)
    return rec


def envelope(t, series: dict, comps=ALL_COMPONENTS, method=""):
    """+/- gust envelope of a linear response (the negative gust gives -y)."""
    rec = []
    for name, Y in series.items():
        for j, c in enumerate(comps):
            if j >= Y.shape[1]:
                continue
            imax, imin = int(np.argmax(Y[:, j])), int(np.argmin(Y[:, j]))
            rec.append({"method": method, "station": name, "component": c, "max": float(Y[imax, j]),
                        "t_max": float(t[imax]), "min": float(Y[imin, j]), "t_min": float(t[imin]),
                        "max_both_signs": float(max(Y[imax, j], -Y[imin, j])),
                        "min_both_signs": float(min(Y[imin, j], -Y[imax, j]))})
    return rec


def correlation_stats(omega, Hw, psd):
    """Cross-covariance of outputs with transfer functions ``Hw`` (nw, nout) to unit-sigma turbulence of
    one-sided PSD ``psd`` (nw,): ``C_ij = int Re(H_i conj(H_j)) Phi dw``.  Returns (sigma, rho, N0, C)."""
    from scipy.integrate import trapezoid
    S = np.einsum("wi,wj->wij", Hw, np.conj(Hw)).real * psd[:, None, None]
    C = trapezoid(S, omega, axis=0)
    from .gust import spectral_moments
    _, m2 = spectral_moments(omega, np.abs(Hw)**2 * psd[:,None])
    sig = np.sqrt(np.maximum(np.diag(C), 0.0))
    with np.errstate(divide="ignore", invalid="ignore"):
        rho = C / np.maximum(np.outer(sig, sig), 1e-300)
        N0 = np.sqrt(m2 / np.maximum(sig ** 2, 1e-300)) / (2 * np.pi)
    return sig, np.clip(rho, -1.0, 1.0), N0, C


def ellipse(sa, sb, rho, U=1.0, n=72):
    """Equal-probability ellipse of two jointly Gaussian loads (sigma_a, sigma_b, correlation rho) scaled
    by ``U`` (design U_sigma): ``a = U sa cos th``, ``b = U sb (rho cos th + sqrt(1 - rho^2) sin th)``."""
    th = np.linspace(0.0, 2 * np.pi, n, endpoint=False)
    return th, U * sa * np.cos(th), U * sb * (rho * np.cos(th) + math.sqrt(max(1 - rho * rho, 0.0)) * np.sin(th))


# ============================================================================ common text
EXCLUDED_BODIES = "modal (structural) damping forces; zona6 bodies held fixed (not part of the structure)"
BODIES_TEXT = ("zona6 body panels are included: aerodynamic part from the body Cp (panel force -Cp A n) of the panels "
               "outboard of each station whose body is attached to a grid or fitted to >= 4 structural nodes; mam "
               "takes them to the nodes by the transposed body motion; carry-through wing boxes inside a body are "
               "left out (their load is the body pressure); stations with surfaces / automatic span stations take "
               "wing boxes only; dynamic nodal load sets include the attached body pressures")


def _has_bodies(case):
    return case is not None and getattr(case, "extra", None) is not None and case.extra.get("zona6_model") is not None


def _meta(case, nm, why, stations, methods, notes, kind):
    sym = getattr(getattr(case, "mesh", None), "symmetry", "none")
    m = {"kind_of_loads": kind,
         "methods": list(methods),
         "net": nm is not None,
         "mass_source": nm.source if nm is not None else "none",
         "mass_note": why or "",
         "included": INCLUDED if nm is not None else "aerodynamic box pressure forces only (no nodal mass)",
         "excluded": EXCLUDED if not _has_bodies(case) else EXCLUDED_BODIES,
         "bodies": BODIES_TEXT if _has_bodies(case) else
                   ("not included: station loads integrate the lifting-surface boxes only (body loads, when "
                    "another module adds them, are not in these files)"),
         "axes": ("global aero axes (x downstream, y right, z up), SI (N, N m); moments about the station "
                  "point; Mb / Mt about the station axes e_b = normal x e_z, e_t = normal"),
         "station_axes": axes_text(stations),
         "half_model": (f"symmetry {sym}: loads of the modelled half" if sym != "none" else "full model"),
         "notes": list(notes) + (list(nm.notes) if nm is not None else [])}
    if nm is not None and nm.mass_factor != 1.0:
        m["notes"].append(f"full-span FE with half-model aerodynamics: totals use mass factor {nm.mass_factor:g}")
    return m


def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt


def _envelope_figure(out, name, title, series_by_method, peaks=None, ellipses=None):
    """Bending vs torsion (Mb vs Mt) trajectory per method, extremes marked; optional ellipses."""
    plt = _plt()
    stations = sorted({s for d in series_by_method.values() for s in d} | set(ellipses or {}))
    if not stations:
        return
    fig, axs = plt.subplots(1, len(stations), figsize=(5.2 * len(stations), 4.4), squeeze=False)
    for ax, s in zip(axs[0], stations):
        for m, d in series_by_method.items():
            if s in d:
                Y = d[s]
                ax.plot(Y[:, 6], Y[:, 7], lw=1.1, label=f"{m}")
                for j in (6, 7):
                    for i in (int(np.argmax(Y[:, j])), int(np.argmin(Y[:, j]))):
                        ax.plot(Y[i, 6], Y[i, 7], "o", ms=4, color="k")
        for lab, (a, b) in (ellipses or {}).get(s, {}).items():
            ax.plot(np.r_[a, a[:1]], np.r_[b, b[:1]], lw=1.2, label=lab)
        ax.axhline(0, color="0.6", lw=0.6)
        ax.axvline(0, color="0.6", lw=0.6)
        ax.set_xlabel(f"{s}: bending Mb [N m]")
        ax.set_ylabel(f"{s}: torsion Mt [N m]")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7)
    fig.suptitle(title, fontsize=10)
    out.savefig(fig, name, title)


# ============================================================================ nodal load sets
def _net_nodal(case, nm, dp, etadd):
    """(Nn, 6) net nodal loads (aero axes, SI) of exposed box and body pressures ``dp`` [Pa] and modal
    accelerations ``etadd`` (ns,): ``G_f^T (dp A) - M Phi eta''``, and the two parts."""
    from .nodal_loads import body_transfer, force_transfer
    fa = np.zeros(6 * nm.nn)
    if dp is not None:
        pressure = np.asarray(dp, float)
        n = case.mesh.n
        forces = np.asarray(force_transfer(case) @ (pressure[:n] * case.mesh.area))
        if _has_bodies(case):
            bp = case.extra["zona6_model"].bodies
            if pressure.shape != (n + bp.n,):
                raise ValueError("Missing body pressure ordinates for nodal recovery.")
            transfer, attached = body_transfer(case)
            panel_force = -(pressure[n:] * bp.area * attached)[:, None] * bp.normal
            forces += np.asarray(transfer @ panel_force.ravel())
        fa[nm.case_dofs()] = forces
    fi = -nm.mul_M(nm.Phi[:, :len(etadd)] @ np.asarray(etadd, float))
    return (fa + fi).reshape(-1, 6), fa.reshape(-1, 6), fi.reshape(-1, 6)


def resultant(nodes, F, ref=(0.0, 0.0, 0.0)):
    F = np.asarray(F, float).reshape(-1, 6)
    r = np.asarray(nodes, float) - np.asarray(ref, float)
    return np.r_[F[:, :3].sum(0), (np.cross(r, F[:, :3]) + F[:, 3:]).sum(0)]


def write_load_set(out, case, nm, F, name, comments, sid=1, stream=None):
    """Write net nodal loads ``F`` (Nn, 6) (aero axes, SI) as Nastran FORCE / MOMENT cards or a ccx *CLOAD
    in the structure's axes and units.  Returns the file name."""
    from . import nodal_loads as NL
    fmt = NL.load_format(case)
    Fs = NL.to_structure(case, F)
    if not np.any(Fs[:, 3:]):
        Fs = Fs[:, :3]
    fn = f"{name}.{'bdf' if fmt == 'nastran' else 'inp'}"
    com = list(comments) + [
        "net load = aerodynamic (spline transpose) + inertia (-M Phi eta''), explicit nodal forces: do NOT add a "
        "GRAV / inertia-relief card for this set",
        "structure axes and solver units (inverse of struct_mirror / struct_rotate, length_scale, mass_scale)"]
    dest = str(out.dir / fn) if stream is None else stream
    if fmt == "nastran":
        from .io.nastran_fe import write_force_cards
        write_force_cards(dest, nm.node_ids, Fs, sid=sid, comments=com)
    else:
        from .io.calculix import write_cload
        write_cload(dest, nm.node_ids, Fs, comments=com)
    if stream is not None:
        return fn
    out.file(fn, "text", "Net nodal load set (" + ("Nastran FORCE/MOMENT" if fmt == "nastran" else "ccx *CLOAD") + ")")
    return fn


def _set_record(case, nm, st, comp, ext, t, F, Fa, Fi, value, ref):
    T = nodal_load_matrix(nm.nodes, full_station(st))
    from_nodes = with_derived(st, T @ nm.zero(F.reshape(-1)))
    R = resultant(nm.nodes, F, ref)
    Ra = resultant(nm.nodes, Fa, ref)
    scale_f = max(float(np.linalg.norm(Ra[:3])), 1e-30)
    return {"station": st.name, "component": comp, "extreme": ext, "t": float(t), "value_history": float(value),
            "value_from_nodal_set": float(from_nodes[ALL_COMPONENTS.index(comp)]),
            "sum_Fx": float(R[0]), "sum_Fy": float(R[1]), "sum_Fz": float(R[2]),
            "sum_Mx": float(R[3]), "sum_My": float(R[4]), "sum_Mz": float(R[5]),
            "aero_Fz": float(Ra[2]), "inertia_Fz": float(resultant(nm.nodes, Fi, ref)[2]),
            "sum_force_over_aero": float(np.linalg.norm(R[:3]) / scale_f)}


# ============================================================================ discrete gust
def methods_from(v) -> list:
    m = str(v.get("loads_method", "fsm")).strip().lower()
    return list(METHODS) if m == "all" else [x.strip() for x in m.replace(",", " ").split() if x.strip()]


def _profile_of(profile):
    """The gust profile whose title the files carry: the one given, else the one the gust run is using, else 1-cos."""
    from . import gust as G
    from .gust_shapes import GustProfile
    return profile if profile is not None else (G.ACTIVE_PROFILE if G.ACTIVE_PROFILE is not None
                                                else GustProfile("1-cos"))


def gust_net_loads(out, v, case, sysm, tab, stations, V, rho, H, Uds, profile=None, suffix="", respond=None,
                   t_end=None, initial=None, direct=None):
    """Discrete gust (critical gradient ``H``, ``Uds``; ``profile`` a :class:`~flaap.gust_shapes.GustProfile`,
    default the active one, else 1-cos): station load histories of every method, peaks with time and correlated
    loads, the +/- envelope, a bending / torsion figure and (``critical_load_sets``) net nodal load sets at the
    critical time points.  The figure / table titles name the profile (``GustProfile.title``).  ``respond``: function
    that makes the marched model of the system with the output groups (nonlinear elements: summation of forces only,
    the other methods take the elements as linear springs); ``t_end`` its record.  ``direct``: the
    :class:`flaap.gust.DirectGust` of the run (``gust_method direct``).  ``initial``: the trimmed flight before
    the gust (:class:`flaap.launcher.initial_trim.InitialTrim`): also the total loads, for a linear model of both signs."""
    from . import gust as G
    prof = _profile_of(profile)
    if not stations:
        out.log("loads_output: no stationN given - loads_gust.txt not written")
        return None
    nm, why = nodal_mass_model(case)
    methods = methods_from(v)
    sets = bool(v.get("critical_load_sets", False)) and nm is not None
    if respond is not None:
        methods = [m for m in methods if m not in ("mdm", "mam")] or ["fsm"]
    s2, used, notes = build_groups(sysm, tab, case, stations, methods, nm, out.log, box_dp=sets)
    if respond is not None:
        notes.append("summation of forces only: the other methods take the nonlinear elements as linear springs")
    ss2 = respond(s2) if respond is not None else s2.state_space(V, rho) if direct is None else direct.of(s2)
    r = G.discrete_gust(ss2, V, H, Uds, t_end=t_end, shape=prof if prof.shape != "1-cos" else None)
    _report_source(out, nm, why)
    for n in notes:
        out.log("  loads: " + n)
    by_m = {m: station_series(r.labels, r.y, stations, m) for m in used}
    series = {"wg [m/s]": r.wg}
    for m, d in by_m.items():
        for s, Y in d.items():
            for j, c in enumerate(ALL_COMPONENTS):
                series[f"{s}.{c}.{m}"] = Y[:, j]
    from .launcher.runner import write_timehist
    write_timehist(out, "loads_gust"+suffix, r.t, series,
                   f"Net station loads, {prof.title(H, Uds)}",
                   {"H": H, "Uds": Uds, "V": V, "methods": used, "net": nm is not None,
                    "incremental": "increment to the 1 g level-flight loads"},
                   {k: ("N" if ".F" in k else "N m") for k in series if "." in k})
    peaks, env = [], []
    for m, d in by_m.items():
        peaks += peaks_correlated(r.t, d, method=m)
        env += envelope(r.t, d, method=m)
    cmp_rec = _method_comparison(by_m)
    agree = method_report(out, v, f"discrete gust H = {H:g} m", case, nm, stations, by_m, notes, cmp_rec)
    data = {"case": f"discrete {prof.label}", "H": float(H), "Uds": float(Uds), "V": float(V), "rho": float(rho),
            "incremental": "increment to the 1 g level-flight loads (add the 1 g trim loads for totals)",
            "meta": _meta(case, nm, why, stations, used, notes, "net (aero + inertia)" if nm else "aero only"),
            "peaks": peaks, "envelope": env}
    if cmp_rec:
        data["method_comparison"] = cmp_rec
    if agree:
        data["meta"]["method_agreement"] = agree
    prim = used[0]
    if sets:
        complete = v.get("loads_all_sets", False)
        data["critical_sets"] = []
        for method in (used if complete else [prim]):
            data["critical_sets"].extend(_response_sets(
                out, case, nm, r, stations, by_m[method], method,
                f"{prof.title(H, Uds)}, V = {V:g} m/s; increment to the 1 g flight loads",
                suffix=("_" + method if complete else "") + suffix,
                components=ALL_COMPONENTS if complete else SET_COMPONENTS))
    _save_history(out, "loads_gust"+suffix, r.t, by_m, stations)
    if v.get("loads_hull_sets"):
        if not sets:
            raise ValueError("loads_hull_sets requires a nodal mass model and critical_load_sets")
        info = out.load_histories["loads_gust"+suffix+".txt"]
        info["hull_archive"], info["hull_decks"] = _hull_sets(
            out, case, nm, r, by_m, V, f"{prof.title(H, Uds)}, increment to 1 g", suffix)
    out.data("loads_gust"+suffix, data, "loads", "Net station loads of the discrete gust (peaks, correlated loads)")
    if initial is not None:
        from .launcher.initial_trim import write_total
        write_total(out, "gust"+suffix, r.t, by_m, initial, prof.title(H, Uds), both_signs=respond is None)
    if suffix:
        return data
    _envelope_figure(out, "loads_gust_envelope.png",
                     f"Bending vs torsion, {prof.title(H, Uds)} (dots: extremes)", by_m)
    summ = {}
    for rec in env:
        if rec["method"] == prim and rec["component"] in ("Fz", "Mb", "Mt"):
            summ[f"{rec['station']}_{rec['component']}"] = {"max": _n(rec["max"]), "t_max": _n(rec["t_max"]),
                                                            "min": _n(rec["min"]), "t_min": _n(rec["t_min"])}
    out.summary["loads_net"] = {"file": "loads_gust.txt", "method": prim, "net": nm is not None,
                                "mass_source": nm.source if nm else "none", "peaks": summ}
    if agree:
        out.summary["loads_net"]["method_agreement"] = agree
    out.log(f"loads_gust.txt: {len(peaks)} peak records ({', '.join(used)}), mass source: "
            f"{nm.source if nm else 'none (aerodynamic part only)'}")
    return data


def _n(x):
    x = float(x)
    return x if math.isfinite(x) else None


def _report_source(out, nm, why):
    if nm is None:
        out.log("loads: NOT net - " + why)
    else:
        out.log(f"loads: net (aero + inertia) from {nm.source}: {nm.nn} nodes, "
                f"{'free-free' if nm.free_free else 'restrained'}; {nm.solver_note}")
        for n in nm.notes:
            out.log("  loads note: " + n)


def _method_comparison(by_m):
    if len(by_m) < 2:
        return []
    rec = []
    ms = list(by_m)
    for s in by_m[ms[0]]:
        for j, c in enumerate(ALL_COMPONENTS):
            if c not in ("Fz", "Mx", "My", "Mb", "Mt"):
                continue
            if any(s in by_m[m] and not np.all(np.isfinite(by_m[m][s][:, j])) for m in ms):
                continue                                  # component not output by the route
            row = {"station": s, "component": c}
            for m in ms:
                if s in by_m[m]:
                    y = by_m[m][s][:, j]
                    row[f"peak_{m}"] = float(y[np.argmax(np.abs(y))])
            rec.append(row)
    return rec


METHOD_RATIO_WARN = 1.5     # peak ratio between two methods (either way) above which a warning is written
METHOD_NAMES = {"fsm": "force summation", "mdm": "mode displacement", "mam": "mode acceleration",
                "aero": "aerodynamic part only"}
METHOD_ADVICE = ("For design loads use force summation (or mode acceleration where it is available): "
                 "mode displacement converges slowly with the number of modes and gives too small shear and "
                 "torsion with few modes, and it only carries what the structural model carries.")


def surfaces_without_structure(case, nm, st) -> list:
    """Names of the lifting surfaces whose boxes lie in the free body of station ``st`` while the structural
    model has no node near them (a tail on a wing-only beam model): force summation counts their aerodynamic
    load, mode displacement and mode acceleration cannot carry it."""
    mesh = getattr(case, "mesh", None)
    if mesh is None or nm is None or not hasattr(mesh, "surfaces") or not hasattr(mesh, "force_point"):
        return []
    on = np.asarray(st.outboard(mesh.center), bool)
    if st.box_mask is not None and len(st.box_mask) == len(on):
        on = on & np.asarray(st.box_mask, bool)
    nodes = np.asarray(nm.nodes, float)
    non = np.asarray(st.outboard(nodes), bool)
    if st.node_mask is not None and len(st.node_mask) == len(non):
        non = non & np.asarray(st.node_mask, bool)
    nodes = nodes[non]
    sid = np.asarray(mesh.surface_id)
    fp = np.asarray(mesh.force_point, float)
    bad = []
    for i, sf in enumerate(mesh.surfaces):
        name = sf.name or f"surface{i + 1}"
        if st.surfaces and not any(name.startswith(p) for p in st.surfaces):
            continue
        b = on & (sid == i)
        if not b.any():
            continue
        lo, hi = fp[b].min(0), fp[b].max(0)
        pad = np.array([max(hi[0] - lo[0], 0.1), 0.1 * (hi[1] - lo[1]) + 0.05, max(hi[0] - lo[0], 0.1)])
        near = len(nodes) and np.any(np.all((nodes >= lo - pad) & (nodes <= hi + pad), axis=1))
        if not near:
            bad.append(name)
    return bad


SPLINE_SHARE_MIN = 0.02     # share of the box force on nodes across the cut above which it is reported


def spline_across_cut(case, st) -> dict | None:
    """Structural nodes on the inner side of the cut of ``st`` that take force of the boxes outboard of it (a wing
    spline that also uses fuselage grids): force summation counts that force, mode displacement and mode acceleration
    do not.  Measured with a uniform pressure: ``{"nodes": ids, "share": sum |F node| / sum |F box|}``, ``None`` below
    ``SPLINE_SHARE_MIN`` or when the force transfer of the spline is not at hand (large models without it)."""
    from .loads import station_boxes
    from .nodal_loads import force_transfer
    mesh, nodes = getattr(case, "mesh", None), getattr(case.modal, "nodes", None)
    if mesh is None or nodes is None or getattr(st, "is_monitor", False):
        return None
    nodes = np.asarray(nodes, float)
    G = case.extra.get("force_transfer")
    if G is None:
        if 6 * len(nodes) > 1536 or case.extra.get("spline_plan") is None:
            return None
        try:
            G = force_transfer(case)
        except ValueError:                                  # a spline without nodal loads (its plane check)
            return None
    on = np.asarray(station_boxes(mesh, st), bool)
    non = np.asarray(st.outboard(nodes), bool)
    if st.node_mask is not None and len(st.node_mask) == len(non):
        non = non & np.asarray(st.node_mask, bool)
    F = np.asarray(G @ (np.asarray(mesh.area, float) * on)).reshape(-1, 6)[:, :3]
    size = np.linalg.norm(F, axis=1) * ~non
    total = float(np.asarray(mesh.area, float)[on].sum())
    if total <= 0.0 or size.sum() < SPLINE_SHARE_MIN * total:
        return None
    ids = getattr(case.modal, "node_ids", None)
    k = [j for j in np.argsort(-size, kind="stable") if size[j] > 0.1 * size.max()][:6]
    return {"nodes": sorted(int(ids[j]) if ids is not None else int(j) + 1 for j in k), "share": float(size.sum() / total)}


def method_report(out, v, name, case, nm, stations, by_m, notes, cmp_rec) -> dict:
    """What the user must know before trusting one method's number: the methods asked for and not available
    (a ``warnings`` entry each), the peak ratio of every method against force summation per station for
    Fz / Mb / Mt, surfaces in a station's free body that the structural model does not carry, one sentence which
    method to use for design and a ``warnings`` entry when two methods differ by more than ``METHOD_RATIO_WARN``.
    Returned dict goes into the result file (meta) and results.txt (summary.loads_net.<name>)."""
    from . import notices
    rep = {}
    if nm is None:
        return rep
    requested = methods_from(v)
    missing = {}
    for m in requested:
        if m in by_m:
            continue
        why = next((n.split(": ", 1)[1] for n in notes if n.startswith(f"{m} not available")), "not available")
        missing[m] = why
    if missing:
        rep["methods_requested"] = list(requested)
        rep["methods_unavailable"] = missing
        for m, why in missing.items():
            notices.warn(f"Net loads ({name}): {METHOD_NAMES.get(m, m)} was asked for and is not available, so no "
                         f"{METHOD_NAMES.get(m, m)} loads are in the result ({why}).")
    ratios, worst = {}, None
    if "fsm" in by_m and len(by_m) > 1:
        ref = {}
        for r in cmp_rec:
            if r["component"] in ("Fz", "Mb", "Mt") and "peak_fsm" in r:
                ref[r["component"]] = max(ref.get(r["component"], 0.0), abs(r["peak_fsm"]))
        for r in cmp_rec:
            c = r["component"]
            if c not in ("Fz", "Mb", "Mt") or "peak_fsm" not in r:
                continue
            f = r["peak_fsm"]
            if abs(f) < max(1e-6 * ref.get(c, 0.0), 1e-9):
                continue
            for m in by_m:
                if m in ("fsm", "aero") or f"peak_{m}" not in r:
                    continue
                q = r[f"peak_{m}"] / f
                ratios.setdefault(r["station"], {}).setdefault(c, {})[f"{m}_over_fsm"] = float(q)
                fac = max(abs(q), 1.0 / max(abs(q), 1e-300))
                if worst is None or fac > worst["factor"]:
                    worst = {"station": r["station"], "component": c, "method": m, "ratio": float(q),
                             "factor": float(fac)}
    if ratios:
        rep["method_ratio"] = ratios
        rep["method_ratio_warn_factor"] = METHOD_RATIO_WARN
        rep["method_advice"] = METHOD_ADVICE
    nostruct = {}
    for st in stations:
        bad = surfaces_without_structure(case, nm, st)
        if bad:
            nostruct[st.name] = bad
    if nostruct:
        rep["surfaces_without_structure"] = nostruct
    across = {}
    if ratios:
        for st in stations:
            a = spline_across_cut(case, st)
            if a:
                across[st.name] = a
                out.log(f"  station {st.name}: the spline puts part of the air load outboard of the cut on node(s) "
                        f"{', '.join(map(str, a['nodes']))} on the other side of it ({100 * a['share']:.0f} % of the box "
                        "force at a uniform pressure): force summation counts it, mode displacement / acceleration do not")
    if across:
        rep["spline_across_cut"] = across
    if worst is not None:
        rep["method_ratio_worst"] = worst
        if worst["factor"] > METHOD_RATIO_WARN:
            mn = METHOD_NAMES.get(worst["method"], worst["method"])
            cause = ""
            if worst["station"] in nostruct:
                cause = (" The free body of this station includes the aerodynamic load of "
                         + ", ".join(nostruct[worst["station"]]) + ", which the structural model does not carry "
                         "(no structural node near it): force summation counts that load, " + mn + " cannot. "
                         "Restrict the station to the surfaces the structure carries to compare like with like.")
            elif worst["station"] in across:
                a = across[worst["station"]]
                cause = (f" The spline puts part of the air load outboard of the cut on node(s) "
                         f"{', '.join(map(str, a['nodes']))} on the other side of it: force summation counts it, {mn} "
                         "does not.")
            else:
                cause = (" With few modes mode displacement is known to underestimate shear and torsion; "
                         "more modes or force summation give the design value.")
            notices.warn(f"Net loads ({name}): at station {worst['station']} the peak {worst['component']} by {mn} "
                         f"is {worst['ratio']:.3g} times that by force summation (limit for a warning: a factor "
                         f"{METHOD_RATIO_WARN:g} either way).{cause} {METHOD_ADVICE}")
    return rep


def _hull_sets(out, case, nm, r, by_m, V, description, suffix):
    """Any vertex of a union hull must be a vertex of at least one local hull."""
    from .load_database import _vertices
    from .load_cases import digest
    dp = _pressure_indices(case, r.labels)
    ea = [r.labels.index("etadd:" + n) for n in list(case.names)[:nm.Phi.shape[1]]]
    if len(ea) != nm.Phi.shape[1]:
        raise ValueError("hull decks require box pressures and modal accelerations")
    indices = set()
    for table in by_m.values():
        for y in table.values():
            if not np.isfinite(y[:, 6:8]).all():
                raise ValueError("nonfinite bending or torsion in load history")
            indices.update(_vertices(list(zip(y[:, 6].tolist(), y[:, 7].tolist()))))
    import io
    import hashlib
    import zipfile
    decks = []
    archive = f"loads_hull{suffix}.zip"
    with zipfile.ZipFile(out.dir/archive, "w", zipfile.ZIP_DEFLATED) as z:
        for i in sorted(indices):
            net, _, _ = _net_nodal(case, nm, r.y[i, dp], r.y[i, ea])
            stream = io.StringIO()
            filename = write_load_set(out, case, nm, net, f"loads_set_hull{suffix}_{i:07d}", [
                f"FLAAP Mb/Mt hull sample {i}, t = {r.t[i]:.16g} s, V = {V:g} m/s",
                f"{description}, external aero + inertia at this time"], stream=stream)
            content = stream.getvalue().encode("utf8")
            z.writestr(filename, content)
            decks.append(dict(sample=i, t=float(r.t[i]), file=filename, sha256=hashlib.sha256(content).hexdigest()))
    out.file(archive, "data", "External net load sets at bending and torsion hull vertices")
    out.log(f"  loads_hull_sets: {len(decks)} unique bending/torsion hull time points")
    return dict(file=archive, sha256=digest(out.dir/archive)), decks


def _response_sets(out, case, nm, r, stations, d, method, description, suffix="", components=SET_COMPONENTS):
    lab = r.labels
    dp_idx = _pressure_indices(case, lab)
    ns = nm.Phi.shape[1]
    ea_idx = [lab.index(f"etadd:{n}") for n in list(case.names)[:ns] if f"etadd:{n}" in lab]
    if len(ea_idx) != ns:
        out.log("  critical_load_sets: box pressures / modal accelerations not available - no load sets")
        return []
    ref = np.zeros(3)
    rec = []
    for st in stations:
        if st.name not in d:
            continue
        Y = d[st.name]
        for comp in components:
            j = ALL_COMPONENTS.index(comp)
            for ext, i in (("max", int(np.argmax(Y[:, j]))), ("min", int(np.argmin(Y[:, j])))):
                F, Fa, Fi = _net_nodal(case, nm, r.y[i, dp_idx], r.y[i, ea_idx])
                name = f"loads_set_{st.name}_{comp}_{ext}{suffix}"
                fn = write_load_set(out, case, nm, F, name, [
                    f"FLAAP net nodal load set: {comp} {ext} at station {st.name} ({method} history), t = {r.t[i]:.5g} s",
                    description])
                rr = _set_record(case, nm, st, comp, ext, r.t[i], F, Fa, Fi, Y[i, j], ref)
                rr["method"] = method
                rr["file"] = fn
                rec.append(rr)
    out.log(f"  critical_load_sets: {len(rec)} net nodal load sets written (loads_set_*)")
    return rec


# ============================================================================ continuous turbulence
def turbulence_net_loads(out, v, case, sysm, tab, stations, V, rho, L, spectrum="von_karman", lines=None):
    """``loads_turbulence.txt``; ``lines``: see :func:`flaap.gust.turbulence_response`."""
    from . import gust as G
    if not stations:
        out.log("loads_output: no stationN given - loads_turbulence.txt not written")
        return None
    nm, why = nodal_mass_model(case)
    methods = methods_from(v)
    sets = bool(v.get("critical_load_sets", False)) and nm is not None
    s2, used, notes = build_groups(sysm, tab, case, stations, methods, nm, out.log, box_dp=sets)
    _report_source(out, nm, why)
    omega, Ht, lab = G.turbulence_response(s2, V, rho, L, tab, lines)
    psd = G.psd_function(spectrum)(omega, V, 1.0, L)                         # von_karman | dryden | table
    Us = out.summary.get("U_sigma")
    Us = float(Us) if Us is not None else 1.0
    stats_rec, corr_rec, ell_rec = [], [], []
    ells = {}
    prim = used[0]
    for m in used:
        for st in stations:
            cols = [lab.index(f"{st.name}.{c}.{m}") for c in COMPONENTS if f"{st.name}.{c}.{m}" in lab]
            if len(cols) != 6:
                continue
            eb, et = station_axes(st)
            Tm = np.zeros((8, 6))
            Tm[:6] = np.eye(6)
            Tm[6, 3:] = eb
            Tm[7, 3:] = et
            Hs = Ht[:, cols] @ Tm.T                                      # (nw, 8)
            sig, rho_m, N0, _ = correlation_stats(omega, Hs, psd)
            for j, c in enumerate(ALL_COMPONENTS):
                stats_rec.append({"method": m, "station": st.name, "component": c, "A_bar": float(sig[j]),
                                  "N0": float(N0[j]), "design": float(Us * sig[j])})
                row = {"method": m, "station": st.name, "component": c, "design_max": float(Us * sig[j])}
                row.update({f"corr_{k}": float(Us * rho_m[j, jj] * sig[jj]) for jj, k in enumerate(ALL_COMPONENTS)})
                row.update({f"rho_{k}": float(rho_m[j, jj]) for jj, k in enumerate(ALL_COMPONENTS)})
                corr_rec.append(row)
            for a, b in (("Mb", "Mt"), ("Fz", "Mb"), ("Fz", "Mt")):
                ia, ib = ALL_COMPONENTS.index(a), ALL_COMPONENTS.index(b)
                th, xa, xb = ellipse(sig[ia], sig[ib], rho_m[ia, ib], Us)
                for t_, x_, y_ in zip(th, xa, xb):
                    ell_rec.append({"method": m, "station": st.name, "pair": f"{a}-{b}", "theta": float(t_),
                                    "a": float(x_), "b": float(y_)})
                if (a, b) == ("Mb", "Mt"):
                    ells.setdefault(st.name, {})[f"{m} ellipse"] = (xa, xb)
    data = {"case": "continuous turbulence (von Karman)" if spectrum == "von_karman" else "continuous turbulence",
            "V": float(V), "rho": float(rho), "L": float(L), "U_sigma": Us,
            "design": "design value = U_sigma A_bar; correlated load of b at the design max of a = rho_ab A_bar_b U_sigma",
            "meta": _meta(case, nm, why, stations, used, notes, "net (aero + inertia)" if nm else "aero only"),
            "stats": stats_rec, "correlated": corr_rec, "ellipse": ell_rec}
    if sets:
        data["critical_sets"] = _turb_sets(out, case, nm, lab, Ht, omega, psd, stations, prim, Us)
    out.data("loads_turbulence", data, "loads", "Net station loads in continuous turbulence (correlated loads)")
    _envelope_figure(out, "loads_turbulence_ellipse.png",
                     f"Equal-probability bending / torsion ellipses, U_sigma = {Us:.3g} m/s", {}, ellipses=ells)
    out.summary["loads_net"] = {"file": "loads_turbulence.txt", "method": prim, "net": nm is not None,
                                "mass_source": nm.source if nm else "none"}
    out.log(f"loads_turbulence.txt: {len(stats_rec)} statistics, {len(ell_rec)} ellipse points ({', '.join(used)})")
    return data


def _turb_sets(out, case, nm, lab, Ht, omega, psd, stations, method, Us):
    """Correlated (equal-probability design) nodal load sets: E[f a] / sigma_a x U_sigma for each nodal
    load f, at the design value +U_sigma sigma_a of each station component a."""
    from scipy.integrate import trapezoid
    dp_idx = _pressure_indices(case, lab)
    ns = nm.Phi.shape[1]
    ea_idx = [lab.index(f"etadd:{n}") for n in list(case.names)[:ns] if f"etadd:{n}" in lab]
    if len(ea_idx) != ns:
        return []
    rec = []
    for st in stations:
        eb, et = station_axes(st)
        cols = [lab.index(f"{st.name}.{c}.{method}") for c in COMPONENTS]
        for comp in SET_COMPONENTS:
            j = ALL_COMPONENTS.index(comp)
            w = np.zeros(6)
            if j < 6:
                w[j] = 1.0
            else:
                w[3:] = eb if comp == "Mb" else et
            Ha = Ht[:, cols] @ w
            sa = math.sqrt(max(float(trapezoid(np.abs(Ha) ** 2 * psd, omega)), 0.0))
            if sa <= 0:
                continue
            cov = lambda idx: trapezoid((Ht[:, idx] * np.conj(Ha)[:, None]).real * psd[:, None], omega, axis=0)  # noqa: E731
            dp, ea = cov(dp_idx) / sa * Us, cov(ea_idx) / sa * Us
            F, Fa, Fi = _net_nodal(case, nm, dp, ea)
            name = f"loads_set_{st.name}_{comp}_max"
            fn = write_load_set(out, case, nm, F, name, [
                f"FLAAP correlated (equal-probability) net nodal load set: {comp} = +U_sigma A_bar at {st.name}",
                f"U_sigma = {Us:.4g} m/s; for the min case use the negative of every load"])
            rr = _set_record(case, nm, st, comp, "max", 0.0, F, Fa, Fi, Us * sa, np.zeros(3))
            rr["file"] = fn
            rec.append(rr)
    out.log(f"  critical_load_sets: {len(rec)} correlated net nodal load sets written (loads_set_*)")
    return rec


# ============================================================================ maneuver / transient
def peak_correlated(out, v, name, t, labels, get, stations, suffix, case=None, note=""):
    """Peaks with time and correlated loads of the routes' own station outputs ``<st>.<comp><suffix>``
    (``get(label)`` -> history).  Components missing from the outputs are left out (Mt needs Mz unless the
    station normal is horizontal)."""
    if not stations:
        return None
    meth = suffix.lstrip(".") or "fsm"
    series = {}
    for st in stations:
        cols = {}
        for c in COMPONENTS:
            l = f"{st.name}.{c}{suffix}"
            if l in labels:
                cols[c] = np.asarray(get(l), float)
        if not cols:
            continue
        Y = _motion_columns(st, t, cols)
        keep = [j for j in range(8) if np.all(np.isfinite(Y[:, j]))]
        series[st.name] = (Y, keep)
    rec, env = [], []
    for s, (Y, keep) in series.items():
        comps = [ALL_COMPONENTS[j] for j in keep]
        Yk = Y[:, keep]
        rec += peaks_correlated(t, {s: Yk}, comps, meth)
        env += envelope(t, {s: Yk}, comps, meth)
    net = meth != "aero"
    if name.startswith("maneuver"):
        free = bool(case is not None and rigid_indices(case))
        note = "; ".join(x for x in (note, "incremental loads: from the initial 1 g trimmed state (add the 1 g trim "
                                     "loads for the total)" if free else "incremental loads: from the undeflected "
                                     "restrained wing") if x)
    meta = {"net": net, "kind_of_loads": "net (aero + inertia)" if net else "aero only (no FE mass in this modal model)",
            "method": meth, "included": INCLUDED if net else "aerodynamic box pressure forces only",
            "excluded": EXCLUDED, "axes": ("global aero axes, SI; moments about the station point; Mb / Mt about "
                                           "e_b = normal x e_z, e_t = normal"),
            "station_axes": axes_text(stations), "note": note}
    if case is not None:
        sym = getattr(case.mesh, "symmetry", "none")
        meta["half_model"] = f"symmetry {sym}: loads of the modelled half" if sym != "none" else "full model"
    data = {"case": name, "meta": meta, "peaks": rec, "envelope": env}
    _save_history(out, f"loads_{name}", t, {meth: {s: y for s, (y, _) in series.items()}}, stations)
    out.data(f"loads_{name}", data, "loads", f"Station load peaks and correlated loads ({name})")
    if all(len(k) == 8 for _, k in series.values()) and series:
        _envelope_figure(out, f"loads_{name}_envelope.png", f"Bending vs torsion ({name})",
                         {meth: {s: Y for s, (Y, _) in series.items()}})
    out.log(f"loads_{name}.txt: {len(rec)} peak records ({meth})")
    return data


def _station_Y(t, labels, get, st, method):
    """(nt, 8) Fx..Mz, Mb, Mt history of station ``st`` from the outputs ``<st>.<comp>.<method>`` (NaN for the
    components the route did not output; Mb needs Mx / My and a horizontal station normal, Mt needs Mz unless
    the station normal is horizontal), or None when the station has no output of this method."""
    have = set(labels)
    cols = {c: np.asarray(get(f"{st.name}.{c}.{method}"), float) for c in COMPONENTS
            if f"{st.name}.{c}.{method}" in have}
    if not cols:
        return None
    return _motion_columns(st, t, cols)


def _motion_columns(st, t, cols):
    """A moment projection is known only if all its nonzero terms are known."""
    Y = np.full((len(t), 8), np.nan)
    for c, values in cols.items():
        Y[:, COMPONENTS.index(c)] = values
    for j, axis in enumerate(station_axes(st), start=6):
        terms = [(c, v) for c, v in zip(("Mx", "My", "Mz"), axis) if abs(v) > 1e-12]
        if all(c in cols for c, _ in terms):
            Y[:, j] = sum(cols[c] * v for c, v in terms)
    return Y


def _save_history(out, stem, t, series, stations):
    """Retain unrounded simultaneous station responses for load combinations."""
    if not any(series.values()) or not hasattr(out, "load_histories"):
        return
    import hashlib
    def mask_id(mask):
        if mask is None:
            return None
        return hashlib.sha256(np.asarray(mask, dtype=np.uint8).tobytes()).hexdigest()

    if len({s.name for s in stations}) != len(stations):
        raise ValueError("duplicate station name in load history")
    cuts = {s.name: dict(point=s.point.tolist(), normal=s.normal.tolist(), tol=s.tol,
                         surfaces=s.surfaces, boxes=mask_id(s.box_mask), nodes=mask_id(s.node_mask))
            for s in stations}
    arrays = {"t": np.asarray(t, dtype=float)}
    entries = []
    for method, table in series.items():
        for station, values in table.items():
            k = f"v{len(entries)}"
            arrays[k] = np.asarray(values, dtype=float)
            entries.append(dict(key=k, method=method, station=station, cut=cuts[station]))
    filename = f"vectors_{stem}.npz"
    np.savez_compressed(out.dir / filename, **arrays)
    out.file(filename, "data", "Simultaneous station loads in SI units, full precision")
    out.load_histories[stem+".txt"] = dict(file=filename, series=entries, components=list(ALL_COMPONENTS))


def net_peaks(out, v, name, t, labels, get, stations, methods, case, nm, why, notes=(), note="",
              timehist=None, response=None, initial=None, nz=None):
    """Maneuver / transient: peaks with time and correlated loads, +/- envelope, method comparison and the
    bending / torsion figure of the station outputs ``<st>.<comp>.<method>`` that :func:`add_groups` put into
    the route's state-space system (``get(label)`` -> history).  ``loads_<name>.txt``.  ``initial``: the trimmed flight
    before it (:class:`flaap.launcher.initial_trim.InitialTrim`): also the total loads; ``nz`` the load-factor increment."""
    by_m = {}
    for m in methods:
        d = {st.name: Y for st in stations if (Y := _station_Y(t, labels, get, st, m)) is not None}
        if d:
            by_m[m] = d
    peaks, env = [], []
    for m, d in by_m.items():
        for sname, Y in d.items():
            keep = [j for j in range(8) if np.all(np.isfinite(Y[:, j]))]
            comps = [ALL_COMPONENTS[j] for j in keep]
            peaks += peaks_correlated(t, {sname: Y[:, keep]}, comps, m)
            env += envelope(t, {sname: Y[:, keep]}, comps, m)
    net = nm is not None
    inc = ("incremental loads: from the initial 1 g trimmed state (add the 1 g trim loads for the total)"
           if (case is not None and name.startswith("maneuver") and rigid_indices(case)) else
           "incremental loads: from the undeflected restrained wing" if name.startswith("maneuver") else
           "incremental loads: from the trimmed steady state" if name.startswith("transient") else "")
    meta = _meta(case, nm, why, stations, list(by_m), list(notes), "net (aero + inertia)" if net else "aero only")
    meta["note"] = "; ".join(x for x in (note, inc) if x)
    if by_m and "aero" not in by_m:
        meta["kind_of_loads"], meta["net"] = "net (aero + inertia)", True
    data = {"case": name, "meta": meta, "peaks": peaks, "envelope": env}
    cmp_rec = _method_comparison(by_m)
    if cmp_rec:
        data["method_comparison"] = cmp_rec
    agree = method_report(out, v, name, case, nm, stations, by_m, notes, cmp_rec)
    if agree:
        meta["method_agreement"] = agree
    _save_history(out, f"loads_{name}", t, by_m, stations)
    if name.startswith("maneuver") and v.get("critical_load_sets"):
        if response is None or nm is None or not by_m:
            raise ValueError("Maneuver load sets need pressure, acceleration and station histories.")
        complete = v.get("loads_all_sets", False)
        speed = float(v["velocity"])
        data["V"] = speed
        data["critical_sets"] = []
        description = f"{name}, V = {speed:g} m/s, {inc}"
        for m in (by_m if complete else [next(iter(by_m))]):
            data["critical_sets"].extend(_response_sets(
                out, case, nm, response, stations, by_m[m], m, description,
                suffix=f"_{name}_{m}", components=ALL_COMPONENTS if complete else SET_COMPONENTS))
        if not data["critical_sets"]:
            raise ValueError("No maneuver load sets could be recovered.")
        if v.get("loads_hull_sets"):
            info = out.load_histories[f"loads_{name}.txt"]
            info["hull_archive"], info["hull_decks"] = _hull_sets(
                out, case, nm, response, by_m, speed, f"{name}, {inc}", f"_{name}")
    out.data(f"loads_{name}", data, "loads", f"Station load peaks and correlated loads ({name})")
    full = {m: {sn: Y for sn, Y in d.items() if np.all(np.isfinite(Y[:, 6:8]))} for m, d in by_m.items()}
    full = {m: d for m, d in full.items() if d}
    if full:
        _envelope_figure(out, f"loads_{name}_envelope.png", f"Bending vs torsion ({name})", full)
    prim = next(iter(by_m), "")
    summ = {}
    for rec in env:
        if rec["method"] == prim and rec["component"] in ("Fz", "Mb", "Mt"):
            summ[f"{rec['station']}_{rec['component']}"] = {"max": _n(rec["max"]), "t_max": _n(rec["t_max"]),
                                                            "min": _n(rec["min"]), "t_min": _n(rec["t_min"])}
    out.summary.setdefault("loads_net", {})[name] = {"file": f"loads_{name}.txt", "method": prim, "net": net,
                                                      "methods": list(by_m), "peaks": summ}
    if note:
        out.summary["loads_net"][name]["note"] = meta["note"]
    if agree:
        out.summary["loads_net"][name]["method_agreement"] = agree
    out.log(f"loads_{name}.txt: {len(peaks)} peak records ({', '.join(by_m)}), mass source: "
            f"{nm.source if nm else 'none (aerodynamic part only)'}")
    if initial is not None:
        from .launcher.initial_trim import write_total
        write_total(out, name, t, by_m, initial, name.replace("_", " "), nz=nz)
    return data


# ============================================================================ static trim
def _surface_boxes(mesh, st):
    """(N,) boxes of the surfaces that station ``st`` names (all boxes when it names none)."""
    if not st.surfaces:
        return np.ones(mesh.n, bool)
    names = [sf.name or "" for sf in mesh.surfaces]
    keep = np.array([any(n.startswith(p) for p in st.surfaces) for n in names], bool)
    return keep[np.asarray(mesh.surface_id)]


def _station_aero(case, nm, st, Fa, cp, q, body_cp=None):
    """Aerodynamic nodal loads (Nn, 6) of the free body of station ``st``: ``Fa``, without the pressure of the
    surfaces that the station leaves out (it names others) and then without that of the bodies ``body_cp``."""
    if not st.surfaces or cp is None:
        return Fa
    from . import nodal_loads as NL
    off = ~_surface_boxes(case.mesh, st)
    if not off.any() and body_cp is None:
        return Fa
    Fa = Fa.copy()
    Fa[nm.case_rows] -= NL.nodal_forces(case, np.where(off, cp, 0.0), q, body_cp)
    return Fa


def _station_notes(case, nm, stations, cp, q) -> list:
    """Plain-words notes on what the free body of a station holds: air load that the spline puts on grids of the
    cut plane itself, and the mass of the surfaces that the station leaves out."""
    if cp is None:
        return []
    from . import nodal_loads as NL
    from .notices import warn
    notes, mesh = [], case.mesh
    cp = NL.exposed_pressure(case, cp)
    for st in stations:
        s6 = full_station(st)
        try:
            box = aero_load_matrix(mesh, s6) @ (cp * q)
        except ValueError:                                   # no surface of that name: reported by the route
            continue
        Fa = np.zeros((nm.nn, 6))
        Fa[nm.case_rows] = NL.nodal_forces(case, np.where(_surface_boxes(mesh, st), cp, 0.0), q)
        grid = nodal_load_matrix(nm.nodes, s6) @ nm.zero(Fa.reshape(-1))
        c = int(np.argmax(np.abs(box[:3])))
        m = 3 + int(np.argmax(np.abs(box[3:])))
        if abs(grid[c] - box[c]) > 0.01 * abs(box[c]) > 0:
            notes.append(f"station {st.name}: the air load of the boxes beyond the cut is {COMPONENTS[c]} "
                         f"{box[c]:.6g} N, that of the grids beyond the cut {grid[c]:.6g} N. The spline puts the rest on "
                         "grids on or before the cut. The loads here are those of the grids: what the structure "
                         "carries through the cut")
        elif abs(grid[m] - box[m]) > 0.01 * abs(box[m]) > 0:
            notes.append(f"station {st.name}: the air load of the boxes beyond the cut gives {COMPONENTS[m]} "
                         f"{box[m]:.6g} N m, that of the grids beyond the cut {grid[m]:.6g} N m. The rest goes straight "
                         "into the supports, a symmetry plane for example. The loads here are those of the grids")
        t = other_surface_mass(case, nm, st)
        if t:
            notes.append(t)
            warn(t + OTHER_MASS_HINT)
    return notes


OTHER_MASS_HINT = ". If the cut does not carry those surfaces, move or turn it so that they lie outside"


def other_surface_mass(case, nm, st) -> str:
    """A sentence when station ``st`` names surfaces while more than 1 % of the mass beyond its cut belongs to other
    surfaces (their inertia is in the net load, their air load is not), else ``""``."""
    if not st.surfaces:
        return ""
    from scipy.spatial import cKDTree
    on = np.asarray(st.outboard(nm.nodes), bool)
    near = _surface_boxes(case.mesh, st)[cKDTree(case.mesh.colloc).query(np.asarray(nm.nodes, float))[1]]
    a = np.zeros(6 * nm.nn)
    a[2::6] = 1.0
    m = nm.mul_M(a)[2::6]
    other, all_ = float(m[on & ~near].sum()), float(m[on].sum())
    if not other > 0.01 * all_ > 0:
        return ""
    return (f"station {st.name}: its air load is that of {', '.join(st.surfaces)} only, its inertia that of "
            f"every grid beyond the cut, {other:.4g} kg of {all_:.4g} kg of them at other surfaces")


def _static_station_table(nm, stations, F, Fa, Fi, eta=None, method_list=("fsm",), Fx=None, aero_of=None):
    rec, F0, Fa0 = [], F, Fa
    for st in stations:
        ops = station_ops(nm, st, "mam" in method_list)
        # the mode-acceleration operator (inertia relief, static solution) needs the balanced loads of the whole model,
        # also the air loads of the surfaces that the station leaves out of its force summation
        if aero_of is not None:
            Fa = aero_of(st)
            F = F0 - Fa0 + Fa
        parts = {"aero": Fa, "inertia": Fi, **({} if Fx is None else {"applied": Fx}), "net": F}
        for p, X in parts.items():
            y = with_derived(st, ops.T @ nm.zero(X.reshape(-1)))
            rec.append(dict({"station": st.name, "part": p, "method": "fsm"},
                            **{c: float(y[j]) for j, c in enumerate(ALL_COMPONENTS)}))
        if "mam" in method_list and ops.W is not None:
            y = with_derived(st, ops.W @ F0.reshape(-1))
            rec.append(dict({"station": st.name, "part": "net", "method": "mam"},
                            **{c: float(y[j]) for j, c in enumerate(ALL_COMPONENTS)}))
        if "mdm" in method_list and eta is not None:
            y = with_derived(st, ops.Tk @ eta[:ops.Tk.shape[1]])
            rec.append(dict({"station": st.name, "part": "elastic", "method": "mdm"},
                            **{c: float(y[j]) for j, c in enumerate(ALL_COMPONENTS)}))
    return rec


def trim_free_nodal(out, case, nm, tr, q, acc, applied=None):
    """``(F, Fa, Fi, Fx)`` (Nn,6) of a free-flying static trim on the FE nodes: net, aerodynamic, inertia and applied
    part (``applied``, on the case nodes; ``None`` without), or ``None`` with a line in the log."""
    from . import nodal_loads as NL
    cp = None if tr.cp is None else np.real(np.asarray(tr.cp)).ravel()
    if cp is None:
        out.log("loads: no trimmed box pressures - net nodal loads not computed")
        return None
    a = np.array([float(acc.get(n, 0.0)) for n in list(case.names)[:nm.Phi.shape[1]]])
    try:
        Fcase = NL.nodal_forces(case, cp, q, getattr(tr, "body_cp", None))
    except ValueError as e:
        out.log(f"loads: net nodal loads not available ({e})")
        return None
    Fa = np.zeros((nm.nn, 6))
    Fa[nm.case_rows] = Fcase
    Fi = -nm.mul_M(nm.Phi @ a).reshape(-1, 6)
    Fx = None
    if applied is not None:
        Fx = np.zeros((nm.nn, 6))
        Fx[nm.case_rows] = applied
    return Fa + Fi + (0.0 if Fx is None else Fx), Fa, Fi, Fx


def trim_free_net(out, v, case, tr, q, acc, stations, ref, applied=None):
    """Free-flying static trim: net nodal loads ``G_f^T (q dCp A) - M Phi a`` with the rigid-body
    accelerations ``acc`` of the trim (gravity in the plunge n_z g); equilibrium residual, station loads,
    nodal load set.  ``applied`` (case nodes, 6): the applied forces of the trim (``applied_forceN``)."""
    nm, why = nodal_mass_model(case)
    _report_source(out, nm, why)
    if nm is None:
        out.summary["loads_net"] = {"net": False, "note": why}
        return None
    parts = trim_free_nodal(out, case, nm, tr, q, acc, applied)
    if parts is None:
        return None
    F, Fa, Fi, Fx = parts
    tr.nodal = (nm, F)
    names = list(case.names)[:nm.Phi.shape[1]]
    eta = np.zeros(len(names))
    for n, x in zip(tr.names, tr.xi):
        if n in names:
            eta[names.index(n)] = float(x)
    eta[[i for i in nm.rigid if i < len(eta)]] = 0.0
    return _static_report(out, v, case, nm, why, stations, F, Fa, Fi, eta, ref, "free-free static trim",
                          {"accelerations": {n: float(acc[n]) for n in acc}}, rigid_eq=True, Fx=Fx,
                          cp=np.real(np.asarray(tr.cp)).ravel(), q=q, body_cp=getattr(tr, "body_cp", None))


def trim_restrained_nodal(nm, Fcase, nz):
    """``(F, Fa, Fi)`` (Nn,6) of the restrained load case: aero + n_z g body force ``-n_z g M e_z``."""
    Fa = np.zeros((nm.nn, 6))
    Fa[nm.case_rows] = np.asarray(Fcase, float)
    a = np.zeros(6 * nm.nn)
    a[2::6] = -float(nz) * G0                            # aero axes, as mul_M
    Fi = nm.mul_M(a).reshape(-1, 6)
    return Fa + Fi, Fa, Fi


def check_lift_mass(nm, v) -> float:
    """Warn when the structure alone is heavier than the mass that the lift carries (``lift_mass`` of trim / loads): the
    net load then points down.  Returns the mass of the structural model [kg]."""
    a = np.zeros(6 * nm.nn)
    a[2::6] = 1.0
    m = float(nm.mul_M(a)[2::6].sum())
    lm = v.get("lift_mass")
    if lm is not None and m > 1.001 * float(lm):
        from .notices import warn
        warn(f"lift_mass {float(lm):g} kg is less than the mass of the structural model ({m:.4g} kg): the inertia load "
             "n_z g m of the structure is larger than the lift, so the net loads and the stresses are those of a structure "
             "bent downwards. lift_mass is the whole mass that this lift carries: the modelled structure and its share of "
             "the rest of the aircraft")
    return m


def trim_restrained_net(out, v, case, Fcase, q, nz, r=None):
    """Restrained static load case (trim / loads): net nodal loads = aero + n_z g body force
    (``-n_z g M e_z``); the sum is the support reaction."""
    nm, why = nodal_mass_model(case)
    _report_source(out, nm, why)
    stations = _stations_of(v)
    if nm is None:
        out.summary["loads_net"] = {"net": False, "note": why}
        return None
    F, Fa, Fi = trim_restrained_nodal(nm, Fcase, nz)
    eta = None
    if r is not None and "xi" in r:
        eta = np.asarray(r["xi"], float)[:nm.Phi.shape[1]]
    return _static_report(out, v, case, nm, why, stations, F, Fa, Fi, eta, np.zeros(3),
                          "restrained static load case", {"nz": float(nz)}, rigid_eq=False,
                          cp=None if r is None or r.get("cp") is None else np.real(np.asarray(r["cp"])).ravel(), q=q,
                          body_cp=None if r is None else r.get("body_cp"))


def _stations_of(v):
    from .launcher.runner import _stations
    return _stations(v)


def _equation_size(nm, *parts):
    """Per rigid mode the largest ``|Phi_r^T F|`` of the load ``parts`` (None: absent); at least 1e-9 of the sum of the
    absolute contributions, so that an equation without any load (a lateral one in symmetric flight) does not divide
    round-off by round-off."""
    P = nm.Phi[:, nm.rigid]
    if not nm.rigid:
        return np.ones(0)
    f = [np.asarray(p, float).reshape(-1) for p in parts if p is not None]
    size = np.max([np.abs(P.T @ x) for x in f], axis=0)
    floor = 1e-9 * np.max([np.abs(P).T @ np.abs(x) for x in f], axis=0)
    return np.maximum(size, floor) + 1e-30


def _static_report(out, v, case, nm, why, stations, F, Fa, Fi, eta, ref, kind, extra, rigid_eq, Fx=None, cp=None,
                   q=0.0, body_cp=None):
    mf = nm.mass_factor
    R = resultant(nm.nodes, Fa, ref) + mf * resultant(nm.nodes, Fi, ref)
    Rx = None if Fx is None else resultant(nm.nodes, Fx, ref)
    if Rx is not None:
        R = R + Rx
    Ra = resultant(nm.nodes, Fa, ref)
    Ri = mf * resultant(nm.nodes, Fi, ref)
    scale = max(float(np.linalg.norm(Ra[:3])), float(np.linalg.norm(Ri[:3])), 1e-30)
    tot = [{"part": p, **{c: float(x[j]) for j, c in enumerate(COMPONENTS)}}
           for p, x in (("aero", Ra), ("inertia", Ri)) + (() if Rx is None else (("applied", Rx),)) + (("net", R),)]
    data = {"case": kind, "reference_point": [float(x) for x in ref], **extra,
            "meta": _meta(case, nm, why, stations, methods_from(v), [
                "stations part net: fsm = T Z (F_aero + F_inertia) of the nodal loads; mam = W (F_aero + F_inertia); "
                "part elastic / mdm = T Z K Phi eta of the route's own deformation with the retained elastic modes "
                + ("(restrained load case: deformation under the aerodynamic load only, the n_z g body force is "
                   "not in the route's elastic solution)" if not rigid_eq else
                   "(free-free trim: the elastic deformation under aero + rigid-body inertia; the rigid-mode "
                   "inertia has no elastic generalized force by mass orthogonality)")]
                + _station_notes(case, nm, stations, cp, q), "net (aero + inertia)"),
            "totals": tot}
    if rigid_eq:
        names = list(case.names)
        Fg = Fa if Fx is None else Fa + Fx
        gen = (nm.Phi[:, nm.rigid].T @ (Fg.reshape(-1) + mf * Fi.reshape(-1))) if nm.rigid else np.zeros(0)
        gscale = _equation_size(nm, Fa, mf * Fi, Fx)
        path = [i for i in nm.rigid if names[i] == "surge"]       # thrust - drag: the drag is a total, not a nodal load
        data["rigid_equations"] = [{"mode": names[i], "generalized_net_force": float(g),
                                    "relative": float(abs(g) / s)} for i, g, s in zip(nm.rigid, gen, gscale)]
        rel = [float(abs(g) / s) for i, g, s in zip(nm.rigid, gen, gscale) if i not in path]
        data["equilibrium_residual"] = max(rel) if rel else None
        data["equilibrium_note"] = ("the trimmed rigid-body equations (rigid_equations) must vanish; the 6 sums "
                                    "in totals.net are zero only for the trimmed directions")
        out.log(f"  net loads equilibrium (trimmed rigid modes): max |Phi_r^T F_net| / |largest part of Phi_r^T F| = "
                f"{data['equilibrium_residual']:.3e}" if rel else "  net loads: no rigid modes to check")
        if path:
            data["equilibrium_note"] += ("; the surge equation (thrust - drag) is not part of equilibrium_residual: the "
                                         "drag is a total and is not in the nodal loads")
            out.log(f"  the nodal loads carry no drag: their x-force sum {R[0]:.6g} N is what the drag of the trim "
                    "balances")
    else:
        data["reaction"] = {c: float(-R[j]) for j, c in enumerate(COMPONENTS)}
        data["equilibrium_note"] = "restrained: the support reaction is minus the net sum (about the origin)"
    out.log(f"  net loads sum about {np.round(ref, 4).tolist()}: F = {np.round(R[:3], 4).tolist()} N, "
            f"M = {np.round(R[3:], 4).tolist()} N m (aero Fz {Ra[2]:.6g}, inertia Fz {Ri[2]:.6g}); relative "
            f"force sum {np.linalg.norm(R[:3]) / scale:.3e}")
    if stations:
        data["stations"] = _static_station_table(nm, stations, F, Fa, Fi, eta, methods_from(v), Fx,
                                                 lambda st: _station_aero(case, nm, st, Fa, cp, q, body_cp))
    files = []
    if v.get("critical_load_sets", True):
        fn = write_load_set(out, case, nm, F, "loads_set_net_static", [
            f"FLAAP net nodal loads, {kind}", ", ".join(f"{k} {x}" for k, x in extra.items())])
        files.append(fn)
    data["load_set_files"] = files
    out.data("loads_trim", data, "loads", f"Net loads of the {kind}")
    out.summary["loads_net"] = {"file": "loads_trim.txt", "net": True, "mass_source": nm.source,
                                "net_sum": [_n(x) for x in R]}
    if files:
        out.summary["loads_net"]["load_set_file"] = files[0]
    net_rows = [r for r in data.get("stations", []) if r["part"] == "net" and r["method"] == "fsm"]
    if net_rows:
        # the station loads of the nodal load set itself (grid loads: the air load after the spline transpose, plus
        # the inertia of the grids beyond the cut): what the structure carries through the cut, the loads of the
        # load set file and of the element stresses. The trim's own station loads (summary.loads) sum the box forces.
        out.summary["loads_net"]["stations"] = {r["station"]: {c: _n(r[c]) for c in ALL_COMPONENTS} for r in net_rows}
        out.summary.setdefault("station_ref", {s.name: [float(x) for x in s.point] for s in stations})
        out.summary["loads_net"]["stations_note"] = (
            "net station loads of the nodal loads (fsm on the grids): air load moved onto the grids by the spline "
            "transpose plus the inertia of the grids beyond the cut, moments about the station point; the loads of "
            "the load set file and of the element stresses" + (
                ". summary.loads sums the box forces beyond the cut instead (with the same grid inertia): the two "
                "differ by the air load that the spline puts on grids on or before the cut"
                if isinstance(out.summary.get("loads"), dict) and out.summary["loads"] else ""))
    if data.get("equilibrium_residual") is not None:            # none: held at a support, or no equation to check
        out.summary["loads_net"]["equilibrium_residual"] = _n(data["equilibrium_residual"])
    return data
