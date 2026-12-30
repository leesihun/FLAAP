"""Aerodynamic loads on the structural nodes (spline transpose) and their export to a CalculiX ``*CLOAD`` card
(Nastran ``FORCE`` / ``MOMENT`` cards for a ``structure nastran`` model).

The aero boxes carry the normal force ``F_b = q dCp_b A_b`` (along the box normal, at the 1/4-chord force
point).  The spline that gives the box displacement from the structural DOFs, ``h_f = G_f u``, also gives the
consistent nodal loads by its transpose (equal virtual work)::

    f = G_f^T (q dCp A)            (6 Nn,)  forces / moments on the structural DOFs

so the generalized forces of every mode are unchanged (``phi^T f = h_f^T q dCp A``, the GAF projection), and a
spline that reproduces rigid motions (IPS / TPS: constant + linear terms; the beam spline) keeps the total force
and moment of the box loads.  ``G_f`` is found from the case's own spline plan (``Case.extra["spline_plan"]``:
global surface spline, one spline per surface, beam spline) by evaluating it on unit DOF vectors, so the nodal
loads always match the spline the analysis used.

Load case (:func:`restrained_load_case`, route ``trim`` / mode ``loads``): a restrained (clamped) wing at dynamic
pressure ``q`` and incidence ``alpha`` (rigid ``alpha`` column, w/U = -alpha) with the elastic deformation
solved statically, ``(K - q Q_ee) eta = q Q_e,alpha alpha + q Q_e,c delta``.  With a lift target (``n_z m g``
of the mass carried by the modelled surfaces) alpha is solved so that the flexible lift equals it.  A jig shape
(``incidenceN`` / ``twistN`` / ``airfoilN``) adds its normalwash as one more column held at 1
(:func:`flaap.trim.jig_mode`), so its rigid pressure and the elastic deformation it causes are in the loads
and in the solved alpha.  The loads
are aerodynamic only: the inertia relief of the structure's own mass (``-n_z g`` per unit mass) is applied in
the structural model, e.g. ccx ``*DLOAD  Eall, GRAV, n_z*9.80665, 0., 0., -1.`` (SI deck, z up;
:func:`grav_card` gives the line in the deck's axes and units).

Headless use for design loops (:class:`NodalLoadAnalyzer`)::

    from flaap.nodal_loads import NodalLoadAnalyzer
    an = NodalLoadAnalyzer.from_config({"structure": "calculix", "structure_file": "wb.frd", "bulk_file": "wb.inp",
                                        "mach": 0.5, "nmodes": 6})
    r = an.load_case(velocity=160.0, altitude=0.0, nz=2.5, lift_mass=1200.0)
    an.write_cload("aero_2p5g.inp", r)                                  # *INCLUDE inside the ccx *STATIC step
    r = an.load_case(modal=read_calculix_modal("wb_s50.frd", deck="wb_s50.inp", nmodes=6), velocity=160.0, ...)
"""
from __future__ import annotations

import math
import time

import numpy as np

from .errors import InputError

G0 = 9.80665


# ------------------------------------------------------------------------- spline transpose
class _Probe:
    """Stand-in modal model whose 'mode shapes' are unit DOF vectors (columns ``j0 .. j0 + nc - 1``)."""

    def __init__(self, nodes, node_ids, j0, nc):
        nn = nodes.shape[0]
        self.nodes = nodes
        self.node_ids = node_ids
        sh = np.zeros((nn * 6, nc))
        sh[j0 + np.arange(nc), np.arange(nc)] = 1.0
        self.shapes = sh.reshape(nn, 6, nc)

    def dof_vectors(self):
        return self.shapes.reshape(-1, self.shapes.shape[2])


def force_transfer(case, chunk: int = 1536, store=None):
    """Sparse ``G_f^T`` (6 Nn, N): box normal force [N] -> structural DOF loads (aero axes) for ``case``'s spline.

    Cached in ``case.extra["force_transfer"]``.  ``store``: spline cache dict to reuse
    (:func:`flaap.structures.spline.spline_cache`)."""
    from scipy import sparse
    from .launcher.builder import elastic_aero_modes
    from .structures.spline import spline_cache
    hit = case.extra.get("force_transfer")
    if hit is not None:
        return hit
    plan = case.extra.get("spline_plan")
    if plan is None or not hasattr(case.modal, "nodes"):
        raise ValueError("nodal loads need a structure splined to the aero mesh (modal-file structure, plate, "
                         "goland, gmsh, ...); this case has no spline (demo / legacy aero)")
    from .launcher.builder import splined_boxes
    _check_spline_planes(case.mesh, plan[0], plan[1], splined_boxes(case.mesh, case.values))
    nodes = np.asarray(case.modal.nodes, float)
    ids = getattr(case.modal, "node_ids", None)
    ndof = 6 * nodes.shape[0]
    store = {} if store is None else store
    blocks = []
    quiet = lambda *_: None  # noqa: E731
    with spline_cache(store):
        for j0 in range(0, ndof, chunk):
            nc = min(chunk, ndof - j0)
            pr = _Probe(nodes, ids, j0, nc)
            hf = elastic_aero_modes(plan, case.mesh, pr, case.values, [f"d{j}" for j in range(nc)],
                                    case.extra, log=quiet).h_f          # (N, nc) = G_f[:, j0:j0+nc]
            hf[np.abs(hf) < 1e-14 * max(1.0, float(np.abs(hf).max(initial=0.0)))] = 0.0
            blocks.append(sparse.csr_matrix(hf.T))
    G = sparse.vstack(blocks).tocsr()
    case.extra["force_transfer"] = G
    return G


def body_transfer(case):
    """``(G_b, on_structure)`` of the zona6 bodies of ``case``: sparse ``G_b`` (6 Ncase, 3 Nb) maps the body panel
    forces [N] (Nb, 3, aero axes) to the structural nodes of ``case.modal`` (the transpose of the body motion,
    :func:`flaap.launcher.builder.body_force_transfer`); ``on_structure`` (Nb,) marks the panels of bodies that are
    attached to a grid or fitted to structural nodes.  ``None`` when the case has no bodies.  Cached in
    ``case.extra["body_force_transfer"]``."""
    zm = case.extra.get("zona6_model")
    if zm is None or getattr(zm, "bodies", None) is None or not hasattr(case.modal, "nodes"):
        return None
    hit = case.extra.get("body_force_transfer")
    if hit is None:
        from .launcher.builder import body_force_transfer
        hit = body_force_transfer(zm.bodies, np.asarray(case.modal.nodes, float))
        case.extra["body_force_transfer"] = hit
    return hit


from .structures.spline3d import PLANE_TOL_DEG, plane_spread  # noqa: E402 - one definition for loads and modes


def _plane_spread(mesh, mask, gam=None) -> float:
    """Largest angle [deg] between the (y, z) part of the box normals in ``mask`` and the plane the plate spline
    projects on (:func:`flaap.structures.spline3d.plane_spread`)."""
    return plane_spread(mesh, mask, gam)


def _check_spline_planes(mesh, how, kind=None, free=None):
    """Refuse nodal loads whose spline cannot keep the total force and moment of the box loads.

    The plate spline gives ``h = n_y u_y + n_z u_z`` from ``u_y, u_z`` interpolated in ONE projected plane
    (median dihedral of its boxes); the beam spline gives ``h = w - (x - x_ea) r_y`` (horizontal boxes).  A
    spline whose boxes do not share that plane (one global spline over a wing and a fin, a beam spline on a
    dihedral wing) loses the out-of-plane lever arms (wing + 90 deg fin, global spline: total force kept, rolling
    moment halved, moment error 0.26 - 0.48; 10 deg dihedral on the Goland beam spline: force error 0.17)."""
    groups = []
    if kind == "volume":                 # 3-D spline: no plane, rigid motions exact (spline3d)
        return
    if how == "beam_surface":
        how = "surface"                  # spline_guard: one line-beam spline per surface, in its own plane
    if how == "beam":
        groups.append(("beam spline", np.ones(mesh.n, bool), 0.0))
    elif how == "global":
        groups.append(("one global plate spline", np.ones(mesh.n, bool), None))
    elif how == "surface" and getattr(mesh, "surface_id", None) is not None:
        sid = np.asarray(mesh.surface_id)
        names = [getattr(s, "name", str(i)) for i, s in enumerate(getattr(mesh, "surfaces", []) or [])]
        for i in np.unique(sid):
            groups.append((f"the spline of surface {names[i] if i < len(names) else i}", sid == i, None))
    for label, m, gam in groups:
        if free is not None:
            m = m & free                 # attachN surfaces move rigidly with a grid (or are at rest): no spline
        if not m.any():
            continue
        spread = _plane_spread(mesh, m, gam)
        if spread > PLANE_TOL_DEG:
            fix = ("the beam spline assumes horizontal boxes (h = w - (x - x_ea) r_y): use a plate spline on "
                   "non-collinear nodes, or model the surface without dihedral" if how == "beam" else
                   "use spline_scope surface (one spline per surface on its own nodes) so that every spline "
                   "lies in its surface's plane")
            raise ValueError(f"nodal loads: {label} covers boxes in different planes (box normals up to "
                             f"{spread:.1f} deg off the spline plane > {PLANE_TOL_DEG:g} deg, e.g. a wing and a fin "
                             "or a dihedral wing on a beam spline); its transpose does not keep the total force and "
                             f"moment of the box loads; {fix}")


def box_forces(mesh, cp, q):
    """Box normal force ``q dCp A`` (N,) and its vector (N, 3) along the box normals."""
    fn = q * np.real(np.asarray(cp, float)).ravel() * mesh.area
    return fn, fn[:, None] * mesh.normal


def exposed_pressure(case, cp):
    """``cp`` (N,) with zero on the carry-through boxes inside a body of the wing-body model: their load is the
    pressure of the body panels, as in the generalized forces."""
    zm = case.extra.get("zona6_model")
    inside = None if zm is None else getattr(zm, "interior", None)
    return cp if inside is None or not np.any(inside) else np.where(np.asarray(inside, bool), 0.0, cp)


def nodal_forces(case, cp, q, body_cp=None):
    """(Nn, 6) loads on the structural nodes (Fx, Fy, Fz, Mx, My, Mz; aero axes, N and N m) of the box
    pressures ``cp`` (N,) at dynamic pressure ``q``, by the spline transpose.  In a wing-body model without the
    carry-through boxes (:func:`exposed_pressure`), and with the loads of the body panels when their pressures
    ``body_cp`` (Nb,) are given (:func:`body_nodal_forces`)."""
    fn, _ = box_forces(case.mesh, exposed_pressure(case, cp), q)
    F = np.asarray(force_transfer(case) @ fn).reshape(-1, 6)
    return F if body_cp is None else F + body_nodal_forces(case, body_cp, q)


def body_nodal_forces(case, body_cp, q):
    """(Nn, 6) loads on the structural nodes of the body panel pressures ``body_cp`` (Nb,), :func:`body_transfer`."""
    bp = case.extra["zona6_model"].bodies
    f = -(q * np.asarray(body_cp, float) * bp.area)[:, None] * bp.normal
    return np.asarray(body_transfer(case)[0] @ f.reshape(-1)).reshape(-1, 6)


def load_check(case, cp, q, F):
    """Total force and moment (about the origin, aero axes) of the box loads and of the nodal loads ``F``."""
    _, fb = box_forces(case.mesh, cp, q)
    r = case.mesh.force_point
    nodes = np.asarray(case.modal.nodes, float)
    box = (fb.sum(0), np.cross(r, fb).sum(0))
    nod = (F[:, :3].sum(0), (np.cross(nodes, F[:, :3]) + F[:, 3:]).sum(0))
    scale_f = max(float(np.linalg.norm(box[0])), 1e-30)
    scale_m = max(float(np.linalg.norm(box[1])), scale_f * float(np.ptp(r, axis=0).max()), 1e-30)
    return {"force_aero": box[0].tolist(), "force_nodes": nod[0].tolist(),
            "moment_aero": box[1].tolist(), "moment_nodes": nod[1].tolist(),
            "force_rel_error": float(np.linalg.norm(nod[0] - box[0]) / scale_f),
            "moment_rel_error": float(np.linalg.norm(nod[1] - box[1]) / scale_m)}


def to_structure(case, F):
    """Nodal loads (Nn, 6) from the aero axes / SI to the structure file's own axes (inverse of
    ``struct_mirror`` / ``struct_rotate``) and solver units (``length_scale``, ``mass_scale``: force unit
    ``mass_scale * length_scale`` N, moment unit ``mass_scale * length_scale**2`` N m)."""
    F = np.asarray(F, float).copy()
    T = case.extra.get("transform")
    if T is not None and not T.identity:
        Q = T.matrix
        F[:, :3] = F[:, :3] @ Q              # Q^T f per row
        F[:, 3:] = T.det * (F[:, 3:] @ Q)
    ls = float(case.values.get("length_scale", 1.0))
    ms = float(case.values.get("mass_scale", 1.0))
    F[:, :3] /= ms * ls
    F[:, 3:] /= ms * ls * ls
    return F


def load_format(case) -> str:
    """Load card format of the structure's solver: ``"nastran"`` (FORCE / MOMENT bulk cards) for ``structure
    nastran`` (.f06 or bulk deck), else ``"ccx"`` (``*CLOAD``)."""
    return "nastran" if str(case.values.get("structure", "")).lower() == "nastran" else "ccx"


def grav_card(case, nz, fmt=None) -> str:
    """Gravity card of the inertia relief at ``n_z`` (acceleration ``n_z g`` downwards in the aero axes, i.e. -z)
    in the structure's axes and solver units (time in s: acceleration unit = length unit / s^2): a ccx ``*DLOAD``
    GRAV line, or (``fmt`` / :func:`load_format` ``"nastran"``) a free-field Nastran ``GRAV`` card (SID to fill
    in; the deck's WTMASS applies as for its own GRAV cards)."""
    a = np.array([0.0, 0.0, -float(nz if nz is not None else 1.0) * G0])
    T = case.extra.get("transform")
    if T is not None and not T.identity:
        a = a @ T.matrix
    a /= float(case.values.get("length_scale", 1.0))
    mag = float(np.linalg.norm(a))
    d = ", ".join(f"{x:.6g}" for x in a / mag + 0.0)
    if (fmt or load_format(case)) == "nastran":
        return f"GRAV, SID, 0, {mag:.6g}, {d}"
    return f"Eall, GRAV, {mag:.6g}, {d}"


def node_ids(case):
    ids = getattr(case.modal, "node_ids", None)
    return np.arange(1, case.modal.nodes.shape[0] + 1) if ids is None else np.asarray(ids, int)


def write_case_cload(path, case, F, comments=(), rel_tol=1e-9, fmt=None, sid=1) -> dict:
    """Write the aero-axes SI nodal loads ``F`` (Nn, 6) of ``case`` in the structure's axes / units: a ccx
    ``*CLOAD`` card, or Nastran ``FORCE`` / ``MOMENT`` cards of load set ``sid`` (``fmt`` default
    :func:`load_format`).  Moments are written only when non-zero (beam splines).  Returns {lines, nodes, path,
    format}."""
    fmt = fmt or load_format(case)
    Fs = to_structure(case, F)
    if not np.any(Fs[:, 3:]):
        Fs = Fs[:, :3]
    if fmt == "nastran":
        from .io.nastran_fe import write_force_cards
        n = write_force_cards(str(path), node_ids(case), Fs, sid=sid, rel_tol=rel_tol, comments=comments)
    else:
        from .io.calculix import write_cload
        n = write_cload(str(path), node_ids(case), Fs, rel_tol=rel_tol, comments=comments)
    loaded = int(np.count_nonzero(np.abs(Fs).max(1) > rel_tol * float(np.abs(Fs).max(initial=0.0))))
    return {"path": str(path), "lines": n, "nodes": loaded, "format": fmt}


# ------------------------------------------------------------------------- restrained load case
def restrained_load_case(K, Q0, cp0, names, mesh, q, *, elastic, alpha_index, fixed=None, alpha_deg=None,
                         lift=None, flexible=True, extra_lift=None):
    """Static load case of a restrained wing from a steady (k = 0) GAF table.

    ``K`` (ns, ns) modal stiffness of the elastic coordinates ``elastic`` (indices into ``names``);
    ``Q0`` / ``cp0``: real GAF matrix (nv, nv) and box dCp per unit variable (N, nv); ``alpha_index``: the rigid
    ``alpha`` column; ``fixed``: {index: value [rad]} of held variables (control deflections).  Give
    ``alpha_deg`` (fixed incidence) or ``lift`` [N] (lift of the modelled surfaces; alpha solved).
    ``flexible=False``: rigid wing (eta = 0).  Returns a dict with xi (nv,), cp (N,), alpha, lift, rigid lift.
    """
    from .trim import divergence
    nv = len(names)
    el = list(elastic)
    fixed = dict(fixed or {})
    w = mesh.normal[:, 2] * mesh.area                         # lift per unit (q dCp)
    Kee = np.asarray(K, float)[np.ix_(el, el)]
    Qee = Q0[np.ix_(el, el)]
    qd = divergence(Kee, Qee) if el else None
    if flexible and qd is not None and q >= qd:
        raise InputError(f"The dynamic pressure {q:.6g} Pa is at or above the divergence pressure {qd:.6g} Pa: the "
                         "clamped wing has no static equilibrium there.", field_name="velocity",
                         hint="Lower the speed or the air density.")

    def state(alpha):
        xi = np.zeros(nv)
        for i, val in fixed.items():
            xi[i] = val
        xi[alpha_index] = alpha
        if flexible and el:
            rest = [i for i in range(nv) if i not in el]
            xi[el] = np.linalg.solve(Kee - q * Qee, q * Q0[np.ix_(el, rest)] @ xi[rest])
        return xi

    def lift_of(xi):                                     # extra_lift (nv,): lift / q not on the boxes (bodies)
        return float(q * w @ (cp0 @ xi)) + (0.0 if extra_lift is None else float(q * np.dot(extra_lift, xi)))

    if (alpha_deg is None) == (lift is None):
        raise ValueError("give either alpha_deg or lift")
    if alpha_deg is not None:
        a = math.radians(float(alpha_deg))
    else:
        x0, x1 = state(0.0), state(1.0)
        L0, L1 = lift_of(x0), lift_of(x1)
        if abs(L1 - L0) <= 1e-12 * max(abs(L0), 1.0):
            raise ValueError("the lift does not depend on alpha (no lifting surface?)")
        a = (float(lift) - L0) / (L1 - L0)
    xi = state(a)
    cp = cp0 @ xi
    xr = np.zeros(nv)
    for i, val in fixed.items():
        xr[i] = val
    xr[alpha_index] = a
    return {"alpha_deg": math.degrees(a), "q": float(q), "xi": xi, "cp": cp, "lift": lift_of(xi),
            "lift_rigid": lift_of(xr), "q_divergence": qd, "names": list(names)}


def lift_target(nz=None, lift_mass=None, lift=None):
    """Lift [N] from ``lift`` or ``nz * G0 * lift_mass``; None when neither is given."""
    if lift is not None:
        return float(lift)
    if lift_mass is not None:
        return float(nz if nz is not None else 1.0) * G0 * float(lift_mass)
    return None


# ------------------------------------------------------------------------- headless analyzer
class NodalLoadAnalyzer:
    """Restrained-wing static load cases -> structural nodal loads -> ccx ``*CLOAD``, for many modal models on
    one structural node set and aero mesh (DLM at k = 0, i.e. the steady vortex lattice).  Reused between
    calls: the spline (and its transpose ``G_f^T``), the LU factors of the steady AIC per Mach.  No files
    except :meth:`write_cload`."""

    def __init__(self, case, log=print):
        from .margin import FlutterMarginAnalyzer
        self._fm = FlutterMarginAnalyzer(case, kvals=[0.0], log=None)
        self.case = case
        self.mesh = case.mesh
        self.log = log or (lambda *_: None)
        t0 = time.perf_counter()
        force_transfer(case, store=self._fm._spline_store)
        self.timing_setup = {"force_transfer": time.perf_counter() - t0}

    @classmethod
    def from_config(cls, config, base=None, log=print, **overrides):
        """From a config file or dict (``base``: folder for relative paths); ``overrides`` replace values."""
        from .launcher.builder import build_case
        from .margin import config_values
        t0 = time.perf_counter()
        v, base = config_values(config, base, {"model": "flutter", "mode": "pk"}, **overrides)
        case = build_case(dict(v, k_list=[0.0]), base, log=lambda *_: None)
        an = cls(case, log=log)
        an.timing_setup["build_case"] = time.perf_counter() - t0
        an.log(f"nodal loads: case built in {an.timing_setup['build_case']:.2f} s ({case.mesh.n} boxes, "
               f"{case.modal.nodes.shape[0]} nodes, G_f^T nnz {force_transfer(case).nnz})")
        return an

    def load_case(self, modal=None, *, velocity, altitude=0.0, density=None, mach=None, nz=None, lift_mass=None,
                  lift=None, alpha_deg=None, flexible=True, nmodes=None, jig=True) -> dict:
        """Static load case of ``modal`` (default: the config's) at ``velocity`` [m/s TAS] and ``altitude`` (or
        ``density``); ``mach`` default the config's.  Lift target ``nz * g * lift_mass`` (or ``lift`` [N]) for
        the modelled surfaces (half the aircraft on a symmetric half model), or a fixed ``alpha_deg``.
        ``jig``: include the jig shape of the surfaces (``incidenceN`` / ``twistN`` / ``airfoilN``; its
        normalwash is a column held at 1, so its elastic increment is solved with the rest); no effect on a flat
        planform.  Returns a dict: alpha_deg, lift, lift_rigid, q, nodal (Nn, 6; aero axes, SI), cp, xi, check,
        timing."""
        from scipy.linalg import lu_solve
        from .aero.gaf import jig_normalwash, rigid_aero_modes
        from .atmosphere import isa, using
        from .launcher.response import rigid_mask
        t = {}
        t0 = time.perf_counter()
        fm = self._fm
        mm = fm._prepare_modal(modal, nmodes)
        modes = fm.aero_modes(mm) + rigid_aero_modes(self.mesh, 0.0, ("alpha",))
        # an antisymmetric half model carries no (symmetric) jig shape (flaap.launcher.trim_routes.jig_w0)
        w0 = jig_normalwash(self.mesh) if jig and self.mesh.symmetry != "antisymmetric" else None
        if w0 is not None:
            from .trim import jig_mode
            modes = modes + jig_mode(w0)
        t["modes"] = time.perf_counter() - t0
        t0 = time.perf_counter()
        M_ = float(self.case.mach if mach is None else mach)
        cp0 = lu_solve(fm._lu_at(M_, 0.0), modes.hx_c.astype(complex)).real          # (N, nv)
        Q0 = (modes.h_f * self.mesh.area[:, None]).T @ cp0
        t["aero"] = time.perf_counter() - t0
        t0 = time.perf_counter()
        with using(getattr(self.case, "extra", {}).get("atmosphere")):
            rho = float(density) if density is not None else float(isa(float(altitude)).density)
        q = 0.5 * rho * float(velocity) ** 2
        ns = mm.M.shape[0]
        names = list(modes.names)

        class _C:                                                          # rigid_mask needs names, M, K
            pass
        c = _C()
        c.names, c.M, c.K = names[:ns], np.asarray(mm.M), np.asarray(mm.K)
        rig = rigid_mask(c)
        if rig.any():
            raise ValueError("the modal model has rigid-body modes: the restrained load case needs a clamped "
                             "structure (use trim / mode static for a free aircraft)")
        tgt = lift_target(nz, lift_mass, lift)
        r = restrained_load_case(np.asarray(mm.K, float), Q0, cp0, names, self.mesh, q, elastic=range(ns),
                                 alpha_index=ns, alpha_deg=alpha_deg, lift=tgt if alpha_deg is None else None,
                                 flexible=flexible, fixed=None if w0 is None else {ns + 1: 1.0})
        t["solve"] = time.perf_counter() - t0
        t0 = time.perf_counter()
        F = nodal_forces(self.case, r["cp"], q)
        r["check"] = load_check(self.case, r["cp"], q, F)
        t["nodal"] = time.perf_counter() - t0
        r.update({"nodal": F, "velocity": float(velocity), "density": rho, "mach": M_, "nz": nz,
                  "lift_target": tgt, "timing": t})
        return r

    def write_cload(self, path, result, rel_tol=1e-9, fmt=None, sid=1) -> dict:
        """Write ``result["nodal"]`` (from :meth:`load_case`) in the structure's axes and solver units: a ccx
        ``*CLOAD`` card, or Nastran ``FORCE`` / ``MOMENT`` cards (load set ``sid``) for a Nastran structure
        (``fmt`` default :func:`load_format`)."""
        r = result
        fmt = fmt or load_format(self.case)
        com = [f"FLAAP aerodynamic nodal loads (spline transpose), restrained wing",
               f"V = {r['velocity']:g} m/s, rho = {r['density']:.5g} kg/m^3, q = {r['q']:.6g} Pa, Mach {r['mach']:g}",
               f"alpha = {r['alpha_deg']:.5f} deg, lift = {r['lift']:.6g} N (rigid at this alpha "
               f"{r['lift_rigid']:.6g} N)" + (f", n_z = {r['nz']:g}" if r.get("nz") is not None else ""),
               "aerodynamic loads only: add the inertia relief in the deck, e.g. "
               + ("" if fmt == "nastran" else "*DLOAD / ") + grav_card(self.case, r.get("nz"), fmt)]
        return write_case_cload(path, self.case, r["nodal"], com, rel_tol, fmt=fmt, sid=sid)
