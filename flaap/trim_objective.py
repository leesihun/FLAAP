"""Terms of the objective of an over-determined trim that are not a deflection or a station load.

With more free variables than equations :meth:`flaap.trim.StaticAeroelastic.trim` minimises an objective.  This module
supplies

* the **drag coefficient** ``C_D = D / (q S_ref)`` of the trimmed aircraft as a quadratic form of the trim variables
  (:func:`drag_form`), in one of two definitions:

  ``induced_drag``
      the induced drag in the Trefftz plane from the spanwise circulation (:func:`flaap.aero.uvlm.trefftz_drag`):
      the physical value of an attached subsonic flow, leading-edge suction included.  Subsonic only.
  ``pressure_drag``
      the streamwise component of the box pressures on the inclined surfaces, ``sum(dCp A slope)``: no leading-edge
      suction, so larger than the induced drag (the drag of a flow that separates at the leading edge, and the lift
      dependent wave drag of a supersonic flow with supersonic leading edges).  ZAERO's ``CDL`` is this number.

* the **element stresses and forces** as linear functions of the trim variables (:func:`element_rows`), under the
  labels ``element<ID>.<result>`` (``element110.sa1``, ``element12.sx_top``) of ``element_stress.txt``.  Each row is
  the static solution of the full finite element model for the nodal loads of one unit variable, so a value formed
  from the rows is the value that :func:`flaap.stress.write_element_stress` prints for the trimmed loads.
"""
from __future__ import annotations

import re

import numpy as np

OBJECTIVES = ("deflection", "induced_drag", "pressure_drag")
PATH_DRAGS = ("none", "pressure", "induced")          # trim_drag: drag in the balance thrust - drag = nx W
ELEMENT_LABEL = re.compile(r"^element(\d+)\.([A-Za-z]\w*)$", re.IGNORECASE)
WORDS = {"induced_drag": "induced drag", "pressure_drag": "pressure drag"}
RATES = ("roll_rate", "pitch_rate", "yaw_rate")            # their normalwash is a velocity, not a surface slope
# results that are not linear in the loads: extremes and invariants
_NONLINEAR = re.compile(r"^(von_mises.*|principal.*|.*_max|.*_min)$")


def is_element_label(label) -> bool:
    return bool(ELEMENT_LABEL.match(str(label)))


def label_problem(label) -> str | None:
    """Why an ``elementID.result`` label cannot be a load of the trim (``None``: the form is right)."""
    m = ELEMENT_LABEL.match(str(label))
    if m is None:
        return None
    if _NONLINEAR.match(m.group(2).lower()):
        return (f"{label}: {m.group(2)} is not proportional to the loads; name a stress component or a force, such as "
                f"element{m.group(1)}.sx_top (shell), .sa1 (bar), .axial_stress (rod or bar)")
    return None


# ------------------------------------------------------------------ drag
def _strips(mesh):
    ix = [i for _, i in mesh.strips()]
    return ix, [(mesh.A[i[0]], mesh.B[i[0]], int(mesh.surface_id[i[0]])) for i in ix]


def trefftz(mesh, cp) -> float:
    """Induced drag / q [m^2] of the box pressures ``cp`` (N,) from the Trefftz plane."""
    from .aero.uvlm import trefftz_drag
    ix, edges = _strips(mesh)
    gam = np.array([float((0.5 * mesh.chord[i] * cp[i]).sum()) for i in ix])
    return trefftz_drag(edges, gam, mesh.symmetry, ground_z=mesh.ground_z)


def surface_slope(case, jig_factor: float = 1.0):
    """``(H, h0)``: nose-up slope of every box against the free stream per unit trim variable (N, nv), and of the jig
    shape (N,).  Rigid incidence, elastic deformation and control deflections incline the pressure force; the
    normalwash of a steady rotation does not."""
    from .aero.gaf import jig_normalwash
    H = -np.real(np.asarray(case.modes.hx_c)).copy()
    names = list(case.modes.names)
    H[:, [i for i, n in enumerate(names) if n in RATES]] = 0.0
    w = jig_normalwash(case.mesh)
    return H, (np.zeros(H.shape[0]) if w is None else -jig_factor * np.real(np.asarray(w, float)).ravel())


def drag_value(case, cp0, cp_jig, kind: str, jig_factor: float = 1.0):
    """``f(x) -> (D / q [m^2], gradient)``: pressure or induced drag of the trim state ``x`` (nv,), jig shape included."""
    mesh = case.mesh
    cp0 = np.real(np.asarray(cp0, float))
    c0 = np.zeros(cp0.shape[0]) if cp_jig is None else np.real(np.asarray(cp_jig, float)).ravel()
    if kind == "pressure_drag":
        H, h0 = surface_slope(case, jig_factor)

        def value(x):
            c, h = cp0 @ x + c0, H @ x + h0
            return float((c * mesh.area) @ h), cp0.T @ (mesh.area * h) + H.T @ (mesh.area * c)
    elif kind == "induced_drag":
        d = np.array([trefftz(mesh, p) for p in cp0.T])

        def value(x):
            c = cp0 @ x + c0
            f = trefftz(mesh, c)                            # quadratic form: f(c + p) - f(c) - f(p) = 2 c' T p
            return f, np.array([trefftz(mesh, c + p) for p in cp0.T]) - f - d
    else:
        raise ValueError(f"unknown drag {kind!r}; use {', '.join(OBJECTIVES[1:])}")
    return value


def drag_form(case, cp0, cp_jig, kind: str, s_ref: float, jig_factor: float = 1.0):
    """``form(E) -> B``: the drag coefficient is ``x' B x`` for the trim state ``E x``.

    ``E`` (nv + 1, n): trim variables (rows, last row = the constant 1 of the jig shape) per reduced unknown.
    ``cp0`` (N, nv) box pressures per unit variable, ``cp_jig`` (N,) of the jig shape or None."""
    mesh = case.mesh
    cp0 = np.real(np.asarray(cp0, float))
    P = np.column_stack([cp0, np.zeros(cp0.shape[0]) if cp_jig is None else np.real(np.asarray(cp_jig)).ravel()])
    if kind == "pressure_drag":
        H, h0 = surface_slope(case, jig_factor)
        G = np.column_stack([H, h0])

        def form(E):
            B = (P @ E).T @ (mesh.area[:, None] * (G @ E)) / s_ref
            return 0.5 * (B + B.T)
    elif kind == "induced_drag":
        def form(E):
            c = P @ E
            n = c.shape[1]
            d = np.array([trefftz(mesh, c[:, i]) for i in range(n)])
            B = np.diag(d)
            for i in range(n):                              # the drag is quadratic: polarisation gives the products
                for j in range(i):
                    B[i, j] = B[j, i] = 0.5 * (trefftz(mesh, c[:, i] + c[:, j]) - d[i] - d[j])
            return B / s_ref
    else:
        raise ValueError(f"unknown drag {kind!r}; use {', '.join(OBJECTIVES[1:])}")
    return form


# ------------------------------------------------------------------ element stresses
def _values(case, nm, F, wanted) -> list:
    """The ``wanted`` [(element id, result, label)] of the static solution under the nodal loads ``F`` (Nn, 6)."""
    from .stress import element_groups, recover, static_displacement
    groups, sections, nodes, unit = element_groups(case)
    ids = {e for e, _, _ in wanted}
    groups = [g for g in groups if ids & {int(e) for e in np.atleast_1d(g["eid"])}]
    u, _ = static_displacement(case, nm, F)
    ls = unit[0]
    res = recover(groups, sections, nodes, u * np.array([1 / ls, 1 / ls, 1 / ls, 1, 1, 1]), unit)
    rec = {}
    for table, rows in res.items():
        if table != "plies":
            for r in rows:
                if r["element"] in ids:
                    rec[r["element"]] = {k.lower(): (k, x) for k, x in r.items()
                                         if not k.startswith("_") and k not in ("element", "bending_included")
                                         and not _NONLINEAR.match(k)}
    out = []
    for e, comp, lab in wanted:
        if e not in rec:
            raise ValueError(f"{lab}: the structure has no element {e} with stresses")
        if comp.lower() not in rec[e]:
            raise ValueError(f"{lab}: element {e} has no result {comp}; it has {', '.join(k for k, _ in rec[e].values())}")
        out.append(float(rec[e][comp.lower()][1]))
    return out


def element_rows(case, labels, cp0, cp_jig=None, applied=(), body_cp0=None, body_jig=None):
    """Element results as linear functions of the trim.

    Returns ``(aero, jig, inertia, forces)``: ``{label: (nv,)}`` per unit variable and unit q; ``{label: value}`` of the
    jig shape per unit q; ``{label: (ns,)}`` per unit acceleration of each structural mode; ``{force name: {label: value}}``
    per unit applied force (``applied`` as from :func:`flaap.launcher.trim_ext.applied_forces`).  ``body_cp0`` (Nb, nv)
    and ``body_jig`` (Nb,): the pressures of the body panels of a wing-body model."""
    from . import nodal_loads as NL
    from .loads_net import nodal_mass_model
    from .stress import element_groups
    wanted = []
    for lab in labels:
        why = label_problem(lab)
        m = ELEMENT_LABEL.match(str(lab))
        if m is None or why:
            raise ValueError(why or f"{lab}: write elementID.result, such as element110.sa1")
        wanted.append((int(m.group(1)), m.group(2), str(lab)))
    nm, why = nodal_mass_model(case)
    if nm is None or not element_groups(case)[0]:
        raise ValueError(f"{wanted[0][2]}: this structure has no finite elements with stresses (it needs a Nastran bulk "
                         f"deck, the plate, or a shell / solid mesh)" + (f"; {why}" if nm is None and why else ""))
    if nm.mass_factor != 1.0:
        raise ValueError(f"{wanted[0][2]}: element stresses are not available for a full-span structure with a half "
                         "aerodynamic model")

    def solve(Fcase=None, F=None):
        if F is None:
            F = np.zeros((nm.nn, 6))
            F[nm.case_rows] = Fcase
        return _values(case, nm, F, wanted) if np.any(F) else [0.0] * len(wanted)

    cp0 = np.real(np.asarray(cp0, float))
    R = np.array([solve(NL.nodal_forces(case, cp0[:, j], 1.0, None if body_cp0 is None else body_cp0[:, j]))
                  for j in range(cp0.shape[1])])
    jig = [0.0] * len(wanted) if cp_jig is None else solve(
        NL.nodal_forces(case, np.real(np.asarray(cp_jig)).ravel(), 1.0, body_jig))
    ns = case.nstruct
    I = np.zeros((ns, len(wanted)))
    for k in range(min(ns, nm.Phi.shape[1])):
        I[k] = solve(F=-nm.mul_M(nm.Phi[:, k]).reshape(-1, 6))
    ext = {}
    for f in applied:
        P = np.zeros((np.asarray(case.modal.nodes).shape[0], 6))
        P[f["node"]] += f["pattern"]
        ext[f["name"]] = dict(zip([w[2] for w in wanted], solve(P)))
    labs = [w[2] for w in wanted]
    return ({lab: R[:, i] for i, lab in enumerate(labs)}, dict(zip(labs, jig)),
            {lab: I[:, i] for i, lab in enumerate(labs)}, ext)


def match_label(name, available):
    """The label of ``available`` that ``name`` means (the config parser writes list values in lower case), or None."""
    if name in available:
        return name
    return {str(x).lower(): x for x in available}.get(str(name).lower())


def induced_drag_note(case) -> str | None:
    """Why the Trefftz-plane drag of this case is not available (None: it is)."""
    if float(case.mach) >= 1.0:
        return "the induced drag in the Trefftz plane is subsonic only (use pressure_drag)"
    if str(case.values.get("aero_method", "")).lower() == "strip":
        return "strip theory has no wake (use pressure_drag)"
    return None


def element_unit(label) -> str:
    """SI unit of an element result by its name (:func:`flaap.stress.recover`)."""
    r = str(label).split(".")[-1].lower()
    if r in ("axial_force", "shear_1", "shear_2", "mx", "my", "mxy"):
        return "N"
    if r == "torque" or r.startswith("moment"):
        return "N m"
    return "N/m" if r in ("nx", "ny", "nxy", "qx", "qy") or "flow" in r else "Pa"


def has_bodies(v: dict) -> bool:
    return any(re.match(r"^body\d+$", str(k)) for k in v)
