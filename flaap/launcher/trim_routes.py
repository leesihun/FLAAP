"""``model trim``: general static trim and stability / control derivatives.

* :func:`trim_general` - ``mode static`` beyond the classic longitudinal 1-g trim: any set of rigid-body
  equations (the rigid modes of the model: plunge -> Fz, pitch -> My, roll -> Mx, yaw -> Mz, lateral -> Fy),
  prescribed variables (``trim_fixed``), load factors / angular accelerations, free variables (``trim_free``)
  and, with more free variables than equations, the minimum of the weighted control deflection, the induced
  drag or the pressure drag (``trim_objective``, :mod:`flaap.trim_objective`), plus weighted loads and element
  results (``trim_load_weights``), inside the ``control_limits`` and ``trim_constraints``
  (:meth:`flaap.trim.StaticAeroelastic.trim`).
* :func:`trim_derivatives` - ``mode derivatives``: rigid, flexible-restrained and flexible-unrestrained
  derivatives of C_L, C_m, C_Y, C_l, C_n with respect to alpha, beta, the rates and every control
  (:meth:`flaap.trim.StaticAeroelastic.derivatives`), neutral point / static margin, optional velocity sweep.

Config-level conventions (flight mechanics; x downstream, y right, z up):

=============  ========  ======================================================================
variable       unit      positive
=============  ========  ======================================================================
alpha          deg       nose up (wind from below)
beta           deg       wind from the right
roll_rate      deg/s     right wing down          (non-dimensional  p b / 2V)
pitch_rate     deg/s     nose up                  (non-dimensional  q c_ref / 2V)
yaw_rate       deg/s     nose right               (non-dimensional  r b / 2V)
controls       deg       trailing edge down (x the gains of a control link); a deck control: about its hinge axis
                         (``control_positive`` of the summary says which way each one goes)
nz, ny         g         lift = n_z W;  aerodynamic side force = n_y W to the right
roll_accel     deg/s^2   right wing down
pitch_accel    deg/s^2   nose up
yaw_accel      deg/s^2   nose right
=============  ========  ======================================================================

Coefficients: C_L lift (= -C_Z), C_Y to the right, C_m nose up / (q S c_ref), C_l right wing down / (q S b),
C_n nose right / (q S b); derivatives per rad and per unit non-dimensional rate.  A rigid-body mode named in
``trim_free`` / ``trim_fixed`` (pitch, roll, yaw [deg]; plunge, lateral [m]) is in the structural sense
(pitch nose up, roll right wing up, yaw nose left).
"""
from __future__ import annotations

import math
import os
import re

import numpy as np

from ..errors import InputError
from .builder import build_case, density, velocity_range
from .trim_ext_spec import link_specs
from .runner import (Output, _keep, _num, _plt, _stations, deflections, gaf_table, jlist, write_aero_mesh, write_cp,
                     write_curves, write_modes)

try:                                   # jig shape (twist / incidence / camber) of the lifting surfaces
    from ..aero.gaf import jig_normalwash
except ImportError:                    # not available: every surface is a flat plate at zero incidence
    jig_normalwash = None

# keys that select the general solver for trim / mode static (see general_static)
GENERAL_KEYS = ("trim_fixed", "ny", "roll_accel", "pitch_accel", "yaw_accel", "control_limits", "trim_weights",
                "trim_load_weights", "aero_deck_trim", "trim_constraints", "trim_other_half", "trim_links",
                "trim_objective", "nx", "trim_drag")
GENERAL_ROWS = ("applied_force", "control_schedule")        # indexed rows that select it too (trim_ext_spec)
# load factors / angular accelerations that trim_free may name as unknowns: key -> (rigid-body mode(s), unit in
# the structural sense per config unit, sign of the config convention relative to the structural one)
FREE_ACCEL = {"nz": (("plunge",), "g", 1.0), "ny": (("lateral", "sway"), "g", 1.0), "nx": (("surge",), "g", -1.0),
              "pitch_accel": (("pitch",), "deg/s^2", 1.0), "roll_accel": (("roll",), "deg/s^2", -1.0),
              "yaw_accel": (("yaw",), "deg/s^2", -1.0)}
UNITS = {"alpha": "deg", "beta": "deg", "roll_rate": "deg/s", "pitch_rate": "deg/s", "yaw_rate": "deg/s",
         "plunge": "m", "lateral": "m", "sway": "m", "surge": "m"}


def _aslist(x) -> list:
    if x is None or (isinstance(x, str) and x.strip().lower() in ("", "none")):
        return []
    return list(x) if isinstance(x, (list, tuple)) else [x]


def _groups(v: dict, key: str, n: int, what: str) -> list:
    """``name, value[, value], name, ...`` -> [(name, float, ...)]."""
    lst = _aslist(v.get(key))
    if len(lst) % n:
        raise ValueError(f"{key} needs {what}")
    out = []
    for i in range(0, len(lst), n):
        try:
            out.append((str(lst[i]),) + tuple(float(x) for x in lst[i + 1:i + n]))
        except (TypeError, ValueError):
            raise ValueError(f"{key} needs {what}; got {lst[i:i + n]}") from None
    return out


def general_static(v: dict) -> bool:
    """True when trim / mode static goes to the general solver: one of ``GENERAL_KEYS`` is given, ``trim_free``
    names something other than one control, or the rigid-body modes are not exactly plunge + pitch.  Otherwise
    the classic longitudinal trim (incidence + one control) runs unchanged."""
    from ..trim import RIGID_EQUATIONS, STATE_VARIABLES
    if any(k in v and _aslist(v[k]) for k in GENERAL_KEYS) or any(k.rstrip("0123456789") in GENERAL_ROWS for k in v) \
            or v.get("element_stress"):
        return True
    free = [str(f) for f in _aslist(v.get("trim_free"))]
    if len(free) > 1 or any(f in STATE_VARIABLES or f in RIGID_EQUATIONS for f in free):
        return True
    if v.get("structure") == "demo_aircraft":
        return False
    axes = {str(a) for a in _aslist(v.get("rigid_body_axes"))}
    return bool(axes) and axes != {"plunge", "pitch"}


def has_jig_keys(v: dict) -> bool:
    """True when the config gives the surfaces a jig shape (``incidenceN`` / ``twistN`` / ``airfoilN``): the
    trim then goes to the general solver, which carries the jig normalwash w0 as a constant term."""
    try:
        from .builder import jig_entries
    except ImportError:                    # surfaces without jig-shape keys
        return False
    ent = jig_entries(v)
    from .measured_spec import has_zero
    return has_zero(v) or any(ent.get(k) for k in ("incidence", "twist", "airfoil"))


def rigid_modes(case) -> list:
    """Names of the rigid-body modes of the case (they supply the trim equations)."""
    if "body_axes" in case.extra:
        return [str(k) for k in case.extra["body_axes"]["kinds"]]
    if case.values.get("structure") == "demo_aircraft":
        return ["plunge", "pitch"]
    return []


def undeclared_free_motion(case):
    """The error of a static-derivative run on a model with a motion without stiffness (about 0 Hz) that
    ``rigid_body_axes`` does not declare; None when there is none."""
    from ..errors import InputError
    from .response import rigid_mask
    if case.modal is None or rigid_modes(case):
        return None
    n = int(np.count_nonzero(rigid_mask(case)))
    if not n:
        return None
    return InputError(f"The model flies freely: {n} of its modes {'has' if n == 1 else 'have'} no stiffness (about "
                      "0 Hz), and the run must know which rigid-body motions they are.", field_name="rigid_body_axes",
                      hint="rigid_body_axes " + ("lateral, roll, yaw" if getattr(case.mesh, "symmetry", "") ==
                                                 "antisymmetric" else "plunge, pitch"))


def reference_lengths(mesh, v: dict, case=None):
    """``S`` (modelled area of the reference wing), ``c_ref``, full span ``b`` and the default ``x_ref``; with
    ``aero_deck`` the AEROS REFS / REFC / REFB and the RCSID origin (the deck's own reference values)."""
    from .vlm_routes import _reference, reference_surface
    S, c_ref, x_ref = _reference(mesh, v)
    yw = mesh.corners[np.isin(mesh.surface_id, reference_surface(mesh))][:, :, 1]
    span = float(np.ptp(yw)) if mesh.symmetry == "none" else 2.0 * float(np.abs(yw).max())
    if case is not None and "aero_deck" in getattr(case, "extra", {}):
        from ..io.nastran_aero import deck_reference
        r = deck_reference(case.extra["aero_deck"], float(v.get("length_scale", 1.0)))
        S, c_ref, span, x_ref = r.get("sref", S), r.get("cref", c_ref), r.get("span", span), r["x_ref"]
    return S, c_ref, span, x_ref


def reference_point(case, v: dict, x_default: float) -> np.ndarray:
    """(x, y, z) the rates turn about and the moments are taken about: the rigid-body reference of the model
    (``rigid_body_ref`` / c.g.; x = 0.65 m of the demo aircraft), else ``x_default``; key ``x_ref`` overrides x."""
    ref = np.array([x_default, 0.0, 0.0])
    if "body_axes" in case.extra:
        ref = np.asarray(case.extra["body_axes"]["ref"], float).copy()
    elif case.values.get("structure") == "demo_aircraft":
        from ..models.demo_aircraft import X_REF
        ref = np.array([X_REF, 0.0, 0.0])
    if "x_ref" in v:
        ref[0] = float(v["x_ref"])
    return ref


def _converter(V: float, c_ref: float, span: float):
    """``fac(name)``: config unit (deg, deg/s, m) -> solver variable (rad, non-dimensional rate, m)."""
    rad = math.pi / 180.0

    def fac(name: str) -> float:
        if name == "pitch_rate":
            return rad * c_ref / (2.0 * V)
        if name in ("roll_rate", "yaw_rate"):
            return rad * span / (2.0 * V)
        return 1.0 if UNITS.get(name) == "m" else rad
    return fac


def _add_trim_parameters(out: Output, case, ref, c_ref: float, span: float) -> list:
    """Append the trim-parameter columns the symmetry allows to the aero modes of the case; returns their names."""
    from ..trim import STATES_BY_SYMMETRY, trim_parameter_modes
    states = list(STATES_BY_SYMMETRY[case.mesh.symmetry])
    ncol = case.modes.h_c.shape[1]
    case.modes = case.modes + trim_parameter_modes(case.mesh, ref, states, c_ref, span)
    if "zona6" in case.extra:                             # bodies (zona6; axis doublets with zona7 / sonic)
        from ..aero.zona6 import BodyModes, pad_body_modes, trim_parameter_body_modes
        z = dict(case.extra["zona6"])
        bm = pad_body_modes(z["body_modes"], ncol)        # control / jig columns before: the body does not move
        tb = trim_parameter_body_modes(z["bodies"], ref, states, c_ref, span)
        z["body_modes"] = BodyModes(np.concatenate([bm.d, tb.d], -1), np.concatenate([bm.dx, tb.dx], -1))
        case.extra["zona6"] = z
        out.log("  bodies: alpha, beta and the rates act on the lifting surfaces and on the bodies "
                f"({z['bodies'].n} panels): body lift, side force and moments enter the trim")
    return states


def _trimmed_body_cp(case, tr):
    """``(model, Cp per body panel)`` of the trimmed state; ``(None, None)`` without bodies."""
    zm = case.extra.get("zona6_model")
    if zm is None or getattr(zm, "body_cp", None) is None:
        return None, None
    names = list(case.modes.names)
    cb = np.zeros(zm.nb)
    for n, x in zip(tr.names, tr.xi):
        if n in names and names.index(n) < zm.body_cp.shape[2]:
            cb += float(x) * np.real(zm.body_cp[0][:, names.index(n)])
    from ..trim import JIG
    if JIG in names and names.index(JIG) < zm.body_cp.shape[2]:
        cb += getattr(tr, "jig_factor", 1.0) * np.real(zm.body_cp[0][:, names.index(JIG)])
    return zm, cb


def _body_trim_loads(out: Output, case, tr, q: float, ref) -> None:
    """Trimmed pressure resultant of the bodies (aerodynamic part; with the
    carry-through boxes inside a body) -> summary ``body_loads`` and the log.  They are in the trim equations through
    the GAFs, and in the station and nodal loads; the span loads cover the lifting surfaces only."""
    zm, cb = _trimmed_body_cp(case, tr)
    if zm is None:
        return
    bp = zm.bodies
    _keep(out, "trim_bodies", (bp, cb, q))
    F = -(q * cb * bp.area)[:, None] * bp.normal
    r = bp.centroid - np.asarray(ref, float)[:3]
    Mo = np.cross(r, F).sum(0)
    half = " (modelled half)" if case.mesh.symmetry != "none" else ""
    res = {"Fx": _num(F[:, 0].sum()), "Fy": _num(F[:, 1].sum()), "Fz": _num(F[:, 2].sum()),
           "Mx": _num(Mo[0]), "My": _num(Mo[1]), "Mz": _num(Mo[2])}
    out.summary["body_loads"] = dict(res, note="trimmed aerodynamic force of the bodies [N, N m] about the "
                                               "reference point" + half + "; not in the span loads")
    out.log("  bodies, trimmed aerodynamic resultant" + half + ": " + ", ".join(
        f"{k} {float(x):.5g}" for k, x in res.items() if x is not None))


JIG_ANTISYMMETRIC_NOTE = (
    "jig shape (twist / incidence / camber, DMI W2GJ) NOT applied: symmetry antisymmetric. The jig of a symmetric "
    "aircraft is symmetric, so in the linear split into symmetric + antisymmetric half models it loads the "
    "symmetric half only (as MSC / NX Nastran SOL 144: an antisymmetric subcase gives REF.COEFF 0 with W2GJ, "
    "validation/43 aerobeam f06)")


def jig_w0(mesh, log=None):
    """Initial normalwash w0 (N,) of the jig shape (twist / incidence / camber, Nastran W2GJ) of the lifting
    surfaces, in the ``alpha``-column convention of ``rigid_aero_modes``; None for a flat jig.

    None as well on an antisymmetric half model (``mesh.symmetry == "antisymmetric"``): the jig shape is a
    symmetric property of the aircraft, so it belongs to the symmetric half model only (Nastran SOL 144 drops
    W2GJ in an antisymmetric subcase).  ``log`` receives a note when a jig shape is dropped for that reason."""
    if jig_normalwash is None or mesh is None:
        return None
    w0 = jig_normalwash(mesh)
    if w0 is None:
        return None
    w0 = np.real(np.asarray(w0, float)).ravel()
    if not np.any(w0):
        return None
    if getattr(mesh, "symmetry", "none") == "antisymmetric":
        if log is not None:
            log("  NOTICE: " + JIG_ANTISYMMETRIC_NOTE)
        return None
    return w0


def jig_dropped(mesh) -> bool:
    """True when the mesh has a jig shape that :func:`jig_w0` drops (antisymmetric half model)."""
    if jig_normalwash is None or mesh is None or getattr(mesh, "symmetry", "none") != "antisymmetric":
        return False
    w0 = jig_normalwash(mesh)
    return w0 is not None and bool(np.any(np.real(np.asarray(w0, float))))


def jig_column(out: Output, case):
    """The normalwash of the constant (``jig``) column: :func:`jig_w0`, or zeros for a flat aircraft whose loads at zero
    incidence are given (``aero_derivativeN variable=zero``); None when there is nothing constant."""
    from .measured_spec import has_zero
    w0 = jig_w0(case.mesh, log=out.log)
    return np.zeros(case.mesh.n) if w0 is None and not jig_dropped(case.mesh) and has_zero(case.values) else w0


def _add_jig(out: Output, case) -> bool:
    """Append the jig-shape normalwash as one aero column (``jig``) when the surfaces have twist / incidence /
    camber, so that every aerodynamic method gives its steady pressure; True when added.  Not on an
    antisymmetric half model (:func:`jig_w0`; the summary then carries ``jig_shape_note``)."""
    from ..trim import jig_mode
    w0 = jig_column(out, case)
    if w0 is None:
        if jig_dropped(case.mesh):
            out.summary["jig_shape_note"] = JIG_ANTISYMMETRIC_NOTE
        return False
    case.modes = case.modes + jig_mode(w0)
    out.log(f"  jig shape (twist / incidence / camber): initial normalwash w0 on {int(np.count_nonzero(w0))} of "
            f"{w0.size} boxes (max |w0| = {float(np.abs(w0).max()):.4g} rad) enters the trim as a constant term")
    return True


def _split_jig(tab, ns: int):
    """``(table without the jig column, w0 terms {'Q', 'cp'} of StaticAeroelastic.jig_terms)``."""
    from ..trim import JIG
    i0 = int(np.argmin(np.abs(tab.k)))
    ij = list(tab.names).index(JIG)
    J = {"Q": np.real(tab.Q[i0][:ns, ij]), "cp": None if tab.cp is None else np.real(tab.cp[i0][:, ij])}
    keep = [i for i in range(len(tab.names)) if i != ij]
    rest = tab.subset(keep)
    zb = getattr(tab, "zona6_bodies", None)
    if zb is not None:
        J["body_cp"] = np.real(zb["cp"][i0][:, ij])
        rest.zona6_bodies = dict(zb, cp=zb["cp"][:, :, keep])
    return rest, J


# ---------------------------------------------------------------------------------------------- general trim
def _rcsid_mapping_notice(out: Output, t: dict) -> None:
    """Record the URDDi / ROLL / PITCH / YAW sign mapping of a TRIM card whose AEROS RCSID is not x forward / y right
    / z down (flaap.io.nastran_aero.trim_equivalents takes them along the RCSID axes, as Nastran does: aerobeam
    diag(-1, 1, -1) -> nz = -URDD3; N2A BWB RCSID = basic, z up -> nz = +URDD3).  Nothing is written for the
    x forward / z down frame of HA144A / aerobeam."""
    msgs = [n for n in t.get("notes", ()) if n.startswith(("AEROS RCSID", "SIDES is taken"))]
    if msgs:
        msg = f"aero_deck_trim {t['trim']}: " + "; ".join(msgs)
        out.log("  NOTE: " + msg)
        out.summary["aero_deck_trim_rcsid_mapping"] = msg


def _deck_card(v: dict, case, V: float) -> dict:
    """TRIM card ``aero_deck_trim`` of the aero deck (flaap.io.nastran_aero.trim_equivalents, rates scaled with V)."""
    from .measured_spec import path_equation
    from ..io.nastran_aero import trim_equivalents
    deck = case.extra.get("aero_deck")
    if deck is None:
        raise ValueError("aero_deck_trim needs aero_deck (the Nastran deck with the TRIM cards)")
    tid = int(v["aero_deck_trim"])
    eq = {t["trim"]: t for t in trim_equivalents(deck, float(v.get("length_scale", 1.0)),
                                                 float(v.get("mass_scale", 1.0)), velocity=V,
                                                 path=path_equation(v))}
    if tid not in eq:
        raise ValueError(f"aero_deck_trim {tid}: the deck has TRIM card(s) {', '.join(map(str, sorted(eq))) or 'none'}")
    return eq[tid]


def _deck_trim(out: Output, v: dict, case, V: float, rho: float) -> dict:
    """``aero_deck_trim N``: the trim keys of TRIM card N of the aero deck (flaap.io.nastran_aero.trim_equivalents,
    rates scaled with the velocity); returns a copy of ``v`` with them."""
    t = _deck_card(v, case, V)
    tid = t["trim"]
    deck = case.extra["aero_deck"]
    clash = [k for k in ("trim_free", "trim_fixed", "ny", "nx", "roll_accel", "pitch_accel", "yaw_accel", "trim_links")
             if k in v and _aslist(v[k])]
    if clash:
        raise ValueError(f"aero_deck_trim {tid} sets the trim variables of the deck's TRIM card: remove "
                         f"{', '.join(clash)} from the config")
    if t["unmapped"]:
        raise ValueError(f"aero_deck_trim {tid}: TRIM variables FLAAP cannot map: {'; '.join(t['unmapped'])}")
    _rcsid_mapping_notice(out, t)
    k = t["keys"]
    w = dict(v)
    free = [x.strip() for x in k.get("trim_free", "").split(",") if x.strip()]
    fixed = [tok for part in k.get("trim_fixed", "").split(",") if part.strip() for tok in part.split()]
    w["trim_free"], w["trim_fixed"] = free, fixed
    if t.get("links"):                                    # ZAERO TRIMLNK / Nastran AELINK: [follower, variable, ratio, ...]
        w["trim_links"] = list(t["links"])
    if t.get("limits") and "control_limits" not in v:     # ZAERO TRIMVAR LOWER / UPPER: [variable, min, max, ...]
        w["control_limits"] = list(t["limits"])
    if k.get("trim_objective") and "trim_objective" not in v:
        w["trim_objective"] = k["trim_objective"]
    # the rest of the deck's objective and constraints has to be written in the config: without it another trim results
    missing = [x for x in t.get("rest", ()) if not any(key in v for key in re.findall(r"trim_\w+|control_limits", x))]
    if missing:
        raise ValueError(f"aero_deck_trim {tid}: this trim has more free variables than equations and the deck's cards "
                         f"for its objective cannot be read completely; give the keys: {'; '.join(missing)}")
    if t.get("camber") is not None:                       # ZAERO THKCAM: factor on the camber of the deck
        w["_jig_factor"] = float(t["camber"])
    if t.get("away"):
        out.summary["trim_card_not_solved"] = ", ".join(t["away"])
    for key in ("nz", "ny", "nx", "roll_accel", "pitch_accel", "yaw_accel"):
        if key in k:
            w[key] = k[key]
    from ..notices import warn
    q = 0.5 * rho * V * V
    # the trim is solved at the case's flight condition: a TRIM card for another one is a run warning (and
    # CFG-TRIM-018 before the run), not only a log line
    if abs(k["q_pa"] - q) > 1e-3 * k["q_pa"]:
        warn(f"TRIM {tid} of the aero deck has q = {k['q_pa']:.6g} Pa, but the case's velocity {V:g} m/s and density "
             f"{rho:.5g} kg/m^3 give q = {q:.6g} Pa: the trim is solved at the case's q")
    if abs(k["mach"] - float(case.mach)) > 1e-6:
        warn(f"TRIM {tid} of the aero deck has Mach {k['mach']:g}; the trim is solved at the case's Mach number "
             f"{case.mach:g}")
    out.summary["trim_card"] = f"TRIM {tid} of {os.path.basename(str(getattr(deck, 'path', '')))}".strip()
    out.log(f"  aero_deck_trim {tid}: trim_free {', '.join(free) or '-'}; trim_fixed {', '.join(fixed) or '-'}"
            + "".join(f"; {key} {k[key]:.6g}" for key in ("nz", "ny", "nx", "roll_accel", "pitch_accel", "yaw_accel")
                      if key in k))
    return w


def static_trim_facts(sa, case, tr, S) -> dict:
    """Result keys every static trim writes: the reference area ``s_ref`` with ``s_ref_basis`` (half | full | deck,
    see ``vlm_routes.s_ref_basis``), the mass and weight the trim carried (generalised mass of the plunge coordinate
    x g) and ``CL_trim`` = lift of the trimmed pressures / (q S_ref): boxes, and with bodies the body panels in
    place of the carry-through boxes."""
    from ..trim import G0, body_coefficient_rows, lift_coefficient
    from .vlm_routes import s_ref_basis
    mesh = case.mesh
    d = {"s_ref": _num(S), "s_ref_basis": s_ref_basis(mesh, "aero_deck" in getattr(case, "extra", {}))}
    if "plunge" in sa.names[:sa.ns]:
        ip = sa.index("plunge")
        mass = float(sa.M[ip, ip])
        d.update({"mass_kg": _num(mass), "gravity_m_s2": G0, "weight_N": _num(mass * G0),
                  "mass_basis": "generalised mass of the plunge coordinate = the modelled structure ("
                                + ("full model)" if mesh.symmetry == "none" else "half model: symmetry is not none)")})
    if tr.cp is not None and S:
        cp, more = np.real(np.asarray(tr.cp)).ravel(), 0.0
        zm, cb = _trimmed_body_cp(case, tr)
        if zm is not None:
            cp = cp * ~zm.interior
            more = float(body_coefficient_rows(zm.bodies, cb[:, None], S, 1.0, 1.0, (0.0, 0.0, 0.0))["CL"][0])
        d["CL_trim"] = _num(lift_coefficient(mesh, cp, S) + more)
    from .trim_ext import HINGE, HINGE_NOTE, control_sense, hinge_operators
    sense = {c: control_sense(case, c) for c in case.controls}
    if any(sense.values()):
        d["control_positive"] = {c: x for c, x in sense.items() if x}
    hm = getattr(tr, "hinge_moments", None)
    if hm is None and tr.cp is not None:
        cp = np.real(np.asarray(tr.cp)).ravel()
        hm = {k[:-len(HINGE)]: tr.q * float(op @ cp) for k, op in hinge_operators(case).items() if op.size == cp.size}
    if hm:
        d["hinge_moments_Nm"] = {c: _num(x) for c, x in hm.items()}
        d["hinge_moment_basis"] = HINGE_NOTE
    return d


def trim_context(out: Output, v: dict, base, case=None) -> dict:
    """The speed-independent part of a general trim at one Mach number: the case with the trim-parameter columns, its
    steady GAF table and the jig column (``trim_general(ctx=...)`` reuses it for any speed and density)."""
    import dataclasses
    if case is None:
        case = build_case(dict(v, k_list=[0.0]), base, with_controls=True)
    case = dataclasses.replace(case, extra=dict(case.extra))          # the columns are appended to this copy
    _, c_ref, span, x_def = reference_lengths(case.mesh, v, case)
    states = _add_trim_parameters(out, case, reference_point(case, {}, x_def), c_ref, span)
    jig, J = _add_jig(out, case), None
    tab = gaf_table(out, case)
    if jig:
        tab, J = _split_jig(tab, np.atleast_2d(case.M).shape[0])
    return {"case": case, "states": states, "jig": jig, "tab": tab, "J": J}


def trim_general(out: Output, v: dict, base, case=None, ctx=None):
    """``case``: an already built case of ``v`` (with controls, k = 0) to reuse.  ``ctx``: :func:`trim_context` of this
    Mach number (the load survey): its aerodynamics are used and the model files are not written again.  The trim
    columns are non-dimensional, so speed and density differ freely between the calls."""
    from ..loads import MonitorStation
    from ..trim import (ACCEL, G0, RIGID_EQUATIONS, STATE_VARIABLES, StaticAeroelastic, TrimError, body_load_operators,
                        load_operators,
                        load_rows_from_table)
    from . import response as R
    from . import trim_ext as X
    from .. import trim_objective as O
    ready = bool(ctx)
    if ready:
        case = ctx["case"]
    elif case is None:
        case = build_case(dict(v, k_list=[0.0]), base, with_controls=True)
    mesh, sym = case.mesh, case.mesh.symmetry
    rigid = rigid_modes(case)
    if not rigid:
        from .specs import free_flying_refusal
        msg, hint, fld = free_flying_refusal(v, "trim", str(v.get("mode", "static")))
        raise InputError(msg, field_name=fld, caused_by="CFG-ROUTE-003",
                         hint=hint + " Each rigid-body motion supplies one trim equation (plunge -> Fz, pitch -> My, "
                                     "roll -> Mx, yaw -> Mz, lateral -> Fy).")
    S, c_ref, span, x_def = reference_lengths(mesh, v, case)
    ref = reference_point(case, {}, x_def)
    V, rho = float(v["velocity"]), density(v)
    q = 0.5 * rho * V * V
    if v.get("aero_deck_trim") not in (None, "", "none"):
        v = _deck_trim(out, v, case, V, rho)
    conv = _converter(V, c_ref, span)
    force_names = {f["name"] for f in X.force_specs(v)}
    fac = lambda n: 1.0 if n in force_names else conv(n)                  # noqa: E731  (applied forces: N, N m)
    if ready:
        states, jig = ctx["states"], ctx["jig"]
    else:
        write_modes(out, case)
        write_aero_mesh(out, case)
        states = _add_trim_parameters(out, case, ref, c_ref, span)
        jig = _add_jig(out, case)
    forces = X.force_specs(v)
    known = rigid + states + list(case.controls) + [f["name"] for f in forces]
    clash = [f["name"] for f in forces if known.count(f["name"]) > 1]
    if clash:
        raise ValueError(f"applied force {clash[0]}: the name is used twice or is that of a trim variable; rename it")
    links = link_specs(v)                             # {follower: [(variable, ratio in config units), ...]}
    movable = list(case.controls) + [f["name"] for f in forces]
    for d, pairs in links.items():
        if d not in movable:
            raise ValueError(f"trim_links: {d} is not a control or applied force of this model "
                             f"({', '.join(movable) or 'none'})")
        for i, _ in pairs:
            if i not in states + movable:
                raise ValueError(f"trim_links: {d} follows {i}, which is not a trim variable of this model "
                                 f"({', '.join(states + movable)})")
    schedules = X.schedule_specs(v)
    for s in schedules:
        if s["control"] not in case.controls:
            raise ValueError(f"{s['key']}: {s['control']} is not a control surface of this model "
                             f"({', '.join(case.controls) or 'none'})")

    def check(name: str, key: str):
        if name in known:
            return
        if name in STATE_VARIABLES:
            raise ValueError(f"{key}: {name} is not available with symmetry {sym} (a symmetric half model has "
                             f"alpha and pitch_rate, an antisymmetric one beta, roll_rate and yaw_rate; "
                             f"symmetry none has all)")
        from .specs import _NASTRAN_TRIM_NAMES
        nas = _NASTRAN_TRIM_NAMES.get(str(name).upper())
        raise ValueError(f"{key}: {name!r} is not a trim variable of this model"
                         + (f" ({str(name).upper()} is the Nastran name of {nas})" if nas else "")
                         + f"; variables: {', '.join(known)}")

    free = [str(f) for f in _aslist(v.get("trim_free"))]
    free_acc = {}                                  # trim_free names of an acceleration -> (rigid mode, unit scale, sign)
    for f in list(free):
        if f in FREE_ACCEL:
            modes, unit, sign = FREE_ACCEL[f]
            mode = next((m for m in modes if m in rigid), None)
            if mode is None:
                raise ValueError(f"trim_free {f}: needs the {RIGID_EQUATIONS[modes[0]]} equation: add {modes[0]} to "
                                 f"rigid_body_axes")
            if f in v and f != "nz":
                raise ValueError(f"{f} is both given ({v[f]}) and free (trim_free)")
            free_acc[f] = (mode, G0 if unit == "g" else math.radians(1.0), sign)
    free = [f for f in free if f not in free_acc]
    if not free and not free_acc:
        c = v.get("control") or (case.controls[0] if case.controls else None)
        if c is None:
            raise InputError("The model has no control surface, so the variables to solve for must be named "
                             f"(available: {', '.join(known)}).", field_name="trim_free",
                             hint=f"trim_free {', '.join(known[:2])}")
        free = [str(c)]
    for f in free:
        check(f, "trim_free")
    free_all = free + list(free_acc)
    fixed_user = {}
    for n, x in _groups(v, "trim_fixed", 2, "pairs: variable, value, ... (deg, deg/s)"):
        check(n, "trim_fixed")
        fixed_user[n] = x
    for c, d in deflections(v, case.controls).items():
        if c in free:
            out.log(f"  note: deflections {c}, {d:g} is not used: {c} is a free trim variable")
        elif c in links:
            raise ValueError(f"trim_links: {c} follows another variable and is also held by deflections")
        elif c in fixed_user and fixed_user[c] != d:
            raise ValueError(f"control {c} is given twice: deflections {d:g} and trim_fixed {fixed_user[c]:g} deg")
        else:
            fixed_user[c] = d
    for s in schedules:
        if s["control"] in free or s["control"] in fixed_user:
            raise ValueError(f"{s['key']}: {s['control']} follows a schedule and is also free or prescribed")
    for d in links:
        if d in free or d in fixed_user or any(s["control"] == d for s in schedules):
            raise ValueError(f"trim_links: {d} follows another variable and is also free, prescribed or scheduled")
    for f in forces:
        if f["name"] in free or f["name"] in links:
            continue
        if f["amp"] is None:
            raise ValueError(f"{f['key']}: give amp=<magnitude>, or list {f['name']} in trim_free")
        fixed_user.setdefault(f["name"], f["amp"])
    both = [n for n in free_all if n in fixed_user]
    if both:
        raise ValueError(f"trim variable(s) {', '.join(both)} are both free (trim_free) and prescribed (trim_fixed)")
    if all(f in case.controls for f in free) and "plunge" in rigid and "alpha" in states \
            and "alpha" not in fixed_user and "pitch" not in fixed_user:
        free = ["alpha"] + free           # the classic syntax: trim_free names the control(s), incidence implied
        out.log("  trim_free lists controls only: the incidence alpha is solved with them (trim_fixed alpha, deg "
                "prescribes it instead)")
    # load factors and angular accelerations -> accelerations of the rigid modes
    nz = float(v.get("nz", 1.0))
    acc = {}
    if "plunge" in rigid and "nz" not in free_acc:
        acc["plunge"] = nz * G0
    lat = next((m for m in ("lateral", "sway") if m in rigid), None)
    if "ny" in v:
        if lat is None:
            raise ValueError("ny needs the side-force equation Fy: add lateral to rigid_body_axes")
        acc[lat] = float(v["ny"]) * G0
    if "nx" in v and "nx" not in free_acc:
        if "surge" not in rigid:
            raise ValueError("nx needs the force equation along the flight path Fx: add surge to rigid_body_axes")
        acc["surge"] = 0.0 - float(v["nx"]) * G0             # surge is downstream positive, nx forward positive
    for key, mode, sign in (("pitch_accel", "pitch", 1.0), ("roll_accel", "roll", -1.0), ("yaw_accel", "yaw", -1.0)):
        if key in v and key not in free_acc:
            if mode not in rigid:
                raise ValueError(f"{key} needs the {RIGID_EQUATIONS[mode]} equation: add {mode} to rigid_body_axes")
            acc[mode] = sign * math.radians(float(v[key]))
    limits, weights, load_w, follower_limits = {}, {}, {}, {}
    target = str(v.get("trim_objective") or "deflection").lower()
    if target not in O.OBJECTIVES:
        raise ValueError(f"trim_objective {target}: use {', '.join(O.OBJECTIVES)}")
    for n, lo, hi in _groups(v, "control_limits", 3, "triples: variable, min, max, ... (deg)"):
        check(n, "control_limits")
        if lo > hi:
            raise ValueError(f"control_limits {n}: min {lo:g} is above max {hi:g}")
        if n in free:
            limits[n] = (lo * fac(n), hi * fac(n))
        elif n in fixed_user and not lo <= fixed_user[n] <= hi:
            out.log(f"  warning: {n} is prescribed at {fixed_user[n]:g}, outside its limits {lo:g} .. {hi:g}")
        elif n in links:
            follower_limits[n] = (lo, hi)
    for n, (lo, hi) in follower_limits.items():               # limits of a follower -> limits of what it follows
        i, r = links[n][0]
        if len(links[n]) == 1 and i in free and r:
            a, b = sorted((lo / r * fac(i), hi / r * fac(i)))
            a0, b0 = limits.get(i, (-math.inf, math.inf))
            limits[i] = (max(a, a0), min(b, b0))
            if limits[i][0] > limits[i][1]:
                raise ValueError(f"control_limits: the limits of {n} and {i} leave no room ({n} = {r:g} x {i})")
    for n, w in _groups(v, "trim_weights", 2, "pairs: variable, weight, ..."):
        check(n, "trim_weights")
        if w < 0:
            raise ValueError(f"trim_weights {n}: the weight must be >= 0")
        if n in free:
            weights[n] = w / fac(n) ** 2                     # weight on (value in deg)^2
    for n in free:
        if n in case.controls and n not in weights:          # default: weight 1 on (control in deg)^2; none for a drag
            weights[n] = 1.0 / fac(n) ** 2 if target == "deflection" else 0.0
    for lab, s in _groups(v, "trim_load_weights", 2, "pairs: station load (e.g. root.Mx), scale, ..."):
        if s <= 0:
            raise ValueError(f"trim_load_weights {lab}: the scale must be > 0 (a load equal to the scale counts "
                             f"like 1 deg of a control with weight 1)")
        load_w[str(lab)] = 1.0 / s ** 2
    J, jf = None, float(v.get("_jig_factor", 1.0))
    if ready:
        tab, J = ctx["tab"], (None if ctx["J"] is None else dict(ctx["J"]))
    else:
        tab = gaf_table(out, case)
        write_cp(out, tab, "Steady dCp per variable")
        if jig:
            tab, J = _split_jig(tab, np.atleast_2d(case.M).shape[0])
    if J is not None and jf != 1.0:
        out.log(f"  THKCAM = {jf:g}: the camber of the deck enters the trim with this factor")
        J = {k: None if x is None else jf * x for k, x in J.items()} if jf else None
    st = _stations(v)
    if not st and v.get("structure") == "demo_aircraft":
        st = [MonitorStation("root", [0, 0.05, 0], [0, 1, 0], ("Fz", "Mx", "My"))]
    ac = case.modal
    span_st = R.auto_span_stations(case, int(v.get("span_stations", 10) or 0))
    from .runner import _pop_monitors, _static_monitors, _write_monitors
    mviews, minert, mon = _static_monitors(out, v, case, base, st)          # Nastran MONPNT1
    all_st = list(st) + list(span_st) + list(mviews)
    rows = load_rows_from_table(tab, mesh, all_st) if all_st else {}
    hinge = X.hinge_operators(case) if tab.cp is not None else {}
    cp0 = None if tab.cp is None else np.real(tab.cp[int(np.argmin(np.abs(tab.k)))])
    rows.update({lab: op @ cp0 for lab, op in hinge.items()})
    if J is not None:
        J["loads"] = {lab: float(op @ J["cp"]) for lab, op in {**load_operators(mesh, all_st, tab), **hinge}.items()}
        if J.get("body_cp") is not None:
            for lab, op in body_load_operators(mesh, all_st, tab).items():
                J["loads"][lab] += float(op @ J["body_cp"])
    applied = X.applied_forces(out, v, case, list(st) + list(span_st))
    if applied and mon:
        out.log("  note: the monitor points sum aerodynamic and inertia loads only, not the applied forces")
    bounds = _groups(v, "trim_constraints", 3, "triples: load, min, max, ... (N, N m; Pa for a stress)")
    named = set() if case.extra.get("mode_stress") is None else {n.lower() for n in case.extra["mode_stress"].names()}
    elem = [x for x in dict.fromkeys([*load_w, *(b[0] for b in bounds)]) if O.is_element_label(x) or str(x).lower() in named]
    elem_inert = {}
    from .. import stress_history as SH
    if elem:                                           # element stresses / forces as loads of the trim
        if cp0 is None:
            raise ValueError(f"{elem[0]}: this aerodynamic method gives no box pressures to load the elements with")
        zb = getattr(tab, "zona6_bodies", None)
        cb0 = None if zb is None else np.real(zb["cp"][int(np.argmin(np.abs(tab.k)))][:, :cp0.shape[1]])
        key = (tuple(elem), tuple(f["name"] for f in applied), jf, q if SH.modal(case) else None)
        if case.extra.get("element_rows", (None,))[0] != key:
            case.extra["element_rows"] = (key, SH.modal_rows(case, elem, cp0.shape[1], q, applied) if SH.modal(case) else
                                          O.element_rows(case, elem, cp0, None if J is None else J["cp"], applied, cb0,
                                                         None if J is None else J.get("body_cp")))
            out.log(f"  element results in the trim: {', '.join(elem)} (" + (
                "stresses of the imported modes)" if SH.modal(case) else
                "static solution of the full finite element model per trim variable)"))
        aero, ejig, elem_inert, ext = case.extra["element_rows"][1]
        rows.update(aero)
        if J is not None:
            J["loads"].update(ejig)
        for f in applied:
            f["loads"].update(ext[f["name"]])

    def load_label(key, lab):
        hit = O.match_label(lab, rows)
        if hit is None:
            raise ValueError(f"{key} {lab}: not a load of this trim; available: "
                             f"{', '.join([l for s in st for l in s.labels] + list(hinge)) or 'none (add a stationN)'}, and "
                             "elementID.result for the elements of a finite element structure")
        return hit

    constraints = {load_label("trim_constraints", lab): (lo, hi) for lab, lo, hi in bounds}
    load_w = {load_label("trim_load_weights", lab): w for lab, w in load_w.items()}
    drag, why_not = None, O.induced_drag_note(case)
    if target != "deflection":
        if cp0 is None or not S:
            raise ValueError(f"trim_objective {target}: this aerodynamic method gives no box pressures")
        if target == "induced_drag" and why_not:
            raise ValueError(f"trim_objective induced_drag: {why_not}")
        if O.has_bodies(v):
            out.log(f"  warning: trim_objective {target}: the drag of the wings and tails only, without the bodies")
        drag = O.drag_form(case, cp0, None if J is None else J["cp"], target, S, jf)
    inert = {}
    fe = getattr(ac, "fe", None) is not None or R.net_mass(case) is not None      # the loads are net
    if st or span_st:
        inert.update(R.station_inertia(out, case, list(st), list(span_st)))
    inert.update(minert)
    inert.update(elem_inert)
    sa = StaticAeroelastic.from_table(case.M, case.K, tab, load_rows=rows, inertia_rows=inert, rigid=rigid)
    path = None
    if "surge" in rigid:                               # thrust - drag = nx W
        from .trim_drag import PathForce
        path = PathForce(out, v, case, sa, q, cp0, J, jf, S, c_ref, span)

    follow = {d: [(i, r * fac(d) / fac(i)) for i, r in pairs] for d, pairs in links.items()}

    def solve(sched_deg, sched_links):
        fx = {n: x * fac(n) for n, x in {**fixed_user, **sched_deg}.items()}
        run = path.trim if path else (lambda *a, **kw: sa.trim(*a, w0=J, **kw))
        return run(q, free + [ACCEL + m for m, _, _ in free_acc.values()], fixed=fx, accel=acc, weights=weights,
                       limits=limits, load_weights=load_w,
                       external={f["name"]: (f["gen"], f["loads"]) for f in applied},
                       links={**follow, **sched_links},
                       constraints=constraints, quadratic=drag)

    sched = {}
    try:
        if schedules:
            from ..vn_diagram import RHO0
            if any(s["variable"] == "alpha" for s in schedules) and "alpha" not in states:
                raise ValueError("a control schedule on alpha needs the incidence (not an antisymmetric half model)")
            tr, sched = X.scheduled_trim(v, {"mach": case.mach, "q": q, "eas": V * math.sqrt(rho / RHO0)}, solve,
                                         alpha_fixed=None if "alpha" in free else fixed_user.get("alpha", 0.0))
        else:
            tr = solve({}, {})
    except TrimError as e:
        msg = str(e)
        raise InputError(msg[:1].upper() + msg[1:], field_name="trim_free") from e
    for f, (mode, _, _) in free_acc.items():
        acc[mode] = tr.accel.get(mode, 0.0)            # solved accelerations (structural sense) for the loads
    hinge_moments = {lab[:-len(X.HINGE)]: tr.loads.pop(lab) for lab in hinge}
    element_values = {lab: tr.loads.pop(lab) for lab in elem}
    if target != "deflection" and tr.kind != "minimum":
        out.log(f"  warning: trim_objective {target} has no effect: there are as many free variables as equations "
                "(free another control to have something to minimise)")
    span_loads = None
    if span_st:
        labs = [l for s in span_st for l in s.labels]
        span_loads = (labs, np.array([[tr.loads.pop(l) for l in labs]]))   # span cuts go to spanload_trim.txt
    tr.span = None if span_loads is None else (span_st, span_loads[0], span_loads[1][0])
    tr.stations, tr.jig_factor = st, jf
    tr.body_cp = _trimmed_body_cp(case, tr)[1]
    tr.hinge_moments = hinge_moments
    from ..io.structural_recovery import write_structural
    write_structural(out, case, "trim", eta=tr.xi)
    _write_monitors(out, "trim", mon, static=_pop_monitors(tr.loads, mon),
                    note="trimmed static loads: aero (flexible, trimmed) and inertia of the trim accelerations "
                         "(Nastran SOL 144 AEROSG2D / INERTIAL / TOTAL)", meta={"velocity": V})
    # ---- report (config units)
    what = tr.describe()
    lines = [f"General static trim, V = {V:g} m/s, rho = {rho:.5g} kg/m^3, q = {q:.6g} Pa", f"  {what}",
             "  loads: " + (", ".join(f"{k} = {a / G0:g} g" if k in ("plunge", "lateral", "sway", "surge")
                                      else f"{k} = {math.degrees(a):g} deg/s^2 (structural sense)"
                                      for k, a in acc.items()) or "none")]
    user = {}
    for n in known:
        x = tr[n] / fac(n)
        user[n] = x
        if n in free:
            tag = "free"
            if n in tr.active:
                lo, hi = limits[n]
                tag += f", at {tr.active[n]} limit {(hi if tr.active[n] == 'upper' else lo) / fac(n):g}"
            elif n in limits:
                tag += f", limits {limits[n][0] / fac(n):g} .. {limits[n][1] / fac(n):g}"
            if tr.kind == "minimum":
                tag += f", weight {tr.weights.get(n, 0.0) * fac(n) ** 2:g}"
        elif n in fixed_user:
            tag = "prescribed"
        elif n in sched:
            tag = f"scheduled with {sched[n]['variable']} = {sched[n]['value']:.6g}"
        elif n in links:
            tag = "follows " + " + ".join(f"{r:g} x {i}" for i, r in links[n])
            if n in follower_limits and not follower_limits[n][0] - 1e-6 <= x <= follower_limits[n][1] + 1e-6:
                tag += f", OUTSIDE its limits {follower_limits[n][0]:g} .. {follower_limits[n][1]:g}"
        elif x == 0.0:
            continue
        else:
            tag = ""
        unit = "N, N m" if n in force_names else UNITS.get(n, "deg")
        lines.append(f"  {n:>14s} = {x: .6g} {unit:<6s} {tag}")
    if tr.kind == "minimum":
        what_min = ([f"{O.WORDS[target]} coefficient"] if drag is not None else []) + (
            ["sum w x^2 (deg^2)"] if any(tr.weights.values()) else []) + (["sum (load / scale)^2"] if load_w else [])
        lines.append(f"  objective {' + '.join(what_min)} = {tr.objective:.6g}")
        if tr.quadratic_value is not None and len(what_min) > 1:
            lines.append(f"  {O.WORDS[target]} coefficient in it = {tr.quadratic_value:.6g}")
    if J is not None:
        lines.append("  jig shape (twist / incidence / camber) included as the constant normalwash w0")
    for f, (mode, scale, sign) in free_acc.items():
        x = sign * tr.accel.get(mode, 0.0) / scale
        user[f] = x
        lines.append(f"  {f:>14s} = {x: .6g} {'g' if scale == G0 else 'deg/s^2':<6s} free (acceleration)")
    path_facts = {}
    if path is not None:
        more, path_facts = path.report(tr, acc)
        lines += more
    for c, x in hinge_moments.items():
        lines.append(f"  {c + ' hinge':>14s} = {x: .6g} N m    aerodynamic hinge moment"
                     + (f" (+ = {X.control_sense(case, c)})" if X.control_sense(case, c) else ""))
    for lab, x in element_values.items():
        lines.append(f"  {lab:>14s} = {x: .6g} {SH.result_unit(case, lab)}" + (f"    (load / scale)^2 = "
                     f"{load_w[lab] * x * x:.6g}" if lab in load_w else ""))
    for lab, (lo, hi) in constraints.items():
        lines.append(f"  constraint {lab} = {tr.constraint_values[lab]:.6g} in [{lo:g}, {hi:g}]"
                     + (f", at the {tr.active[lab]} bound" if lab in tr.active else ""))
    lines.append(f"  equilibrium residual {tr.residual:.2e}")
    for ln in lines:
        out.log(ln)
    out.log(tr.summary())
    (out.dir / "trim.txt").write_text("\n".join(lines) + "\n\n" + tr.summary() + "\n", encoding="utf-8")
    out.file("trim.txt", "text", "Trim result")
    free_ctrl = [f for f in free if f in case.controls]
    summ = {"velocity": V, "density": rho, "q": _num(q), "nz": nz,
            "equations": list(tr.equations), "trim_free": list(free), "trim_kind": tr.kind,
            "trim_solution": what, "residual": _num(tr.residual)}
    if "ny" in v:
        summ["ny"] = float(v["ny"])
    if "alpha" in states or "pitch" in rigid:
        summ["alpha_deg"] = _num(user.get("alpha", 0.0) + (user["pitch"] if "pitch" in rigid else 0.0))
    if "beta" in states:
        summ["beta_deg"] = _num(user["beta"] + (user["yaw"] if "yaw" in rigid else 0.0))
    for n, key in (("roll_rate", "pb_2V"), ("pitch_rate", "qc_2V"), ("yaw_rate", "rb_2V")):
        if n in states and (n in free or n in fixed_user):
            summ[f"{n}_deg_s"] = _num(user[n])
            summ[key] = _num(tr[n])
    summ.update({f"{f}_deg": _num(user[f]) for f in free_ctrl})
    for f in free_acc:                                 # solved load factor / angular acceleration
        summ[f if f in ("nz", "ny", "nx") else f"{f}_deg_s2"] = _num(user[f])
    if free_ctrl:
        summ["trim_control"] = free_ctrl[0]
    summ.update(static_trim_facts(sa, case, tr, S))
    summ.update({k: _num(x) if isinstance(x, float) else x for k, x in path_facts.items()})
    if path_facts and summ.get("CL_trim") is not None and path_facts["drag_N"] > 0.0:
        summ["lift_to_drag"] = _num(q * S * summ["CL_trim"] / path_facts["drag_N"])
    summ["controls_deg"] = {c: _num(user[c]) for c in case.controls}
    if applied:
        summ["applied_forces"] = {f["name"]: _num(tr.external[f["name"]]) for f in applied}
    if sched:
        summ["control_schedules"] = {c: dict(s, value=_num(s["value"]), deg=_num(s["deg"])) for c, s in sched.items()}
    if links:
        summ["trim_links"] = {d: ", ".join(f"{r:g} x {i}" for i, r in pairs) for d, pairs in links.items()}
    if constraints:
        summ["constraint_values"] = {k: _num(x) for k, x in tr.constraint_values.items()}
    if tr.kind == "minimum":
        summ["active_limits"] = dict(tr.active)
        summ["objective"] = _num(tr.objective)
        summ["trim_objective"] = target
    if element_values:
        summ["element_loads"] = {k: _num(x) for k, x in element_values.items()}
    if tr.cp is not None and S:                       # drag of the trimmed pressures (reference area as CL_trim)
        cpt = np.real(np.asarray(tr.cp)).ravel()
        if why_not is None and not O.has_bodies(v):
            summ["CDi_trim"] = _num(O.trefftz(mesh, cpt) / S)
        if target == "pressure_drag":
            H, h0 = O.surface_slope(case, jf)
            summ["CD_pressure_trim"] = _num(float((cpt * mesh.area * (H @ tr.xi + h0)).sum()) / S)
    summ["loads"] = {k: _num(x) for k, x in tr.loads.items()}
    if st:                                             # the moments of the station loads are about these points
        summ["station_ref"] = {s.name: [float(x) for x in s.point] for s in st}
    if J is not None:
        summ["jig_shape"] = True
    out.summary.update(summ)
    cp = None if tr.cp is None else np.real(np.asarray(tr.cp)).ravel()
    title = f"Trimmed aircraft, V = {V:g} m/s" + (f", n_z = {nz:g}" if "plunge" in rigid else "")
    if cp is not None:
        out.data("cp", {"k": [0.0], "modes": ["trim"], "re": [[jlist(cp, 5)]], "im": [[[0.0] * cp.size]],
                        "mach": case.mach, "bref": case.bref}, "cp", "Trimmed steady dCp")
        if v.get("plots", True):
            plt = _plt()
            from matplotlib.collections import PolyCollection
            fig, ax = plt.subplots(figsize=(7, 4))
            pc = PolyCollection(mesh.corners[:, :, :2], array=cp, cmap="viridis", edgecolor="none")
            ax.add_collection(pc); ax.autoscale(); ax.set_aspect("equal"); fig.colorbar(pc, ax=ax, label="dCp")
            ax.set_title(f"Trimmed dCp, V = {V:g} m/s")
            out.savefig(fig, "trim_cp.png", "Trimmed pressure")
    out.summary["trim_state"] = {n: _num(x) for n, x in zip(tr.names, tr.xi)}
    _body_trim_loads(out, case, tr, q, ref)
    if v.get("loads_output"):                         # net nodal loads aero + inertia, equilibrium (flaap.loads_net)
        from ..loads_net import trim_free_net
        tr.net = trim_free_net(out, v, case, tr, q, acc, st, ref,
                               applied=X.nodal_applied(case, applied, tr.external) if applied else None)
    if v.get("element_stress") and case.extra.get("mode_stress") is not None:
        from ..stress_history import steady
        if steady(out, case, v, tr.xi, "trimmed aircraft") is not None:
            tr.fe_solution = case.extra["stress_solution"]
    elif v.get("element_stress"):                     # static FE solution of the net loads (flaap.stress)
        from ..loads_net import nodal_mass_model, trim_free_nodal
        from ..stress import write_element_stress
        nm = nodal_mass_model(case)[0]
        net = None if nm is None else trim_free_nodal(
            out, case, nm, tr, q, acc, X.nodal_applied(case, applied, tr.external) if applied else None)
        if nm is None or net is not None:
            if write_element_stress(out, case, nm, None if net is None else net[0], "trimmed aircraft", v) is not None:
                tr.nodal, tr.fe_solution = (nm, net[0]), case.extra["stress_solution"]
    sp = None
    if span_loads is not None:
        res = R.write_spanload(out, "trim", span_st, span_loads[0], [0.0], span_loads[1], title,
                               method="fsm" if fe else "aero", suffix="", plots=False,
                               note="static trimmed loads (aero + inertia)" if fe else
                               "static trimmed loads, aerodynamic part only (no FE mass matrix)",
                               meta={"nz": nz, "velocity": V})
        ix = res["idx"]
        out.summary["root_loads"] = {c: _num(span_loads[1][0, ix[c][0]]) for c in R.COMPONENTS}
        out.summary.update(R.trim_load_notes(fe, float(res["y"][0]), bool(out.summary.get("loads"))))
        # where the moments of the root cut and of the stations are taken (Studio heads the load tiles with them)
        p0 = span_st[0].point
        out.summary["root_loads_ref"] = {"x": float(p0[0]), "y": float(p0[1]), "z": float(p0[2])}
        out.summary["root_loads_surfaces"] = R.main_surface_names(case)
        sp = {"y": res["y"], "comp": "Mx", "Y": span_loads[1][0, ix["Mx"]], "unit": "N m",
              "title": "spanwise bending Mx (trimmed)"}
    if v.get("plots", True):
        n_shape = len(case.names) + len(case.controls)
        eta = np.asarray(tr.xi, float)[:n_shape].copy()
        eta[:len(case.names)][R.rigid_mask(case)] = 0.0                  # elastic deformation + controls
        try:
            R.write_deformed_still(out, "trim_deformed", case, eta, title, color=cp, color_label="dCp", span=sp)
        except Exception as e:                                           # noqa: BLE001
            out.log(f"  trim deformation figure failed: {e}")
    if not ready:
        # what trim_other_half needs of one half model
        tr.half = {"symmetry": sym, "velocity": V, "density": rho, "mach": case.mach, "S": S, "span": span, "case": case,
                   "user": {**{n: user[n] for n in known if n in user}, "nz": nz} if "plunge" in rigid else dict(user),
                   "controls": list(case.controls), "rigid": list(rigid), "fe": fe,
                   "units": {**UNITS, "nz": "g", "ny": "g", "nx": "g", **{f: "N, N m" for f in force_names},
                             **{f: "deg/s^2" for f in free_acc if f not in ("nz", "ny", "nx")}}}
        tr.half["user"].update({f: user[f] for f in free_acc})
        if v.get("trim_other_half"):
            from .trim_halves import combine_halves
            combine_halves(out, v, base, tr)
    return tr


# ---------------------------------------------------------------------------------------------- derivatives
def _attachment(out: Output, case, rigid: list, ns: int):
    """``C`` of :func:`flaap.trim.reference_attachment` for the restrained derivatives (None: the elastic
    shapes are already held at the reference, e.g. the clamped-root wing modes of the demo aircraft)."""
    from ..trim import reference_attachment
    info = case.extra.get("body_axes")
    shapes = getattr(case.modal, "shapes", None)
    if not rigid or info is None or shapes is None:
        return None
    nr = len(rigid)
    sh = np.asarray(shapes, float)[:, :, nr:]
    nodes, ref = np.asarray(case.modal.nodes, float), np.asarray(info["ref"], float)
    C = np.zeros((nr, ns - nr))
    C[:, :sh.shape[2]] = reference_attachment(nodes, sh, ref, rigid)     # hinge DOFs (after the modes): no motion
    i = int(np.argmin(np.linalg.norm(nodes - ref[None, :], axis=1)))
    out.log(f"  restrained derivatives: structure held at the node nearest to the rigid-body reference "
            f"{np.round(ref, 4).tolist()} (node at {np.round(nodes[i], 4).tolist()}, "
            f"{float(np.linalg.norm(nodes[i] - ref)):.3g} m away)")
    out.log("  note: free-free normal modes alone cannot carry the point reaction at that node (restrained values "
            "a slowly converging Ritz approximation, inertial derivatives most): the basis is extended by the "
            "support-held attachment shapes when the FE matrices are known, else the restrained set is not given")
    return C


def _restrained_basis(out: Output, case, rigid: list, ref, ns: int, jig: bool, S, c_ref, span, coefs):
    """Support-held basis (:func:`flaap.restrained.support_basis`) for the restrained derivatives of a free-free
    model: ``(StaticAeroelastic, attach, rows, J, info)`` of the case extended by the attachment shapes, or
    ``(None, reason)`` when the structure cannot provide them (modal-only input)."""
    import dataclasses

    from ..restrained import RestrainedUnavailable, support_basis
    from ..structures.modal import ModalModel
    from ..trim import StaticAeroelastic, coefficient_rows
    from .builder import elastic_aero_modes
    from .runner import _gaf_table
    if str(case.values.get("aero_method", "dlm")) in ("tsd", "zona6", "uvlm") or "zona6" in case.extra \
            or "spline_plan" not in case.extra:
        return None, (f"aero_method {case.values.get('aero_method')}: the attachment shapes cannot be added to "
                      "its mode set")
    try:
        from .aero_db import active
        if active(case.values):
            return None, "a stored / cached GAF table (aero_db keys) has no columns for the attachment shapes"
    except ImportError:
        pass
    loads = None
    if case.extra.get("nastran_fe") is not None:
        # FE stiffness known: add the held static response to every load the spline can apply, so the
        # restrained set is the direct static solution with the support DOFs held (not a modal Ritz value)
        try:
            from ..nodal_loads import force_transfer
            loads = force_transfer(case)
        except Exception as e:                              # noqa: BLE001 - spline cannot be probed
            out.log(f"  restrained basis: no static load shapes ({e}); modal + attachment shapes only")
    try:
        b = support_basis(case, rigid, ref, log=out.log, loads=loads)
    except RestrainedUnavailable as e:
        return None, str(e)
    npsi = len(b["names"])
    nr = len(rigid)
    mod = ModalModel(np.asarray(case.modal.nodes, float), b["shapes"], np.zeros(npsi), np.ones(npsi),
                     node_ids=getattr(case.modal, "node_ids", None))
    pm = elastic_aero_modes(case.extra["spline_plan"], case.mesh, mod, case.values, b["names"], case.extra,
                            out.log) if npsi else None
    m = case.modes
    cols = list(range(m.h_c.shape[1]))
    direct = bool(b["info"].get("direct"))
    keep_s = nr if direct else ns                        # direct basis: replaces the elastic modes of the case
    modes2 = m.select(cols[:keep_s]) + pm + m.select(cols[ns:]) if npsi else m.select(cols[:keep_s] + cols[ns:])
    case2 = dataclasses.replace(case, modes=modes2, extra=dict(case.extra, _aero_db_inner=True))
    tab2 = _gaf_table(out, case2)
    n2 = keep_s + npsi
    J2 = None
    if jig:
        tab2, J2 = _split_jig(tab2, n2)
    sa2 = StaticAeroelastic.from_table(b["M"], b["K"], tab2, rigid=rigid)
    i0 = int(np.argmin(np.abs(tab2.k)))
    ra = coefficient_rows(case.mesh, tab2.cp[i0], S, c_ref, span, *ref)
    rows2 = {c: ra[c] for c in coefs}
    attach2 = np.zeros((nr, n2 - nr))
    attach2[:, :b["C"].shape[1]] = b["C"]
    info = dict(b["info"], n_attachment_shapes=npsi, names=list(b["names"]))
    return (sa2, attach2, rows2, J2, info), None


def trim_derivatives(out: Output, v: dict, base):
    from ..trim import COEFFICIENTS_BY_SYMMETRY, JIG, StaticAeroelastic, aircraft_coefficient_rows, neutral_point
    from .vlm_routes import s_ref_basis
    case = build_case(dict(v, k_list=[0.0]), base, with_controls=True)
    if v.get("aero_deck_trim") not in (None, "", "none"):   # its derivatives are rows of v already; check the id
        _deck_card(v, case, float(v.get("velocity") or 1.0))
    mesh, sym = case.mesh, case.mesh.symmetry
    rigid = rigid_modes(case)
    stop = undeclared_free_motion(case)
    if stop is not None:
        raise stop
    S, c_ref, span, x_def = reference_lengths(mesh, v, case)
    ref = reference_point(case, v, x_def)
    write_modes(out, case)
    write_aero_mesh(out, case)
    states = _add_trim_parameters(out, case, ref, c_ref, span)
    jig = _add_jig(out, case)
    tab = gaf_table(out, case)
    write_cp(out, tab, "Steady dCp per variable")
    J = None
    rows_all = aircraft_coefficient_rows(mesh, tab, S, c_ref, span, ref)      # with the bodies, as the GAFs
    if jig:
        ij = list(tab.names).index(JIG)
        rows_w = {c: r[ij] for c, r in rows_all.items()}
        rows_all = {c: np.delete(r, ij) for c, r in rows_all.items()}
        tab, J = _split_jig(tab, np.atleast_2d(case.M).shape[0])
    sa = StaticAeroelastic.from_table(case.M, case.K, tab, rigid=rigid)
    ns = sa.ns
    variables = states + list(case.controls)
    coefs = list(COEFFICIENTS_BY_SYMMETRY[sym])
    rows = {c: rows_all[c] for c in coefs}
    cw = None
    if J is not None:
        cw = {c: float(np.real(rows_w[c])) for c in coefs}
    out.log(f"stability / control derivatives: S = {S:.5g} m^2 (modelled), c_ref = {c_ref:.5g} m, b = {span:.5g} m, "
            f"moments about ({ref[0]:.5g}, {ref[1]:.5g}, {ref[2]:.5g}) m; symmetry {sym}: coefficients "
            f"{', '.join(coefs)}; variables {', '.join(variables)}")
    attach = _attachment(out, case, rigid, ns)
    ne = ns - len(rigid)
    if not rigid:
        out.log("  restrained (clamped) model without rigid-body modes: no inertia relief, the unrestrained "
                "derivatives equal the restrained ones")
    elif ne and attach is None:
        out.log("  restrained derivatives: elastic shapes taken as given (held at their own root)")
    restrained_ok, basis = True, "rigid" if not rigid else ("clamped" if attach is None else "free-free modes")
    direct = False                     # True: restrained / unrestrained from the direct FE static solution
    if rigid and ne and attach is not None:
        # free-free modes held at a point cannot carry the support reaction (Ritz error, HA144A: up to 24 %):
        # extend them by the support-held attachment shapes, or report the restrained set as unavailable
        res, why = _restrained_basis(out, case, rigid, ref, ns, J is not None, S, c_ref, span, coefs)
        if res is None:
            restrained_ok = False
            out.log(f"  restrained derivatives NOT AVAILABLE: {why}. The rigid and unrestrained (mean-axes) "
                    "derivatives are given; the restrained and inertial ones and the restrained divergence are "
                    "left empty")
            out.summary["restrained_available"] = False
            out.summary["restrained_note"] = why
        else:
            sa, attach, rows, J, binfo = res
            if binfo.get("direct"):
                direct = True
                basis = "direct static (FE, support held)"
                out.log(f"  restrained and unrestrained derivatives: direct static solution of the FE model "
                        f"({binfo['n_attachment_shapes']} held static shapes: the support-held structure under "
                        f"the unit rigid inertia loads and under the {binfo['load_rank']} independent loads the "
                        f"spline can apply; support {binfo['support']}; rigid mass check "
                        f"{binfo['rigid_mass_check']:.1e}) - no modal truncation; the free-free modes of the case "
                        f"are not used for the derivatives")
                if binfo.get("load_truncated"):
                    direct = False
                    out.log("  WARNING: the spline load space was truncated: the derivatives are approximate")
            else:
                basis = "free-free modes + support-held attachment shapes"
                out.log(f"  restrained derivatives: basis extended by {binfo['n_attachment_shapes']} support-held "
                        f"attachment shapes ({', '.join(binfo['names'])}; K psi = M R_k with the support held: "
                        f"{binfo['support']}; dropped as already in the modes: {binfo['dropped'] or 'none'}; "
                        f"rigid mass check {binfo['rigid_mass_check']:.1e}) - the restrained set is then exact up "
                        f"to the modal truncation of the self-equilibrated loads; the derivatives below use this "
                        f"basis")
            out.summary["restrained_available"] = True
            out.summary["restrained_support"] = binfo["support"]
            out.summary["restrained_inactive_coordinates"] = binfo.get("inactive_coordinates", 0)
            out.summary["restrained_inactive_mass_change"] = binfo.get("inactive_mass_change", 0.)
            out.summary["restrained_rigid_mass_check"] = binfo["rigid_mass_check"]
            out.summary["restrained_attachment_shapes"] = binfo["n_attachment_shapes"]
    out.summary["derivative_basis"] = basis
    if "aero_deck" in case.extra:
        dk = case.extra["aero_deck"]
        out.summary["aero_deck_skipped_cards"] = ", ".join(f"{n} x{c}" for n, c in sorted(dk.skipped.items())) \
            or "none"
    rho = density(v)
    V0 = float(v["velocity"])

    def at(V):
        try:
            dd = sa.derivatives(0.5 * rho * V * V, variables, rows, attach=attach, w0=J, w0_rows=cw)
        except np.linalg.LinAlgError:
            return None
        if not restrained_ok:
            dd.restrained = np.full_like(dd.restrained, np.nan)
            dd.inertial = np.full_like(dd.inertial, np.nan)
            if "restrained" in dd.intercept:
                dd.intercept["restrained"] = np.full_like(dd.intercept["restrained"], np.nan)
        return dd

    d = at(V0)
    if d is None:
        raise ValueError(f"trim/derivatives: the elastic equations are singular at V = {V0:g} m/s (divergence)")
    q0 = 0.5 * rho * V0 * V0
    rr, ru = d.ratio("restrained"), d.ratio("unrestrained")
    recs = []
    for j, var in enumerate(variables):
        for i, c in enumerate(coefs):
            recs.append({"variable": var, "coefficient": c, "rigid": float(d.rigid[i, j]),
                         "restrained": float(d.restrained[i, j]), "unrestrained": float(d.unrestrained[i, j]),
                         "ratio_restrained": None if np.isnan(rr[i, j]) else float(rr[i, j]),
                         "ratio_unrestrained": None if np.isnan(ru[i, j]) else float(ru[i, j])})
    inertial = [{"mode": m, "coefficient": c, "value": float(d.inertial[i, k])}
                for k, m in enumerate(d.rigid_modes) for i, c in enumerate(coefs)]
    out.log(f"derivatives at V = {V0:g} m/s, q = {q0:.6g} Pa, M = {case.mach:g} (per rad; rates per unit "
            f"p b/2V, q c_ref/2V, r b/2V):")
    out.log(f"  {'':>22s} {'rigid':>13s} {'restrained':>13s} {'unrestrained':>13s}  {'flex/rigid (restr., unrestr.)'}")
    for r in recs:
        if r["ratio_restrained"] is None and abs(r["restrained"]) < 1e-12 and abs(r["unrestrained"]) < 1e-12:
            continue
        rat = "" if r["ratio_restrained"] is None else f"{r['ratio_restrained']:8.4f} {r['ratio_unrestrained']:8.4f}"
        out.log(f"  {r['coefficient'] + '_' + r['variable']:>22s} {r['rigid']:13.6g} {r['restrained']:13.6g} "
                f"{r['unrestrained']:13.6g}  {rat}")
    if inertial and np.abs(d.inertial).max() > 0:
        out.log("  inertial derivatives (restrained; per m/s^2 or rad/s^2 of the rigid mode): " + ", ".join(
            f"{r['coefficient']}_{r['mode']}'' = {r['value']:.5g}" for r in inertial))
    forms = ("rigid", "restrained", "unrestrained")
    icpt = {f: {f"{c}0": float(d.intercept[f][i]) for i, c in enumerate(coefs)} for f in forms} if d.intercept else {}
    if icpt:
        out.log("  intercepts of the jig shape (all trim variables zero): " + "; ".join(
            f"{f} " + ", ".join(f"{k} = {x:.6g}" for k, x in icpt[f].items()) for f in forms))
    x_cg = None
    if "plunge" in rigid and "pitch" in rigid:
        ih, ip = sa.index("plunge"), sa.index("pitch")
        ref_body = case.extra["body_axes"]["ref"][0] if "body_axes" in case.extra else reference_point(case, {}, 0)[0]
        x_cg = float(ref_body - sa.M[ih, ip] / sa.M[ih, ih])

    def stability(dd):
        s = {}
        if dd is None or "CL" not in coefs or "alpha" not in variables:
            return s
        for f in forms:
            cla, cma = dd.value(f, "CL", "alpha"), dd.value(f, "Cm", "alpha")
            if abs(cla) > 1e-12:
                xn = neutral_point(cla, cma, ref[0], c_ref)
                s[f"neutral_point_{f}"] = xn
                s[f"static_margin_{f}"] = (xn - (ref[0] if x_cg is None else x_cg)) / c_ref
        return s

    stab = stability(d)
    if stab:
        about = "the moment reference" if x_cg is None else f"the c.g. x = {x_cg:.5g} m"
        out.log(f"  neutral point x [m] / static margin [c_ref] about {about}: " + "; ".join(
            f"{f} {stab[f'neutral_point_{f}']:.5g} / {stab[f'static_margin_{f}']:.4f}" for f in forms
            if f"neutral_point_{f}" in stab))
    # divergence of the restrained / mean-axes elastic system (where the flexible derivatives are singular)
    _, ie = sa._split()
    qd = {}
    if ie:
        from ..trim import divergence
        for f, C in (("restrained", attach), ("unrestrained", sa.mean_axes_matrix())):
            if f == "restrained" and not restrained_ok:
                qd[f] = None                                     # not available (see restrained_note)
                continue
            sx = sa if C is None else sa.transformed(C)
            qd[f] = divergence(sx.K[np.ix_(ie, ie)], sx.Q0[np.ix_(ie, ie)])
        out.log("  divergence of the elastic system: " + ", ".join(
            f"{f} " + (f"q_D = {x:.6g} Pa (V_D = {math.sqrt(2 * x / rho):.2f} m/s)" if x else "none")
            for f, x in qd.items()))
    if rigid and ie and restrained_ok and not direct:
        # restrained set from a modal (Ritz) basis: free-free modes held at the support converge slowly and an
        # inaccurate basis can show a spurious restrained divergence below the flight q (aerobeam: CL_alpha
        # restrained 1.99 / 1.98 / 11.75 / -2.20 / -2.42 / 3.04 for 4 .. 16 modes, q_D 29 kPa < q 57 kPa)
        out.log("  WARNING: restrained derivatives from a modal (Ritz) basis, not from a direct static solution "
                "(no FE stiffness matrix, or no spline load space for it): check their convergence with nmodes")
        out.summary["restrained_method"] = "modal Ritz basis (convergence not checked)"
    elif rigid and ie and restrained_ok:
        out.summary["restrained_method"] = "direct static solution (FE, support held)"

    def usable(form, pressure):
        # Either solution can be algebraically finite beyond static divergence.
        if form == "restrained" and not restrained_ok:
            return False
        limit = qd.get(form)
        return limit is None or pressure < limit

    validity = {}
    for form in ("restrained", "unrestrained"):
        ok = usable(form, q0)
        validity[form] = ok
        out.summary[form + "_valid"] = ok
        if not ok and qd.get(form) is not None:
            reason = (f"{form} divergence q_D {qd[form]:.6g} Pa at or below flight q {q0:.6g} Pa "
                      f"({basis})")
            out.summary[form + "_invalid_reason"] = reason
            out.log(f"  WARNING: {reason}. Derivatives retained for diagnostics only, excluded from plots.")
    data = {"velocity": V0, "density": rho, "q": q0, "mach": case.mach, "symmetry": sym, "s_ref": S,
            "c_ref": c_ref, "span": span, "x_ref": float(ref[0]), "y_ref": float(ref[1]), "z_ref": float(ref[2]),
            "x_cg": x_cg, "variables": variables, "coefficients": coefs, "rigid_modes": list(rigid),
            "units": "per rad; roll_rate = p b / 2V, pitch_rate = q c_ref / 2V, yaw_rate = r b / 2V; CL up, CY right, "
                     "Cm nose up, Cl right wing down, Cn nose right; inertial per m/s^2 or rad/s^2 of the rigid mode",
            "derivatives": [{k: (None if isinstance(x, float) and math.isnan(x) else x) for k, x in r.items()}
                            for r in recs],
            "inertial": [dict(r, value=None if math.isnan(r["value"]) else r["value"]) for r in inertial],
            "stability": {k: float(x) for k, x in stab.items()}, "derivative_basis": basis,
            "valid": validity,
            "q_divergence": {f: (float(x) if x else None) for f, x in qd.items()}}
    if icpt:
        data["intercepts"] = {f: {k: _num(x) for k, x in icpt[f].items()} for f in forms}
        for f in forms:
            out.summary[f"intercepts_{f}"] = {k: _num(x) for k, x in icpt[f].items()}
    out.summary.update({"velocity": V0, "density": rho, "q": _num(q0), "mach": case.mach, "s_ref": _num(S),
                        "s_ref_basis": s_ref_basis(mesh, "aero_deck" in getattr(case, "extra", {})),
                        "c_ref": _num(c_ref), "span": _num(span), "x_ref": _num(ref[0]),
                        "variables": variables, "coefficients": coefs})
    if x_cg is not None:
        out.summary["x_cg"] = _num(x_cg)
    for f in forms:
        out.summary[f"derivatives_{f}"] = {f"{r['coefficient']}_{r['variable']}": _num(r[f]) for r in recs}
    out.summary.update({k: _num(x) for k, x in stab.items()})
    for f, x in qd.items():
        out.summary[f"q_divergence_{f}"] = _num(x) if x else None
    Vs = velocity_range(v) if "velocities" in v else None
    if Vs is not None:
        sweep, rat, npt = [], {}, {f: [] for f in forms}
        for V in Vs:
            dd = at(float(V))
            sv = stability(dd)
            qv = 0.5 * rho * float(V)**2
            keep = {f: dd is not None and usable(f, qv) for f in forms}
            for f in forms:
                npt[f].append(sv.get(f"neutral_point_{f}", np.nan) if keep[f] else np.nan)
            r1 = dd.ratio("restrained") if keep["restrained"] else None
            r2 = dd.ratio("unrestrained") if keep["unrestrained"] else None
            for j, var in enumerate(variables):
                for i, c in enumerate(coefs):
                    val = [np.nan] * 3 if dd is None else [float(dd.rigid[i, j]), float(dd.restrained[i, j]),
                                                           float(dd.unrestrained[i, j])]
                    sweep.append({"velocity": float(V), "q": qv, "variable": var,
                                  "restrained_valid": keep["restrained"], "unrestrained_valid": keep["unrestrained"],
                                  "coefficient": c, "rigid": val[0], "restrained": val[1], "unrestrained": val[2]})
                    if abs(d.rigid[i, j]) > 1e-9 * max(float(np.abs(d.rigid[i]).max()), 1e-300):
                        rat.setdefault(c, {}).setdefault(f"{var} restrained", []).append(
                            np.nan if r1 is None else r1[i, j])
                        rat[c].setdefault(f"{var} unrestrained", []).append(np.nan if r2 is None else r2[i, j])
        data["sweep"] = sweep
        for c, curves in rat.items():
            write_curves(out, f"derivative_ratio_{c}", Vs, curves,
                         f"{c} derivatives: flexible / rigid", "V [m/s]", "flexible / rigid")
        if any(np.isfinite(x).any() for x in map(np.asarray, npt.values())):
            write_curves(out, "neutral_point", Vs, npt, "Neutral point", "V [m/s]", "x_np [m]")
    if v.get("dynamic_derivatives"):
        from .trim_ext import dynamic_derivatives
        kd = float(v.get("dynamic_k", 0.02))
        dyn = dynamic_derivatives(case, S, c_ref, span, ref, kd, out)
        out.summary["derivatives_dynamic"] = {k: _num(x) for k, x in dyn.items()}
        out.summary["dynamic_k"] = kd
        data["dynamic"] = [{"derivative": k, "value": x} for k, x in dyn.items()]
        data["dynamic_note"] = ("rigid aircraft, doublet lattice at k = omega bref / V = " + f"{kd:g}" + "; per unit alphadot "
                                "c_ref/2V, q c_ref/2V, betadot b/2V, p b/2V, r b/2V; control rates c_ref/2V (CL, Cm) or b/2V")
        if v.get("aic_correction") not in (None, "", "none"):
            data["dynamic_note"] += "; with the AIC correction of the run"
        out.log(f"unsteady derivatives of the rigid aircraft at k = {kd:g}: " + ", ".join(
            f"{k} = {x:.5g}" for k, x in dyn.items()))
    out.data("derivatives", data, "derivatives", "Stability and control derivatives")
    if v.get("plots", True):
        shown = [r for r in recs if any(validity[f] and r["ratio_"+f] is not None for f in validity)]
        if shown:
            plt = _plt()
            fig, ax = plt.subplots(figsize=(max(6.5, 0.45 * len(shown) + 2), 4))
            x = np.arange(len(shown))
            active = [f for f in validity if validity[f]]
            for j, form in enumerate(active):
                offset = 0.4 * (j - 0.5 * (len(active)-1))
                heights = [r["ratio_"+form] if r["ratio_"+form] is not None else np.nan for r in shown]
                ax.bar(x + offset, heights, 0.4, label=form)
            ax.axhline(1.0, color="k", lw=0.8)
            ax.set_xticks(x)
            ax.set_xticklabels([f"{r['coefficient']}_{r['variable']}" for r in shown], rotation=60, ha="right",
                               fontsize=8)
            ax.set_ylabel("flexible / rigid"); ax.grid(alpha=0.3, axis="y"); ax.legend(fontsize=8)
            ax.set_title(f"Derivatives, flexible / rigid at V = {V0:g} m/s (q = {q0:.5g} Pa)")
            out.savefig(fig, "derivatives.png", "Flexible / rigid derivatives")
    return d
