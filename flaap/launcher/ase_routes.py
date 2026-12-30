"""General aeroservoelastic route (``model ase``, ZAERO-ASE generality).

Called from :func:`flaap.launcher.ext_routes.route_ase` when :func:`flaap.launcher.ase_spec.is_general` is
true: a builder structure with ``controlN`` surfaces, ``actuatorN`` / ``sensorN`` / ``elementN`` /
``scheduleN`` keys, or one of the newer modes.  The built-in ``section`` / ``goland_flap`` plants with the
original static output feedback keep their code in :mod:`flaap.launcher.ext_routes` (identical results).

Plant (general structure)
    ``build_case(with_controls=True)`` -> GAF table with gust columns -> Roger RFA (``rfa roger``, the
    shared :func:`runner._system` with its fit report) or Karpel minimum state (``rfa minstate``) ->
    :class:`flaap.timedomain.AeroelasticSystem` / :class:`flaap.ase.MinStateSystem` with the actuated
    controls as control inputs and the control-inertia coupling ``M_ctrl`` (from ``control_mass`` /
    ``hinge_inertia`` / ``hinge_static_moment``, the same box lumping as :mod:`flaap.hinge`, rotation
    about the streamwise or the swept hinge axis as ``control_hinge_axis``).
Sensors
    point displacement / rate / acceleration and rotations through the spline (aero-box normal
    displacement incl. control rotation) or at the nearest structural node, stationN loads (mdm / fsm /
    aero), modal coordinates, control deflections, any named plant output.
Control law
    ``elementN`` blocks wired by signal name (:class:`flaap.ase.ControlLaw`), gain-scheduled with V, q or density at
    every speed of every sweep; ``feedback_gains`` is the static short form.
"""
from __future__ import annotations

import re
import time

import numpy as np

from .. import ase as _ASE
from ..errors import InputError
from .builder import density, velocity_range
from .words_spec import label as _label
from .runner import Output, _keep, _num, _plt, jlist, write_curves, write_flutter, write_timehist


# ======================================================================
# helpers
# ======================================================================
def _lst(x):
    if x is None:
        return []
    return list(x) if isinstance(x, (list, tuple)) else [x]


def _per(v: dict, key: str, i: int, n: int):
    """Per-control value of ``key`` (one value for all, or one per actuated control); None if absent."""
    if key not in v or v[key] in (None, "", "none", []):
        return None
    x = [float(a) for a in _lst(v[key])]
    if len(x) == 1:
        return x[0]
    if len(x) != n:
        raise ValueError(f"{key}: one value or one per actuated control ({n}), got {len(x)}")
    return x[i]


def _inertia_of(v: dict, key: str, i: int, n: int, nh: int):
    """Inertia value of the ``i``-th of the ``n`` controls that the actuator turns directly.  With ``nh`` controls in
    ``hinge_dof`` a list starts with theirs; one that stops there gives the others none."""
    x = _lst(v.get(key)) if v.get(key) not in (None, "") else []
    if not nh or len(x) <= 1:
        return _per(v, key, i, n)
    if len(x) not in (nh, nh + n):
        raise ValueError(f"{key}: one value, one per hinge_dof control ({nh}), or these followed by one per other actuated "
                         f"control ({nh + n}), got {len(x)}")
    return float(x[nh + i]) if len(x) > nh else None


def _slope(mesh, modes):
    """Chordwise slope dh/dx per box and mode (as hinge.py / aero_corner_shapes)."""
    xf, xc = mesh.force_point[:, 0], mesh.colloc[:, 0]
    dx = (xc - xf)[:, None]
    same = np.abs(dx) < 1e-9 * max(np.ptp(mesh.corners[:, :, 0]), 1e-12)
    return np.where(same, modes.hx_c, (modes.h_c - modes.h_f) / np.where(same, 1.0, dx))


def _fin(x):
    return x is not None and np.isfinite(x)


def _vtxt(x, Vmax):
    return f"{x:.4g} m/s" if np.isfinite(x) else f"none up to {Vmax:g} m/s"


# ======================================================================
# control-surface inertia coupling
# ======================================================================
def control_inertia(case, act, v: dict, log=print) -> np.ndarray:
    """``M_ctrl`` (ns, n_act): inertial force on the structural modes per unit control acceleration.

    Box lumping of :func:`flaap.hinge.box_hinge_moments` (mass spread by area, ``S = m d``,
    ``I = m (d^2 + c^2/12)``, ``hinge_inertia`` / ``hinge_static_moment`` replace them) and the coupling of
    :func:`flaap.hinge.hinge_matrices`: ``M_qd = -sum_j [g_j S_j h_j(x_hinge) + g_j I_j dh_j/dx]`` with
    ``g_j`` the box rotation per unit input (control gain, x cos(sweep) for ``control_hinge_axis hinge``)."""
    from ..aero.gaf import control_aero_mode
    from ..hinge import HingeSpec, box_hinge_moments
    from .builder import control_links
    ns = len(case.names)
    nact = len(act)
    nh = len(case.extra.get("hinge", []))
    Mc = np.zeros((ns, nact))
    if not act:
        return Mc
    keys = ("control_mass", "hinge_inertia", "hinge_static_moment")
    if not any(v.get(k) not in (None, "", "none", []) for k in keys):
        log("control inertia: none of control_mass / hinge_inertia / hinge_static_moment given -> M_ctrl = 0 "
            "(the control acceleration does not load the structure)")
        return Mc
    mesh = case.mesh
    axis = str(v.get("control_hinge_axis", "streamwise"))
    sm = case.modes.select(list(range(ns)))
    slope = _slope(mesh, sm)
    xf = mesh.force_point[:, 0]
    links = dict(control_links(v))
    boxes = [[] for _ in act]
    for a, c in enumerate(act):
        parts = [(c, 1.0)] if c in mesh.control else links.get(c, [])
        mass, inertia, stat = (_inertia_of(v, k, a, nact, nh) for k in keys)
        if mass is None and inertia is None and stat is None:
            continue
        for p, gl in parts:
            g = -control_aero_mode(mesh, p, axis).hx_c[:, 0] * gl
            on = np.isfinite(mesh.control[p])
            if mass is None and inertia is None:          # static moment only: no rotary inertia
                frac = np.where(on, mesh.area, 0.0)
                frac = frac / frac.sum()
                S, I = stat * frac, np.zeros(mesh.n)
            else:
                S, I = box_hinge_moments(mesh, p, HingeSpec(p, inertia=inertia, mass=mass, static_moment=stat))
            xh = np.nan_to_num(mesh.control[p])
            hh = sm.h_f + (xh - xf)[:, None] * slope
            boxes[a].append((xh, g * S, g * I))
            Mc[:, a] += -((g * S)[:, None] * hh + (g * I)[:, None] * slope).sum(axis=0)
            log(f"control inertia {p}" + (f" (part of {c}, gain {gl:g})" if p != c else "")
                + f": S = {float((S * np.abs(g)).sum()):.4g} kg m, I = {float((I * g * g).sum()):.4g} kg m^2 "
                  f"about the {'swept hinge' if axis == 'hinge' else 'streamwise hinge'} axis")
    mesh.control_inertia = boxes                                    # station loads per unit control acceleration
    return Mc


# ======================================================================
# sensors
# ======================================================================
def _lagrange(s, x, dx=False):
    """Weights of the Lagrange polynomial through abscissae ``s`` at ``x`` (or of its derivative)."""
    m = len(s)
    w = np.zeros(m)
    for i in range(m):
        o = [k for k in range(m) if k != i]
        den = np.prod([s[i] - s[k] for k in o])
        if not dx:
            w[i] = np.prod([x - s[k] for k in o]) / den
        else:
            w[i] = sum(np.prod([x - s[k] for k in o if k != l]) for l in o) / den
    return w


def spline_sensor_row(case, nm_cols: int, P, quantity: str, vec, require_normal: bool = True):
    """Row (nm_cols,) of a point sensor through the aero boxes: ``quantity='disp'`` -> displacement of
    point ``P`` along ``vec`` (normal displacement x (n . vec)); ``'rot'`` -> rotation about the unit
    ``vec``, ``theta = (dh/ds) e_x - (dh/dx) t_s`` with ``t_s = (0, n_z, -n_y)`` the in-plane spanwise
    unit vector (right-hand rule; flat wing: ``theta_y = -dh/dx`` = nose-up pitch).  ``vec = 'normal'``
    is the local surface normal.  Columns are all aero-mode columns (structural modes, then the controls),
    so the control rotation is included.

    The structural columns are the splined mode shapes, which are smooth across the surface: the value and
    the spanwise slope at ``P`` come from a cubic through the four box strips of the same chord row nearest
    ``P`` (after moving each strip value to the chord position of ``P`` with its box slope).  The control
    columns step at the hinge and edges, so they keep the nearest-strip value with the same control
    membership (linear in span).  The earlier linear strip interpolation was 2-5 % off at mid-span for
    the higher bending modes (0.5 m strips on the Goland wing); the cubic is within 0.5 % of the FE shape
    functions there.  ``require_normal=False`` skips the ``|n . vec| >= 0.9`` check (the node sensor only
    wants the control columns)."""
    mesh, md = case.mesh, case.modes
    P = np.asarray(P, float)
    from .ase_elements import hinge_index
    hinge = set(hinge_index(case).values())                      # these step at the hinge like the control columns
    smooth = [i for i in range(min(len(case.names), nm_cols)) if i not in hinge]
    slope = _slope(mesh, md)[:, :nm_cols]
    hf = md.h_f[:, :nm_cols]
    xf = mesh.force_point[:, 0]
    j = int(np.argmin(np.linalg.norm(mesh.center - P, axis=1)))
    n = mesh.normal[j]
    ts = np.array([0.0, n[2], -n[1]])
    h_at = lambda i: hf[i] + (P[0] - xf[i]) * slope[i]           # noqa: E731
    hj = h_at(j)
    dhds = np.zeros(nm_cols)
    h = hj
    row_j = (mesh.surface_id == mesh.surface_id[j]) & (mesh.chord_index == mesh.chord_index[j])
    cand = np.nonzero(row_j & (np.abs(mesh.strip_id - mesh.strip_id[j]) == 1))[0]
    if cand.size:
        memb = lambda i: tuple(bool(np.isfinite(x[i])) for x in mesh.control.values())   # noqa: E731
        side = np.sign((P - mesh.center[j]) @ ts)
        score = [(memb(k) == memb(j), np.sign((mesh.center[k] - mesh.center[j]) @ ts) == side) for k in cand]
        k = int(cand[max(range(cand.size), key=lambda i: score[i])])
        sj, sk = mesh.center[j] @ ts, mesh.center[k] @ ts
        if abs(sk - sj) > 1e-12:
            dhds = (h_at(k) - hj) / (sk - sj)
            h = hj + (P @ ts - sj) * dhds
    if smooth:                                                   # structural columns: cubic across the strips
        rows = np.nonzero(row_j)[0]
        sa = mesh.center[rows] @ ts
        o = np.argsort(sa)
        rows, sa = rows[o], sa[o]
        keep = np.r_[True, np.diff(sa) > 1e-9 * max(np.ptp(sa), 1e-12)]
        rows, sa = rows[keep], sa[keep]
        if rows.size >= 3:
            sP = float(P @ ts)
            i0 = int(np.searchsorted(sa, sP))
            lo = int(np.clip(i0 - 2, 0, rows.size - min(4, rows.size)))
            sel = slice(lo, lo + min(4, rows.size))
            H = np.array([h_at(i)[smooth] for i in rows[sel]])
            h = np.array(h, float)
            h[smooth] = _lagrange(sa[sel], sP) @ H
            dhds[smooth] = _lagrange(sa[sel], sP, dx=True) @ H
    if isinstance(vec, str):
        if vec != "normal":
            raise ValueError(f"sensor direction {vec!r}: use x, y, z components or 'normal'")
        vec = n
    vec = np.asarray(vec, float)
    if quantity == "disp":
        nd = float(n @ vec)
        if require_normal and abs(nd) < 0.9:
            raise ValueError(f"sensor direction {np.round(vec, 3).tolist()} is not normal to the lifting surface at the "
                             f"point (n = {np.round(n, 3).tolist()}); the spline carries the normal displacement "
                             "only - use dir=normal (the local surface normal) or method=node for in-plane "
                             "directions")
        return nd * h
    return vec[0] * dhds - (vec @ ts) * slope[j]


def node_sensor_row(modal, ns: int, P, quantity: str, vec):
    """Row (ns,) at the nearest structural node: ``vec . (T + R x (P - node))`` or ``vec . R``."""
    nodes = np.asarray(modal.nodes, float)
    sh = np.asarray(modal.shapes, float)
    if sh.shape[2] < ns:
        raise ValueError("method=node: the modal model has fewer shapes than structural modes")
    i = int(np.argmin(np.linalg.norm(nodes - np.asarray(P, float), axis=1)))
    T, R = sh[i, :3, :ns], sh[i, 3:6, :ns]
    vec = np.asarray(vec, float)
    if quantity == "disp":
        r = np.asarray(P, float) - nodes[i]
        return vec @ T + np.cross(r, vec) @ R
    return vec @ R


def build_sensors(spec_list, case, ns: int, act, labels_have, load_suffix):
    """Sensor objects of the parsed ``sensorN`` specs (general plant).  ``act``: the controls that are control modes; a
    ``control`` sensor on a ``hinge_dof`` control reads the rotation of the surface."""
    from ..ase import Sensor, SignalSensor
    from .ase_elements import hinge_index
    hinge = hinge_index(case) if case is not None else {}
    kinds = ("disp", "rate", "acc")
    out = []
    for d in spec_list:
        k, nm, g = d["kind"], d["name"], d["gain"]
        if k in ("disp", "rate", "acc", "rot", "rot_rate", "rot_acc"):
            q = "rot" if k.startswith("rot") else "disp"
            vec = d["axis"] if q == "rot" else d["dir"]
            if d.get("node") is not None:             # node=ID: that grid's own motion (translation or rotation)
                from ..nodal_loads import node_ids
                from ..transient import find_node
                sh = np.asarray(case.modal.shapes, float)
                if sh.ndim != 3 or sh.shape[1] < 6 or sh.shape[2] < ns:
                    raise InputError(f"{d['key']}: node={d['node']} needs the six-component node shapes of all {ns} "
                                     "structural modes, which this structure does not have", field_name=d["key"],
                                     hint="Give the point instead: at=x,y,z")
                j = find_node(case.modal.nodes, node_ids(case), d["node"])
                row = np.asarray(vec, float) @ (sh[j, 3:6, :ns] if q == "rot" else sh[j, :3, :ns])
                out.append(Sensor(nm, row, kinds[d["deriv"]], None, g))
            elif d["method"] == "spline":
                row = spline_sensor_row(case, ns + len(act), d["at"], q, vec)
                out.append(Sensor(nm, row[:ns], kinds[d["deriv"]], row[ns:], g))
            else:                                     # nearest node + the control rotation of the surface there
                row = spline_sensor_row(case, ns + len(act), d["at"], q, vec, require_normal=False)
                own = [i for i in range(ns) if i not in hinge.values()]
                row[own] = node_sensor_row(case.modal, len(own), d["at"], q, vec)
                out.append(Sensor(nm, row[:ns], kinds[d["deriv"]], row[ns:] if np.any(row[ns:]) else None, g))
        elif k == "load":
            sig = f"{d['station']}.{d['comp']}" + load_suffix(d["method"])
            if sig not in labels_have:
                raise ValueError(f"sensor {nm}: load {sig} is not available")
            out.append(SignalSensor(nm, sig, g))
        elif k.startswith("modal"):
            if d["mode"] > ns:
                raise ValueError(f"sensor {nm}: mode {d['mode']} > {ns} structural modes")
            phi = np.zeros(ns)
            phi[d["mode"] - 1] = 1.0
            out.append(Sensor(nm, phi, kinds[d["deriv"]], None, g))
        elif k.startswith("control"):
            c = d["control"]
            if c not in act and c not in hinge:
                raise ValueError(f"sensor {nm}: control {c!r} is not actuated ({', '.join([*act, *hinge])})")
            phi, pc = np.zeros(ns), np.zeros(len(act))
            if c in hinge:
                phi[hinge[c]] = 1.0
            else:
                pc[act.index(c)] = 1.0
            out.append(Sensor(nm, phi, kinds[d["deriv"]], pc if len(act) else None, g))
        else:
            out.append(SignalSensor(nm, d["signal"], g))
    return out


def build_effectors(out: Output, v: dict, case, stations, act) -> dict:
    """``{name: flaap.ase.ForceEffector}`` of the ``effectorN`` rows that have an actuator (``act``).  ``feed`` holds the
    loads by summation of forces at ``stations`` (labels ``<station>.<component>``)."""
    from ..ase import ForceEffector
    from ..errors import InputError
    from ..loads import nodal_load_matrix
    from ..nodal_loads import node_ids
    from ..notices import warn
    from ..transient import direction_vector, find_node, static_share
    from .ase_spec import effector_specs
    from .transient_routes import _row_error
    res = {}
    ns = len(case.names)
    shapes = getattr(case.modal, "shapes", None)
    nodes = np.asarray(getattr(case.modal, "nodes", np.zeros((0, 3))), float)
    half = bool(getattr(case.mesh, "symmetry", 0))
    for e in effector_specs(v):
        if e["name"] not in act:
            out.log(f"force effector {e['name']}: no actuator drives it, not used")
            continue
        b, nodal, feed, text = np.zeros(ns), [], {}, []
        for d in e["rows"]:
            if "modal" in d:
                if len(d["modal"]) != ns:
                    raise InputError(f"{d['key']}: modal= has {len(d['modal'])} values, but the model has {ns} structural "
                                     f"modes ({', '.join(case.names)})", field_name=d["key"], hint=
                                     f"Give {ns} values, 0 for the modes without a load.")
                b += d["amp"] * np.asarray(d["modal"], float)
                text.append("generalized loads on the modes")
                continue
            if shapes is None:
                raise InputError(f"{d['key']}: this structure has no node shapes, so a force at a node cannot be applied",
                                 field_name=d["key"], hint="Give the load on each mode instead: modal=p1,p2,...")
            try:
                j = find_node(nodes, node_ids(case), d.get("node"), d.get("at"))
                p = d["amp"] * direction_vector(d.get("dof"), d.get("dir"), d.get("mdir"))
            except ValueError as exc:
                raise _row_error(d["key"], exc) from None
            g = np.asarray(shapes[j], float).T @ p
            b[:g.size] += g
            nodal.append((j, p))
            for st in stations:
                for lab, r in zip(st.labels, nodal_load_matrix(nodes, st)[:, 6 * j:6 * j + 6] @ p):
                    feed[lab] = feed.get(lab, 0.0) + float(r)
            text.append(f"node {int(node_ids(case)[j])} at ({', '.join(f'{x:.4g}' for x in nodes[j])}) m, "
                        f"[{', '.join(f'{x:.4g}' for x in p)}]")
            if half and abs(nodes[j, 1]) < 1e-6 * max(np.ptp(nodes[:, 1]), 1e-9):
                warn(f"The force effector {e['name']} acts in the plane of symmetry. The model is one half of the aircraft, so "
                     "its output is the force on this half: half of that of the real device.")
        if not np.any(np.abs(b) > 0):
            raise InputError(f"{e['rows'][0]['key']}: the force effector {e['name']} moves none of the {ns} structural modes "
                             "(a clamped node, or a direction the modes do not have)", field_name=e["rows"][0]["key"],
                             hint="Choose another node or direction.")
        res[e["name"]] = ForceEffector(b, nodal, e["unit"], feed)
        out.log(f"force effector {e['name']}" + (f" [{e['unit']}]" if e["unit"] else "") + ": " + "; ".join(text))
    on = [c for c, f in res.items() if f.nodal]
    if on:
        from .response import net_mass
        share = static_share(getattr(case.modal, "fe", None), int(getattr(case.modal, "n_rigid", 0) or 0), case.K,
                             [res[c].nodal for c in on], np.stack([res[c].b for c in on], axis=1), net_mass(case))
        for c, x in zip(on, share or []):
            if x is None:
                continue
            out.summary.setdefault("effector_static_completeness", {})[c] = _num(x)
            if x < 0.9:
                warn(f"The modes of the model carry {100 * x:.0f} % of the static deflection energy under the force effector "
                     f"{c}: its local deflection, and a sensor next to it, are underestimated. Use more modes.")
    return res


# ======================================================================
# plants
# ======================================================================
def _builtin_plant(out: Output, v: dict):
    """section / goland_flap reached through the general path (new mode or elementN)."""
    from ..ase import Actuator, Sensor, beam_sensor
    from .ext_routes import _plant, _plant_case
    sysm, rho, info = _plant(v, "control")
    wa = 2 * np.pi * float(v["actuator_frequency"])
    za = float(v.get("actuator_damping", 0.7))
    if v["structure"] == "section":
        act = [Actuator.second_order("beta", wa, za)]
        lib = {"pitch": Sensor("pitch", [0.0, 1.0], "disp"), "pitch_rate": Sensor("pitch_rate", [0.0, 1.0], "rate"),
               "plunge": Sensor("plunge", [1.0, 0.0], "disp"), "plunge_rate": Sensor("plunge_rate", [1.0, 0.0], "rate")}
        return dict(sysm=sysm, rho=rho, acts=act, lib=lib, table=None, loads=[], name=info["name"], info=info)
    from ..loads import MonitorStation, modal_load_matrices, station_output_group
    from ..models.goland import SPAN, X_EA
    g = info["g"]
    st = [MonitorStation("root", [0.0, 0.01, 0.0], [0.0, 1.0, 0.0], ("Fz", "Mx", "My"))]
    station_output_group(sysm, g["table"], g["mesh"], g["modal"], st, "fsm")
    Tk = modal_load_matrices(g["modal"], st[0])[1][:, :sysm.ns]
    lib = {"root_bending": Sensor("root_bending", Tk[1], "disp"),
           "tip_accel": beam_sensor(g["modal"], X_EA, 0.95 * SPAN, X_EA, "acc", "tip_accel")}
    _plant_case(out, v, info)
    return dict(sysm=sysm, rho=rho, acts=[Actuator.second_order("flap", wa, za)], lib=lib, table=g["table"],
                loads=["root.Fz", "root.Mx", "root.My"], name=info["name"], info=info)


def _rfa_gate(out: Output, v: dict, r) -> None:
    """Refuse a plant whose rational approximation of the GAFs is poor (``rfa_max_error``, default 0.10; 0 = warn only).

    The gate reads the relative Frobenius fit error of Q (and of the gust column for the modes that use it); the
    values are in the summary either way.  A poor fit moves the closed-loop flutter speed and the margins, so the
    run must not go on with it unnoticed."""
    tol = float(v.get("rfa_max_error", 0.10))
    gust = str(v.get("mode")) in ("gla", "turbulence", "matched_filter")
    errs = [("the GAF matrices Q(k)", float(r.fit_error))]
    if gust:
        errs.append(("the gust column Q_g(k)", float(getattr(r, "fit_error_gust", np.nan))))
    for what, e in errs:
        if not np.isfinite(e) or tol <= 0 or e <= tol:
            if np.isfinite(e) and e > RFA_ASE_WARN:
                out.log(f"  warning: RFA fit error of {what} is {e:.3f} (> {RFA_ASE_WARN}); check against the p-k method")
            continue
        msg = (f"the rational approximation (rfa {v.get('rfa', 'roger')}, nlag {v.get('nlag', 4)}) fits {what} with a "
               f"relative error {e:.3f} > rfa_max_error {tol:g}: the closed-loop poles and margins would rest on a "
               "poor model.  Raise nlag, use rfa minstate, give a denser k_list / larger kmax, or set rfa_max_error 0 "
               "to accept the fit with a warning")
        out.summary["rfa_gate"] = "failed"
        raise ValueError(msg)
    out.summary["rfa_gate"] = "passed" if tol > 0 else "off"
    if "rfa_fit_limit" not in out.summary:           # minimum-state fit: same keys and warning as the Roger fit
        from ..notices import warn
        from . import words_spec as W
        e = float(r.fit_error)
        out.summary["rfa_fit_limit"] = RFA_ASE_WARN
        out.summary["rfa_fit_ok"] = bool(np.isfinite(e) and e <= RFA_ASE_WARN)
        if e > RFA_ASE_WARN:
            warn(f"The rational-function fit of the aerodynamics is poor: relative error {e:.3f} (limit {RFA_ASE_WARN}). "
                 "The control-loop result rests on that approximation, so treat it as not final. Try a larger "
                 f"{W.label('nlag').lower()}, a denser reduced-frequency list or a smaller {W.label('kmax').lower()}.")


RFA_ASE_WARN = 0.05


def _general_plant(out: Output, v: dict, base, elems):
    from ..ase import Actuator, MinStateSystem
    from . import response_elements
    from .nonlinear_spec import RESPONSE_MODES
    from .ase_elements import hinge_index, hinge_springs, surface_group
    from .ase_spec import actuator_specs, effector_specs
    from .builder import build_case
    from .runner import _stations, _system, gaf_table, write_aero_mesh, write_modes
    case = build_case(v, base, with_controls=True, log=out.log)
    ns = len(case.names)
    hinged = list(hinge_index(case))
    forces = [e["name"] for e in effector_specs(v)]              # actuators that push instead of turning a surface
    known = list(case.controls) + hinged + forces
    if not known:
        raise ValueError(f"structure {v['structure']}: no control surface (controlN) to actuate")
    both = [c for c in forces if c in case.controls or c in hinged]
    if both:
        raise ValueError(f"effectorN: {', '.join(both)} is the name of a control of the model; give the effector another name")
    aspecs = actuator_specs(v)
    if aspecs:
        act = [d["control"] for d in aspecs]
    elif elems:
        act = [o[:-4] for d in elems for o in d["outputs"] if o.endswith("_cmd")]
    else:
        act = (list(case.controls) or hinged) + forces
    bad = [c for c in act if c not in known]
    if bad:
        raise ValueError(f"actuated control(s) {bad} are not controls of the model ({', '.join(known)})")
    direct = [c for c in act if c not in hinged and c not in forces]                 # turned by the actuator itself: control modes
    turned = case.modes.select([ns + case.controls.index(c) for c in direct])
    # the elements enter the time responses only; residual vectors may change the mode set
    nl = response_elements.setup(out, v, case) if v.get("mode") in RESPONSE_MODES["ase"] else None
    ns = len(case.names)
    case.modes = case.modes.select(list(range(ns))) + turned if direct else case.modes.select(list(range(ns)))
    case.controls = list(direct)
    springs = hinge_springs(case, act)
    for c in springs:
        out.log(f"actuator {c} turns the surface through its hinge spring ({springs[c][1]:.6g} N m/rad)")
    st = _stations(v)
    effs = build_effectors(out, v, case, st or [], act)
    write_modes(out, case)
    write_aero_mesh(out, case)
    tab = gaf_table(out, case, keep_cp=True)
    fd, zd = float(v["actuator_frequency"]), float(v.get("actuator_damping", 0.7))
    acts = []
    for c in act:
        d = next((d for d in aspecs if d["control"] == c), None)
        if d is None:
            acts.append(Actuator.second_order(c, 2 * np.pi * fd, zd))
            out.log(f"actuator {c}: 2nd order, {fd:g} Hz, zeta {zd:g} (actuator_frequency / actuator_damping)")
        else:
            acts.append(Actuator(c, np.asarray(d["num"], float), np.asarray(d["den"], float)))
            out.log(f"actuator {c} ({d['key']}): {d['text']}")
        if c in effs:
            acts[-1].unit = effs[c].unit
    Mc = control_inertia(case, direct, v, out.log)
    rfa = str(v.get("rfa", "roger")).lower()
    nlag = int(v.get("nlag", 4))
    if rfa == "minstate":
        t0 = time.perf_counter()
        sysm = MinStateSystem(case.M, case.K, tab, nlag, C=case.C(), n_ctrl=len(direct), M_ctrl=Mc,
                              names=case.names + direct)
        r = sysm.rfa
        nm = ns + len(direct)
        out.summary.update({"rfa": "minstate", "rfa_fit_error": _num(r.fit_error),
                            "rfa_fit_error_gust": _num(r.fit_error_gust),
                            "aero_states_roger_equivalent": int(nlag * nm)})
        out.log(f"minimum-state RFA (Karpel): {r.nlag} lag roots (Roger with {nlag} lags: {nlag * nm} "
                f"states); misfit {r.fit_error:.4f}, gust column {r.fit_error_gust:.4f} "
                f"({time.perf_counter() - t0:.1f} s)")
    else:
        sysm = _system(case, tab, len(direct), out)
        sysm.M_ctrl = Mc
        out.summary["rfa"] = "roger"
    _rfa_gate(out, v, sysm.rfa)
    rho = density(v)
    Vr = float(velocity_range(v)[-1])
    n_aero = sysm.state_space(Vr, rho, gust=True, outputs=False).A.shape[0] - 2 * ns
    out.summary["aero_states"] = int(n_aero)
    out.log(f"plant state count: {2 * ns} structural + {n_aero} aerodynamic lag states ({rfa})")
    fe = getattr(case.modal, "fe", None)
    loads = []
    want = {d["method"] for d in _sensor_list(v) if d["kind"] == "load"}
    nm = None
    if st:
        from ..loads import station_output_group
        from ..loads_net import OTHER_MASS_HINT, other_surface_mass
        from .response import net_mass
        nm = net_mass(case)                               # a deck: mass and stiffness of its grids
        if fe is not None or nm is not None:
            groups = station_output_group(sysm, tab, case.mesh, case.modal, st, "both" if nl is None else "fsm", nm=nm)
            if nl is None:
                loads += [f"{l}.{m}" for s in st for l in s.labels for m in ("fsm", "mdm")]
            else:                                  # the mode displacement method takes the nominal element stiffness
                for g in groups:
                    g.labels = [f"{l}.fsm" for l in g.labels]
                    loads += g.labels
        if fe is None or "aero" in want:
            station_output_group(sysm, tab, case.mesh, case.modal, st, "aero")
            loads += [f"{l}.aero" for s in st for l in s.labels]
        if fe is None and nm is None:
            out.log("stations: the modal model has no FE matrices -> aerodynamic station loads only (.aero)")
        for s in st if nm is not None else ():
            t = other_surface_mass(case, nm, s)
            if t:
                out.log("  warning: " + t + OTHER_MASS_HINT)
    for f in effs.values():                             # the direct part of the summation of forces beyond each cut
        f.feed = {f"{l}.fsm": x for l, x in f.feed.items() if x}
    hidden = [c for c, f in effs.items() if not f.nodal]
    if hidden and any(l.endswith(".fsm") for l in loads):
        loads = [l for l in loads if not l.endswith(".fsm")]
        out.log(f"station loads by summation of forces (.fsm): left out, {', '.join(hidden)} names no nodes (modal=)")
    rot = surface_group(case)
    if rot is not None:
        sysm.add_output(rot)
    return dict(nl=nl, hinges=springs, effectors=effs, direct=direct, surfaces=[] if rot is None else list(rot.labels),
                sysm=sysm, rho=density(v), acts=acts, act=act, table=tab, loads=loads, case=case, fe=fe, net_mass=nm,
                name=f"{v['structure']} + {', '.join(act)}")


def _sensor_list(v):
    from .ase_spec import sensor_specs
    return sensor_specs(v)


# ======================================================================
# controller
# ======================================================================
def _controller(out: Output, v: dict, base, elems, sensor_names, plant_outputs, cmds):
    """(controller or None, extra SignalSensors for plant signals read by elements, description)."""
    from ..ase import ControlLaw, SignalSensor, gain, rename
    from .ase_spec import element_block, law_element, schedule_specs
    if elems:
        produced = {o for d in elems for o in d["outputs"]}
        blocks, extra, nonlinear = {}, {}, []
        for d in elems:
            b = element_block(d, base, v.get("ss_file"))
            ren = {s: f"sig:{s}" for s in b.inputs if s not in sensor_names and s not in produced}
            for s, t in ren.items():
                extra[t] = SignalSensor(t, s, 1.0)
            e = law_element(d)
            if e is None:
                blocks[d["name"]] = rename(b, inputs=ren) if ren else b
            else:
                e.inputs = [ren.get(s, s) for s in e.inputs]
                nonlinear.append(e)
        law = ControlLaw(blocks, schedule_specs(v), nonlinear=nonlinear)
        miss = [c for c in cmds if c not in law.outputs]
        for c in miss:
            out.log(f"  warning: actuator command {c} is not produced by any element (held at zero)")
        desc = ("control law: " + ", ".join(f"{d['name']} ({d['type']})" for d in elems)
                + (f"; {len(law.schedules)} scheduled with the flight point" if law.schedules else "")
                + f"; from {', '.join(law.inputs)} to {', '.join(law.outputs)}")
        return law, list(extra.values()), desc
    if v.get("feedback_gains") in (None, "", []):
        return None, [], "no control law (open loop only)"
    sel = [str(s) for s in _lst(v.get("sensors"))] or list(sensor_names)
    bad = [s for s in sel if s not in sensor_names]
    if bad:
        raise ValueError(f"sensors {bad} are not defined ({', '.join(sensor_names)})")
    K = np.atleast_1d(np.asarray(_lst(v["feedback_gains"]), float))
    if K.size != len(sel) * len(cmds):
        raise ValueError(f"feedback_gains has {K.size} values; {len(cmds)} actuator(s) x {len(sel)} sensor(s) "
                         "expected (row-major)")
    return gain(K.reshape(len(cmds), len(sel)), sel, cmds), [], \
        f"static output feedback {cmds} = K {sel}, K = {K.reshape(len(cmds), len(sel)).tolist()}"


# ======================================================================
# route
# ======================================================================
def route_ase_general(out: Output, v: dict, base):
    from .ase_elements import models
    from .ase_spec import ASE_DEFAULTS_GENERAL, NL_PLANTS, element_specs, sensor_specs
    from .specs import BASE_DEFAULTS
    v = dict(v)
    elems = element_specs(v)
    builtin = str(v.get("structure")) in NL_PLANTS
    if builtin:
        from .ext_routes import _defaults
        given = "sensors" in v
        skip_fb = v.get("mode") == "synthesis" and "feedback_gains" not in v   # the controller is the result
        if skip_fb:
            v["feedback_gains"] = []
        v = _defaults(out, v, "ase")
        if skip_fb:
            v.pop("feedback_gains", None)
        out.stage("Plant model")
        P = _builtin_plant(out, v)
        if elems and not given:
            sensors = list(P["lib"].values())
        else:
            names = [str(s) for s in _lst(v["sensors"])]
            bad = [s for s in names if s not in P["lib"]]
            if bad:
                raise ValueError(f"unknown sensor(s) {bad} for structure {v['structure']}; choose from {list(P['lib'])}")
            sensors = [P["lib"][s] for s in names]
    else:
        for k, d in BASE_DEFAULTS.items():
            if k != "structure":
                v.setdefault(k, d)
        for k, d in ASE_DEFAULTS_GENERAL.items():
            v.setdefault(k, d)
        v.setdefault("actuator_frequency", 20.0)
        v.setdefault("actuator_damping", 0.7)
        P = _general_plant(out, v, base, elems)
        sysm = P["sysm"]
        ns = sysm.ns
        have = set(P["loads"])
        fe = P["fe"]

        def suffix(m):
            m = m or (("mdm" if P["nl"] is None else "fsm") if fe is not None else "aero")
            if m == "mdm" and P["nl"] is not None:
                raise ValueError("load sensor method=mdm takes the internal load from the nominal stiffness, which the "
                                 "nonlinear elements do not have: use method=fsm")
            if m in ("mdm", "fsm") and fe is None and P["net_mass"] is None:
                raise ValueError(f"load sensor method={m} needs the FE matrices of the structure (not available); "
                                 "use method=aero")
            return f".{m}"
        sensors = build_sensors(sensor_specs(v), P["case"], ns, P["direct"], have, suffix)
    sysm, rho, acts = P["sysm"], P["rho"], P["acts"]
    cmds = [a.cmd for a in acts]
    snames = [s.name for s in sensors]
    if v.get("mode") == "synthesis":
        ctl, extra, desc = None, [], "designed in this run (mode synthesis)"
    else:
        ctl, extra, desc = _controller(out, v, base, elems, snames, P["loads"], cmds)
    ase, nle = models(P, sensors + extra, rho)
    if "velocities" not in v:
        out.log("velocities not given: 10 .. 300 m/s (146 points)")
    Vs = velocity_range(v)
    if v.get("velocity") is None:
        v["velocity"] = float(Vs[len(Vs) // 2])
        out.log(f"velocity not given: {v['velocity']:g} m/s (middle of the sweep)")
    out.log(f"plant: {P['name']}; rho = {rho:.5g} kg/m^3; {sysm.ns} structural modes, actuators "
            + ", ".join(f"{a.name} (order {a.order})" for a in acts))
    out.log("sensors: " + ", ".join(snames) + (f"; plant signals read by the law: {[s.signal for s in extra]}"
                                               if extra else ""))
    out.log(desc)
    out.summary.update({"plant": P["name"], "rho": _num(rho), "sensors": snames,
                        "actuators": [a.name for a in acts], "control_law": desc})
    if not builtin:
        out.summary["actuator_orders"] = [a.order for a in acts]
    _keep(out, "ase", (ase, ctl, sysm, rho, v))
    mode = v["mode"]
    plots = v.get("plots", True)
    ctx = dict(out=out, v=v, ase=ase, ctl=ctl, Vs=Vs, P=P, plots=plots, cmds=cmds, sensors=snames, base=base, nle=nle)
    fn = {"flutter_suppression": _m_flutter, "margins": _m_margins, "mimo_margins": _m_mimo, "gla": _m_gla,
          "turbulence": _m_turbulence, "response": _m_response, "statespace": _m_statespace,
          "flutter_freq": _m_flutter_freq}.get(mode)
    if mode == "synthesis":
        from .synthesis_routes import _m_synthesis as fn
    elif mode in ("force", "matched_filter"):
        from . import ase_loads
        fn = {"force": ase_loads.m_force, "matched_filter": ase_loads.m_matched_filter}[mode]
    if fn is None:
        raise ValueError(f"unknown ase mode {mode!r}")
    out.stage("Control-loop analysis")
    fn(**ctx)


# ======================================================================
# modes
# ======================================================================
def _vf(ase, Vs, ctl, n=85, slow_L=None):
    """``(V, how)`` of :meth:`flaap.ase.ASEModel.flutter_onset` over the sweep ``Vs``."""
    return ase.flutter_onset((float(Vs[0]), float(Vs[-1])), ctl, n=n, **({"slow_L": slow_L} if slow_L else {}))


def at_start_note(V0) -> str:
    """The note of a loop that is already unstable at the first speed of the sweep."""
    return (f"unstable already at the first speed of the sweep ({V0:g} m/s): the onset lies below it; start the "
            "velocities lower to find it")


def _vf_summary(out, ase, Vs, ctl, n=85, slow_L=None):
    """``V_f_open`` / ``V_f_closed`` (+ notes) of the sweep.  A loop that is unstable at the first speed has that
    speed, ``V_f_<loop>_at_start`` true and a note (it is not "no instability"); slow rigid-body roots that never
    turn stable are left out of the criterion and named in ``V_f_<loop>_slow_roots``."""
    (vo, ho) = _vf(ase, Vs, None, n, slow_L)
    (vc, hc) = _vf(ase, Vs, ctl, n, slow_L) if ctl is not None else (vo, ho)
    out.summary.update({"V_f_open": _num(vo), "V_f_closed": _num(vc)})
    Vmin, Vmax = float(Vs[0]), float(Vs[-1])
    txt = {}
    for key, x, how in (("open", vo, ho), ("closed", vc, hc)):
        if how == "at_start":
            out.summary[f"V_f_{key}_at_start"] = True
            out.summary[f"V_f_{key}_note"] = at_start_note(Vmin)
            txt[key] = f"unstable already at the first speed {Vmin:g} m/s"
        else:
            if not np.isfinite(x):
                out.summary[f"V_f_{key}_note"] = f"none up to {Vmax:g} m/s"
            txt[key] = _vtxt(x, Vmax)
        if how == "slow_roots":
            L = slow_L or _ASE.SLOW_L
            out.summary[f"V_f_{key}_slow_roots"] = (
                f"slow growing root(s) (|lambda| <= {SLOW_ROOT:g} V / {L:g} m: a rigid-body drift, time to double of "
                "minutes) are left out of the instability speed, as in the turbulence loads")
    out.log(f"flutter speed open loop {txt['open']}, closed loop {txt['closed']}")
    return vo, vc


def _add_onset(out, ase, res, V, ctl, key):
    """:meth:`flaap.ase.ASEModel.add_state_space_onset` with the at-start flag of :func:`_vf_summary`."""
    return ase.add_state_space_onset(res, V, ctl, at_start=bool(out.summary.get(f"V_f_{key}_at_start")))


def _m_flutter(out, v, ase, ctl, Vs, P, plots, **_):
    from .ext_routes import _plot_rootlocus
    t0 = time.perf_counter()
    r_ol = ase.flutter(Vs, None)
    r_cl = ase.flutter(Vs, ctl)
    vo, vc = _vf_summary(out, ase, Vs, ctl, n=97)
    out.log(f"open / closed loop p-method: {time.perf_counter() - t0:.1f} s")
    _add_onset(out, ase, r_ol, vo, None, "open")
    if ctl is not None:
        _add_onset(out, ase, r_cl, vc, ctl, "closed")
    write_flutter(out, r_ol, None, "open", "Open loop (actuators locked)")
    write_flutter(out, r_cl, None, "closed", "Closed loop")
    from .ext_routes import _vf_criterion, _vf_increase
    _vf_criterion(out, r_ol, r_cl)
    txt = _vf_increase(out, vo, vc, r_ol, r_cl)
    if "increase_note" in out.summary:
        out.log(txt)
    if plots:
        _plot_rootlocus(out, r_ol, r_cl)


def _margins_row(m):
    return {"P": int(m.P), "N_ccw": int(m.N_ccw), "nyquist_stable": bool(m.nyquist_stable),
            "closed_loop_stable": None if m.closed_loop_stable is None else bool(m.closed_loop_stable),
            "gm_upper_db": _num(m.gm_upper_db), "gm_lower_db": _num(m.gm_lower_db), "w_gm": _num(m.w_gm),
            "pm_deg": _num(m.pm), "w_pm": _num(m.w_pm)}


def _cuts(v, cmds):
    return [str(c) for c in _lst(v.get("loop_cut"))] or list(cmds)


def _margin_method(out, v, ase, P, V):
    """``margins_method``: switches the margins of ``ase`` to the tabulated GAFs (:mod:`flaap.ase_direct`)."""
    how = str(v.get("margins_method", "rfa")).lower()
    out.summary["margins_method"] = how
    if how != "direct":
        return
    if P["table"] is None:
        raise InputError("margins_method direct needs the tabulated aerodynamic forces: the built-in section has none",
                         field_name="margins_method", hint="margins_method rfa")
    from ..ase_direct import DirectLoop
    ase.direct = DirectLoop(ase, P["table"])
    out.summary["margins_f_max_hz"] = _num(ase.direct.w_max(V) / (2 * np.pi))
    out.log(f"margins_method direct: tabulated GAFs at every frequency (no rational fit); up to {ase.direct.w_max(V) / (2 * np.pi):.4g} Hz "
            f"at V = {V:g} m/s (k = {ase.direct.kmax:g}), above that the GAFs of the largest k are held")


def _direct_notes(out, ase, V, rows):
    """Warnings of the direct margins: a margin beyond the largest tabulated k, another pole count than the fit."""
    if ase.direct is None:
        return
    from ..notices import warn
    fmax = ase.direct.w_max(V) / (2 * np.pi)
    for name, m, ws in rows:
        far = [w for w in ws if np.isfinite(w) and w > ase.direct.w_max(V)]
        if far:
            warn(f"{name}: the margin at {max(far) / (2 * np.pi):.4g} Hz lies above {fmax:.4g} Hz, the largest tabulated "
                     "reduced frequency at this speed: raise kmax")
        i = m.info
        if not i["P_from_table"]:
            warn(f"{name}: the unstable poles of the open loop could not be counted on the tabulated GAFs (phase count "
                     f"{i['phase_count']:.3f}); the count {i['P']} of the rational fit is used")
        elif i["P"] != i["P_fit"]:
            warn(f"{name}: the open loop has {i['P']} unstable pole(s) with the tabulated GAFs, but {i['P_fit']} with the rational "
                     "fit: the speed is close to a stability boundary, or the fit is poor")


def _m_margins(out, v, ase, ctl, Vs, plots, cmds, P, **_):
    from ..ase import bode_data, margin_scan
    if ctl is None:
        raise ValueError("mode margins needs a control law (feedback_gains or elementN)")
    V = float(v["velocity"])
    _margin_method(out, v, ase, P, V)
    cuts = _cuts(v, cmds)
    res = {}
    for c in cuts:
        m = ase.cut_margins(V, ctl, c)
        out.log(f"loop cut {c} at V = {V:g} m/s: " + m.summary())
        _direct_notes(out, ase, V, [(f"loop cut {c}", m, (m.w_gm, m.w_pm))])
        res[c] = _margins_row(m)
        bd = bode_data(m.L, m.w)
        f = np.asarray(m.w) / (2 * np.pi)
        write_curves(out, "bode_" + re.sub(r"[^\w.-]", "_", c), f,
                     {"|L| [dB]:loop": bd["mag_db"], "phase [deg]:loop": bd["phase_deg"]},
                     f"Loop transfer L(i w) broken at {c}, V = {V:.4g} m/s", "f [Hz]", "", meta={"cut": c, "V": V})
        if plots and c == cuts[0]:
            plt = _plt()
            fig, ax = plt.subplots(1, 2, figsize=(11, 4))
            L = m.L
            ax[0].plot(L.real, L.imag, lw=1.1); ax[0].plot(L.real, -L.imag, lw=0.8, ls="--", color="0.5")
            ax[0].plot([-1], [0], "r+", ms=12, mew=2)
            ax[0].set_xlim(-3, 3); ax[0].set_ylim(-3, 3); ax[0].set_aspect("equal"); ax[0].grid(alpha=0.3)
            ax[0].set_title(f"Nyquist at {c} (P = {m.P}, N_ccw = {m.N_ccw})")
            ax[1].semilogx(f, bd["mag_db"], lw=1.2); ax[1].set_ylabel("|L| [dB]"); ax[1].grid(alpha=0.3)
            ax2 = ax[1].twinx(); ax2.semilogx(f, bd["phase_deg"], lw=0.9, color="tab:orange")
            ax2.set_ylabel("phase [deg]"); ax[1].set_xlabel("f [Hz]"); ax[1].set_title("Bode")
            fig.suptitle(f"Loop broken at {c}, V = {V:.4g} m/s")
            out.savefig(fig, "nyquist_bode.png", "Nyquist / Bode of the loop")
    out.summary["margins"] = {"V": V, "cuts": res}
    gm_req, pm_req = float(v.get("required_gm_db", 6.0)), float(v.get("required_pm_deg", 45.0))
    Vm = np.linspace(Vs[0], Vs[-1], 9)[1:]
    t0 = time.perf_counter()
    sc = margin_scan(ase, Vm, ctl, cuts, 1.0, gm_req, pm_req, bisect=12)
    out.log(f"margins versus speed ({len(Vm)} speeds x {len(cuts)} cut(s)): {time.perf_counter() - t0:.1f} s")
    Vmax = float(Vs[-1])
    out.summary["margins_vs_V"] = {c: [{k: (_num(x) if not isinstance(x, (bool, type(None))) else x)
                                        for k, x in r.items()} for r in rows] for c, rows in sc["rows"].items()}
    out.summary["required_gm_db"], out.summary["required_pm_deg"] = gm_req, pm_req
    out.summary["margins_vs_V_note"] = (
        f"{len(Vm)} equally spaced speeds above the first one: {float(Vm[0]):g} to {float(Vm[-1]):g} m/s; the "
        f"first speed of the {_label('velocities').lower()} ({float(Vs[0]):g} m/s) is the start of the scan and has no row (the scan "
        "grid is part of the V_*_lost search, so it is kept)")
    for key in ("V_gm_lost", "V_pm_lost", "V_margin_lost"):
        out.summary[key] = _num(sc[key])
        if not np.isfinite(sc[key]):
            out.summary[key + "_note"] = f"requirement held up to {Vmax:g} m/s"
    out.summary["margin_lost_per_cut"] = {c: {k: _num(x) for k, x in d.items()} for c, d in sc["lost"].items()}
    out.log(f"required GM {gm_req:g} dB / PM {pm_req:g} deg lost at V = {_vtxt(sc['V_gm_lost'], Vmax)} (GM), "
            f"{_vtxt(sc['V_pm_lost'], Vmax)} (PM)")
    cur = {}
    for c, rows in sc["rows"].items():
        cur[f"GM [dB]:{c} upper"] = [r["gm_upper_db"] for r in rows]
        cur[f"GM [dB]:{c} lower"] = [r["gm_lower_db"] for r in rows]
        cur[f"PM [deg]:{c}"] = [r["pm_deg"] for r in rows]
    write_curves(out, "margins_vs_V", Vm, {k: np.asarray(x, float) for k, x in cur.items()},
                 "Single-loop margins versus speed", "V [m/s]", "", meta={"required_gm_db": gm_req,
                                                                          "required_pm_deg": pm_req})
    _vf_summary(out, ase, Vs, ctl)


def _m_mimo(out, v, ase, ctl, Vs, plots, cmds, P, **_):
    if ctl is None:
        raise ValueError("mode mimo_margins needs a control law (feedback_gains or elementN)")
    V = float(v["velocity"])
    _margin_method(out, v, ase, P, V)
    cuts = _cuts(v, cmds)
    mm = ase.mimo_margins(V, ctl, cuts)
    _direct_notes(out, ase, V, [("all loops", mm, (mm.w_alpha, mm.w_beta))])
    d = {k: (_num(x) if isinstance(x, (float, np.floating)) else x) for k, x in mm.as_dict().items()}
    d.update({"V": V, "formula": "alpha = min_w sigma_min(I + L): gain 1/(1+alpha) .. 1/(1-alpha), phase "
                                 "+-2 asin(alpha/2); beta = min_w sigma_min(I + L^-1): gain 1-beta .. 1+beta, "
                                 "phase +-2 asin(beta/2), simultaneous independent changes in all loops",
              "source": "Lehtomaki, Sandell, Athans, IEEE Trans. Automatic Control AC-26(1), 1981, 75-93"})
    out.summary["mimo_margins"] = d
    out.log(f"MIMO margins at V = {V:g} m/s, loops broken at {cuts}: sigma_min(I+L) = {mm.alpha:.4g} at "
            f"{mm.w_alpha:.4g} rad/s -> GM {d['gm_lower_db']} .. {d['gm_upper_db']} dB, PM +-{d['pm_deg']} deg; "
            f"sigma_min(I+L^-1) = {mm.beta:.4g}; P = {mm.P}, N_ccw = {mm.N_ccw}, closed loop stable "
            f"{mm.closed_loop_stable}")
    write_curves(out, "sigma", np.asarray(mm.w) / (2 * np.pi),
                 {"sigma_min:I + L": mm.sigma_rd, "sigma_min:I + L^-1": mm.sigma_ird},
                 f"Smallest singular values, loops broken at {', '.join(cuts)}, V = {V:.4g} m/s", "f [Hz]",
                 "sigma_min", meta={"V": V, "cuts": cuts})
    out.summary["siso_margins"] = {c: _margins_row(ase.cut_margins(V, ctl, c)) for c in cuts}


def _labels(P, ase, extra=()):
    """Monitored outputs: station loads (fsm preferred), sensors, actuator deflections."""
    loads = list(P["loads"])
    pref = [l for l in loads if l.endswith(".fsm")] or [l for l in loads if l.endswith(".aero")] or loads
    return pref, list(dict.fromkeys(pref + ase.sensor_names + [a.name for a in ase.actuators]
                                    + list(P.get("surfaces") or []) + list(extra)))


def _extra(outs, ase):
    """Outputs beyond the ones the plant always has (sensors, control deflections)."""
    have = set(ase.sensor_names) | {a.name for a in ase.actuators}
    return [l for l in outs if l not in have]


_BUILTIN_SENSOR_UNITS = {"pitch": "rad", "pitch_rate": "rad/s", "plunge": "m", "plunge_rate": "m/s",
                         "root_bending": "N m", "tip_accel": "m/s^2", "tip_acc": "m/s^2"}


def _signal_units(v, ase) -> dict:
    """Unit of each plant signal of the ASE model (name -> unit), from what the signal is: the actuator output and
    its command are control rotations (rad) or the force of an effector (N, N m); a sensor of the built-in plants has the unit of its name
    (``_BUILTIN_SENSOR_UNITS``); a ``sensorN`` of the configuration has the unit of its kind (disp m, rate m/s,
    acc m/s^2, rot rad, rot_rate rad/s, rot_acc rad/s^2, load N or N m, control rad, rad/s, rad/s^2) when its
    ``gain`` is 1.  A sensor with another gain, a modal sensor, a signal sensor and the output of a control-law
    element are left out: their unit depends on data the configuration gives without a unit."""
    from .ase_spec import sensor_specs
    u = {}
    for a in ase.actuators:
        if a.unit:
            u[a.name] = u[a.cmd] = a.unit
    u.update({n[:-len(" hinge")] + "_surface": "rad" for n in ase.struct_names if n.endswith(" hinge")})
    try:
        specs = {d["name"]: d for d in sensor_specs(v)}
    except Exception:                                                    # noqa: BLE001
        specs = {}
    deriv = ("", "/s", "/s^2")
    for nm in ase.sensor_names:
        d = specs.get(nm)
        if d is None:
            if nm in _BUILTIN_SENSOR_UNITS:
                u[nm] = _BUILTIN_SENSOR_UNITS[nm]
            continue
        if float(d.get("gain", 1.0)) != 1.0:
            continue
        k = d["kind"]
        if k in ("disp", "rate", "acc"):
            u[nm] = "m" + deriv[("disp", "rate", "acc").index(k)]
        elif k in ("rot", "rot_rate", "rot_acc"):
            u[nm] = "rad" + deriv[("rot", "rot_rate", "rot_acc").index(k)]
        elif k == "load":
            u[nm] = "N" if str(d.get("comp", "")).startswith("F") else "N m"
        elif k.startswith("control"):
            u[nm] = "rad" + deriv[int(d.get("deriv", 0))]
    return u


def _series_units(base: dict, keys) -> dict:
    """Units of the columns ``keys`` of a time history: ``<signal>`` / ``<signal>:<loop>`` / ``<signal> input``."""
    out = {}
    for k in keys:
        head = k.split(":")[0]
        if head.endswith(" input"):
            head = head[:-6]
        if head in base:
            out[k] = base[head]
    return out


def _gla_series(r0, r1, outs, r2=None):
    """Open / closed-loop columns of a gust response pair for ``timehist_gla*.txt`` (``r0`` None: the open loop grows
    without limit)."""
    ser = {} if r0 is None else {f"{l}:open loop": r0["y"][:, r0["outputs"].index(l)] for l in outs}
    ser.update({f"{l}:closed loop": r1["y"][:, r1["outputs"].index(l)] for l in outs})
    if r2 is not None:                                 # actuator_limit / actuator_rate_limit
        ser.update({f"{l}:closed loop, limited": r2["y"][:, r2["outputs"].index(l)] for l in outs})
    ser["w_g [m/s]"] = r1["wg"]
    return ser


def _limits(v, ase, ctl):
    """``(limit, rate)`` per actuator (rad, rad/s for a surface; N, N m and per second for a force effector; inf: none), or
    ``None`` when neither key is given and the control law has no nonlinear element: no run with limits."""
    n = len(ase.actuators)
    if not any(_lst(v.get(k)) for k in ("actuator_limit", "actuator_rate_limit")) and not _law(ctl):
        return None

    def f(k):
        x = [np.inf if _per(v, k, i, n) is None else _per(v, k, i, n) for i in range(n)]
        return np.array([np.radians(y) if a.unit == "rad" else float(y) for y, a in zip(x, ase.actuators)])
    return f("actuator_limit"), f("actuator_rate_limit")


def _law(ctl) -> list:
    """The nonlinear elements of the control law."""
    return list(getattr(ctl, "nonlinear", ()))


def limited_by(ctl, lims) -> str:
    """What the run with limits contains, in words."""
    a = ["actuator limits"] if np.any(np.isfinite(lims)) else []
    return " and ".join(a + ["nonlinear control elements"] * bool(_law(ctl)))


def law_facts(ctl, ase, r) -> dict:
    """:meth:`flaap.law_nonlinear.Held.facts` of a run with limits."""
    from ..law_nonlinear import Held
    return Held(ase.commands, law=_law(ctl)).facts(r)


def limited_summary(out, ase, ctl, V, lims, facts, law, linear=True, **extra) -> None:
    """Summary blocks of the run with limits: ``actuator_limits`` (when there are any), ``law_nonlinear`` (what each
    nonlinear element ``law`` did, :func:`law_facts`) and ``limited_by``."""
    s = out.summary
    s["limited_by"] = limited_by(ctl, lims)
    if np.any(np.isfinite(lims)):
        s["actuator_limits"] = _limit_summary(ase, V, lims, facts, linear=linear and not law, **extra)
        out.log("  actuator limits" + (f", H = {extra['H']:g} m" if "H" in extra else "") + f": {s['actuator_limits']['note']}")
    if not law:
        return
    s["law_nonlinear"] = {n: {k: _num(x) if isinstance(x, float) else x for k, x in f.items()} for n, f in law.items()}
    note = ("the elements act in the results with limits; flutter speeds, margins and the closed loop next to those results "
            "use linear_gain. time_share: share of the time at the limit (limit) or inside the dead band (deadband)")
    dead = [n for n, f in law.items() if f["type"] == "deadband"]
    if (dead or any(f["time_share"] for f in law.values())) and np.any(
            ase.closed_loop(V, None, gust=False, extra_outputs=[]).eig().real > 1e-6):
        note += "; without the control law the aircraft is unstable at this speed: " + " and ".join(
            ["inside a dead band the loop is open, so an oscillation remains"] * bool(dead)
            + ["behind a limit the loop recovers only from disturbances up to a certain size, check larger ones too"]
            * any(f["type"] == "limit" for f in law.values()))
    s["law_nonlinear_note"] = note
    for n, f in law.items():
        share = f["time_share"]
        out.log(f"  {f['type']} {n}: largest input {f['input_peak']:.4g}, largest output {f['output_peak']:.4g}" + (
            "" if share is None else f", {100 * share:.3g} % of the time " + ("at the limit" if f["type"] == "limit" else
                                                                              "inside the dead band")))


# actuator output in results by its unit: (word, key suffix, unit, factor)
_SHOWN = {"rad": ("deflection", "_deg", "deg", 180.0 / np.pi), "N": ("force", "_N", "N", 1.0),
          "N m": ("moment", "_Nm", "N m", 1.0), "": ("load", "", "", 1.0)}


def act_peaks(a, peak, rate, demand=None) -> dict:
    """Largest output, rate (and demand) of the actuator ``a``: ``deflection_peak_deg``, ``rate_peak_deg_s`` of a surface,
    ``force_peak_N`` / ``moment_peak_Nm`` / ``load_peak``, ``rate_peak_N_s`` ... of a force effector."""
    word, tail, _, f = _SHOWN[a.unit]
    o = {} if demand is None else {f"demand_peak{tail}": _num(f * float(demand))}
    o[f"{word}_peak{tail}"] = _num(f * abs(float(peak)))
    o[f"rate_peak{tail}{'_s' if tail else ''}"] = _num(f * abs(float(rate)))
    return o


def act_text(a, d: dict) -> str:
    """The peaks of :func:`act_peaks` in words."""
    word, tail, u, _ = _SHOWN[a.unit]
    s = f"{a.name}: largest {word} {d[f'{word}_peak{tail}']:.4g} {u}".rstrip()
    return s + f", largest rate {d['rate_peak' + tail + ('_s' if tail else '')]:.4g} " + (f"{u}/s" if u else "1/s")


def rate_units(ase) -> dict:
    """``{<actuator>_dot: unit}``."""
    return {f"{a.name}_dot": f"{a.unit}/s" for a in ase.actuators if a.unit}


def _limit_facts(ase, r) -> dict:
    """Demand, deflection, rate and time share at the limit of each actuator of a limited response."""
    o = {}
    for i, a in enumerate(ase.actuators):
        o[a.name] = {**act_peaks(a, r["peak"][a.name], r["peak"][f"{a.name}_dot"], np.max(np.abs(r["demand"][:, i]))),
                     "limited_time_share": _num(float(np.mean(r["saturated"][:, i]))),
                     "limited_time": _num(float(np.sum(r["saturated"][:, i]) * (r["t"][1] - r["t"][0])))}
    return o


def _limit_summary(ase, V, lims, facts, linear=True, **extra) -> dict:
    """``summary.actuator_limits``: the limits, what each actuator did (:func:`_limit_facts`) and what it means."""
    if all(a.unit == "rad" for a in ase.actuators):
        head = {"limit_deg": [_num(x) for x in np.degrees(lims[0])], "rate_limit_deg_s": [_num(x) for x in np.degrees(lims[1])]}
    else:                                                   # mixed units: each limit with its actuator
        head, facts = {}, {k: dict(d) for k, d in facts.items()}
        for a, l, r in zip(ase.actuators, *lims):
            _, tail, _, f = _SHOWN[a.unit]
            facts[a.name].update({f"limit{tail}": _num(f * l), f"rate_limit{tail}{'_s' if tail else ''}": _num(f * r)})
    return {**head,
            **extra, **facts, "note": _limit_note(ase, V, facts, linear)}


def _limit_note(ase, V, facts, linear=True) -> str:
    """What the limits did; warns when the aircraft needs the loop to be stable."""
    hit = [n for n, f in facts.items() if f["limited_time_share"]]
    if not hit:
        return "no actuator reaches its limits: the response is " + ("the linear closed loop" if linear else
                                                                     "that of the closed loop without limits")
    txt = f"{', '.join(hit)} at the limit during part of the response"
    if np.any(ase.closed_loop(V, None, gust=False, extra_outputs=[]).eig().real > 1e-6):
        txt += ("; without the control law the aircraft is unstable at this speed, so the loop recovers only from "
                "disturbances up to a certain size: check larger ones too")
    return txt


def _m_gla(out, v, ase, ctl, Vs, P, nle=None, plots=True, **_):
    if P["table"] is None:
        raise ValueError("mode gla needs gust columns: structure section has none")
    V = float(v["velocity"])
    Uds = float(v.get("gust_amplitude", 5.0))
    Hs = velocity_range(v, "gust_gradients") if "gust_gradients" in v else np.array([5., 15., 30.])
    t_end, dt = float(v.get("t_end", 1.0)), float(v.get("dt", 5e-4))
    from . import response as R0
    _cl = ase.closed_loop(V, ctl, gust=True, extra_outputs=[])
    R0.decay_summary(out, _cl.A, _cl.states, where="the closed-loop gust response", t_window=t_end)
    loads, outs = _labels(P, ase)
    lims = _limits(v, ase, ctl)
    rows = []
    mid = len(Hs) // 2
    crit = None
    defl = {a.name for a in ase.actuators}             # control deflections: zero open loop, no reduction ratio
    key_out = loads[0] if loads else outs[0]           # critical gradient: largest closed-loop peak of this output
    ext = _extra(outs, ase)
    run = ase if nle is None else nle.marched
    from ..gust import one_minus_cosine
    from ..nonlinear_response import ResponseDiverged
    from .response_elements import diverged

    def pair(H, sg):
        """Closed loop without and with the actuator limits, gust ``sg * Uds``."""
        r1 = run.gust_response(V, H, sg * Uds, ctl, t_end=t_end, dt=dt, outputs=ext)
        if lims is None:
            return r1, None
        return r1, run.limited_response(V, r1["t"], np.c_[one_minus_cosine(r1["t"], V, H, sg * Uds)], ctl, *lims,
                                        outputs=ext)

    grows = False
    for i, H in enumerate(Hs):
        lin, sg = None, 1.0
        if nle is None:
            r1, r2 = pair(float(H), sg)
        else:                                          # the opposite gust is not the mirror image: keep the worse one
            try:
                both = {s: pair(float(H), s) for s in nle.signs}
            except ResponseDiverged as exc:
                raise diverged(exc) from exc
            sg = max(both, key=lambda s: (both[s][1] or both[s][0])["peak"][key_out])
            r1, r2 = both[sg]
            lin = ase.gust_response(V, float(H), sg * Uds, ctl, t_end=t_end, dt=dt, outputs=ext + nle.coordinates(ase))
        try:
            r0 = run.gust_response(V, float(H), sg * Uds, None, t_end=t_end, dt=dt, outputs=ext)
        except ResponseDiverged:
            r0, grows = None, True
        row = {"H": _num(H)}                       # flat columns <output>:open / :closed / :reduction (records table)
        if nle is not None and len(nle.signs) > 1:
            row["gust"] = "up" if sg * Uds > 0 else "down"
        for l in outs:
            p0, p1 = None if r0 is None else r0["peak"][l], r1["peak"][l]
            row.update({f"{l}:open": None if p0 is None else _num(p0), f"{l}:closed": _num(p1),
                        f"{l}:reduction": _num(1 - p1 / p0) if p0 and l not in defl else None})
            if lin is not None:
                row[f"{l}:closed_linear"] = _num(lin["peak"][l])
            if r2 is not None:
                row[f"{l}:limited"] = _num(r2["peak"][l])
        if r2 is not None and np.any(np.isfinite(lims)):
            row["limited_time_share"] = max(f["limited_time_share"] or 0.0 for f in _limit_facts(ase, r2).values())
        rows.append(row)
        out.log(f"  H = {H:6.2f} m: " + "; ".join(
            f"{l} " + ("grows without limit" if r0 is None else f"{r0['peak'][l]:.4g}") + f" -> {r1['peak'][l]:.4g}"
            + ("" if lin is None else f" (linear {lin['peak'][l]:.4g})") for l in loads[:3]))
        pk = (r1 if r2 is None else r2)["peak"][key_out]
        if crit is None or pk > crit[0]:
            crit = (pk, float(H), r0, r1, r2, lin, sg)
        if i == mid:
            ser = _gla_series(r0, r1, outs, r2)
            units = _series_units(_signal_units(v, ase), ser)
            if nle is not None:
                ser.update(nle.series(ase, r2 or r1, lin))
                units.update(nle.nl.units())
            write_timehist(out, "gla", r1["t"], ser,
                           f"1-cos gust H = {H:.3g} m, Uds = {sg * Uds} m/s, V = {V} m/s",
                           meta={"H": float(H), "V": V}, units=units)
    out.summary["gla"] = {"V": V, "Uds": Uds, "outputs": outs, "rows": rows}
    if crit is not None:
        pk, Hc, c0, c1, c2, cl, sg = crit
        if c2 is not None:
            limited_summary(out, ase, ctl, V, lims, _limit_facts(ase, c2), law_facts(ctl, ase, c2), linear=nle is None,
                            H=_num(Hc))
        out.summary["gla"]["critical_H"] = _num(Hc)
        out.summary["gla"]["critical_output"] = key_out
        out.summary["gla"]["critical_note"] = (
            f"critical gradient H = the gradient with the largest closed-loop peak |{key_out}| (here {_num(pk)}) of "
            f"the {len(Hs)} gradients; its time history is timehist_gla_critical.txt (timehist_gla.txt is the "
            f"middle gradient H = {float(Hs[mid]):g} m)")
        ser = _gla_series(c0, c1, outs, c2)
        units = _series_units(_signal_units(v, ase), ser)
        if nle is not None:
            r = c2 or c1
            es = nle.series(ase, r, cl)
            nle.report(out, ase, V, ctl, r["t"], es, r["events"], 2.0 * Hc / V, figure=plots)
            ser.update(es)
            units.update(nle.nl.units())
        if grows:
            out.summary["gla"]["open_loop_note"] = ("without the control law the response grows without limit at this "
                                                    "speed: no open-loop values for those gradients")
        write_timehist(out, "gla_critical", c1["t"], ser,
                       f"1-cos gust, critical gradient H = {Hc:.3g} m, Uds = {sg * Uds} m/s, V = {V} m/s",
                       meta={"H": Hc, "V": V, "critical_output": key_out, "critical": True}, units=units)
    _vf_summary(out, ase, Vs, ctl)


def _turbulence_level(v):
    """``(L [m], U_sigma [m/s], where U_sigma comes from)`` of the design turbulence."""
    from .. import gust as G
    L = float(v.get("turbulence_length") or G.L_VK)
    alt = float(v.get("altitude", 0.0))
    if v.get("turbulence_intensity") is not None:
        return L, float(v["turbulence_intensity"]), "turbulence_intensity"
    return L, G.cs25_usigma(alt), f"CS-25.341(b) U_sigma_ref at h = {alt:.0f} m (F_g = 1)"


SLOW_ROOT = _ASE.SLOW_ROOT   # share of V / L (the corner of the turbulence spectrum) below which a growing root is slow


def turbulence_stability(ss, V, L):
    """``(stable, note)`` of a state space for turbulence loads.  A root that grows is an instability unless its
    magnitude is below ``SLOW_ROOT * V / L``: such a rigid-body root (a free aircraft drifting off its trimmed
    state, time to double of minutes) lies below the band of the turbulence, and ``note`` gives it."""
    lam = ss.eig()
    grow = lam[lam.real > 1e-9]
    if not grow.size:
        return True, ""
    if np.max(np.abs(grow)) > SLOW_ROOT * V / L:
        return False, ""
    sig = float(np.max(grow.real))
    if sig < 1e-6:                                            # round-off of a neutral rigid-body root
        return True, ""
    return True, (f"slow rigid-body root (real part {sig:.3g} 1/s, time to double {np.log(2) / sig:.3g} s), below the "
                  "band of the turbulence: the loads are those of an aircraft held near its trimmed state")


def _m_turbulence(out, v, ase, ctl, Vs, P, **_):
    from .. import gust as G
    if P["table"] is None:
        raise ValueError("mode turbulence needs gust columns: structure section has none")
    V = float(v["velocity"])
    loads, outs = _labels(P, ase)
    L, us, src = _turbulence_level(v)
    cl0 = ase.closed_loop(V, None, gust=True, extra_outputs=_extra(outs, ase))
    om = G.turbulence_lines(2.5 * np.max(np.abs(cl0.eig().imag)), V, L)
    res = {}
    for key, c in (("open", None), ("closed", ctl)):
        ss = cl0 if c is None else ase.closed_loop(V, c, gust=True, extra_outputs=_extra(outs, ase))
        ok, slow = turbulence_stability(ss, V, L)
        if not ok:
            raise ValueError(f"turbulence: the {key}-loop system is unstable at V = {V:g} m/s")
        if slow:
            out.summary[f"slow_root_{key}"] = slow
            out.log(f"  note: {key} loop: {slow}")
        res[key] = G.turbulence_from_ss(ss, V, outs, omega=om, L=L)
    tab = {}
    for j, l in enumerate(outs):
        a0, a1 = float(res["open"]["Abar"][j]), float(res["closed"]["Abar"][j])
        moves = l not in {a.name for a in ase.actuators}       # a deflection is zero in the open loop (round-off here)
        a0 = a0 if moves else 0.0
        tab[l] = {"Abar_open": _num(a0), "Abar_closed": _num(a1), "design_open": _num(a0 * us),
                  "design_closed": _num(a1 * us), "N0_closed_hz": _num(res["closed"]["N0"][j]),
                  "N0_open_hz": _num(res["open"]["N0"][j]) if moves else None,
                  "reduction": _num(1 - a1 / a0) if a0 else None}
    out.summary["turbulence"] = {"V": V, "L": L, "U_sigma": _num(us), "U_sigma_source": src, "outputs": tab,
                                 "N0_unit": ("Hz = 1/s: mean zero-crossing rate N0 = sqrt(m2/m0)/(2 pi), "
                                             "the same quantity as N0 [1/s] of the gust route")}
    out.log(f"von Karman turbulence, L = {L:g} m, U_sigma = {us:.4g} m/s ({src})")
    for l in outs:
        out.log(f"  {l}: A-bar open {tab[l]['Abar_open']} closed {tab[l]['Abar_closed']} (per m/s)")
    cur = {f"{l}:open loop": res["open"]["psd"][:, j] for j, l in enumerate(outs) if l in loads or l in ase.sensor_names}
    cur.update({f"{l}:closed loop": res["closed"]["psd"][:, j] for j, l in enumerate(outs)
                if l in loads or l in ase.sensor_names})
    write_curves(out, "turbulence_psd", om, cur, "Output PSD for unit-sigma von Karman turbulence",
                 "omega [rad/s]", "PSD", logy=True, meta={"V": V, "L": L})
    vo, vc = _vf_summary(out, ase, Vs, ctl, slow_L=L)
    _flutter_sweep_files(out, ase, Vs, ctl, vo, vc)


def _flutter_sweep_files(out, ase, Vs, ctl, vo, vc):
    """``flutter_open.txt`` / ``flutter_closed.txt`` (and their V-g / V-f sheets) of the open- and closed-loop
    p-method sweep over ``Vs``, written as the flutter_suppression mode writes them.  The sweep is an extra run
    of ``ase.flutter`` (the flutter speeds in the summary come from ``flutter_speed``); a failure here is logged
    and noted in ``flutter_files_note`` and leaves the rest of the result as it is."""
    try:
        r_ol = ase.flutter(Vs, None)
        _add_onset(out, ase, r_ol, vo, None, "open")
        write_flutter(out, r_ol, None, "open", "Open loop (actuators locked)")
        if ctl is not None:
            r_cl = ase.flutter(Vs, ctl)
            _add_onset(out, ase, r_cl, vc, ctl, "closed")
            write_flutter(out, r_cl, None, "closed", "Closed loop")
        else:
            out.summary["flutter_files_note"] = "no control law: only the open-loop file flutter_open.txt is written"
    except Exception as exc:                               # noqa: BLE001 - the turbulence result stays valid
        out.log(f"  flutter sweep files not written: {type(exc).__name__}: {exc}")
        out.summary["flutter_files_note"] = f"flutter_open / flutter_closed not written: {type(exc).__name__}: {exc}"


def _injected_law(ctl, s):
    """ControlLaw with the element output ``s`` replaced by ``s__src + s__ext``."""
    from dataclasses import replace

    from ..ase import ControlLaw, rename, sumblk
    el = {}
    for n, e in ctl.linear.items():
        el[n] = rename(e, outputs={s: f"{s}__src"}) if s in e.outputs else e
    el["__inject"] = sumblk(s, [f"{s}__src", f"{s}__ext"])
    return ControlLaw(el, ctl.schedules, outputs=ctl.outputs + [s], nonlinear=[replace(e, output=f"{s}__src") if e.output == s else e
                                                                          for e in ctl.nonlinear])


def _m_response(out, v, ase, ctl, Vs, P, cmds, nle=None, plots=True, **_):
    from ..ase import connect, rename, sumblk
    V = float(v["velocity"])
    s = str(v["response_signal"])
    loads, outs = _labels(P, ase)
    law = ctl
    internal = (hasattr(ctl, "elements") and any(s in e.outputs for e in ctl.elements.values())
                and s not in ctl.outputs)
    if internal:
        law = _injected_law(ctl, s)
    outs2 = list(dict.fromkeys(outs + [s]))
    coord = [] if nle is None else nle.coordinates(ase)

    def loop_blocks(model, cut=False):
        """Blocks of the closed loop of ``model`` with ``<s>__ext`` added at the signal; ``cut``: with the control law
        broken at its nonlinear elements."""
        blocks = model._loop_blocks(V, law, 1.0, False, _extra(outs, ase) + coord, cut)
        if not internal:
            if not any(s in b.outputs for b in blocks):
                raise ValueError(f"response_signal {s!r} is not a command, sensor or element output "
                                 f"(commands {cmds}, sensors {ase.sensor_names})")
            blocks = [rename(b, outputs={s: f"{s}__src"}) if s in b.outputs else b for b in blocks]
            blocks.append(sumblk(s, [f"{s}__src", f"{s}__ext"]))
        return blocks

    def loop(model):
        return connect(loop_blocks(model), [f"{s}__ext"] + model.nl_inputs, outs2 + (list(model.nl_names) or coord))

    T = loop(ase)
    t_end, dt = float(v.get("t_end", 1.0)), float(v.get("dt", 5e-4))
    t = np.arange(0.0, t_end + 0.5 * dt, dt)
    if str(v.get("response_input", "step")) == "table":
        tb = np.asarray([float(x) for x in _lst(v["response_table"])], float)
        tt, uu = tb[0::2], tb[1::2]
        u = np.interp(t, tt, uu, left=0.0, right=uu[-1])
        u[t < tt[0]] = 0.0
        what = f"table ({tt.size} points)"
    else:
        amp = float(v.get("response_amplitude", np.radians(1.0)))
        u = np.full(t.size, amp)
        what = f"step {amp:g} {_signal_units(v, ase).get(s, '')}".rstrip()
    y, _ = T.simulate(t, u[:, None])
    stable = bool(np.all(T.eig().real < 1e-9))
    from . import response as R0
    R0.decay_summary(out, T.A, T.states, where="the closed-loop response", t_window=t_end)
    lims = _limits(v, ase, ctl)
    run, lin, r1 = ase, None, None
    limited = lambda: None if lims is None else run.limited_response(                                 # noqa: E731
        V, t, u, None, *lims, outputs=[o for o in outs2 if o not in ase.sensor_names], blocks=loop_blocks(run, bool(_law(law))),
        inputs=(f"{s}__ext",), law=_law(law))
    if nle is None:
        r2 = limited()
    else:
        from ..nonlinear_response import ResponseDiverged
        from .response_elements import diverged
        lin, run = {"t": t, "y": y, "outputs": list(T.outputs)}, nle.marched
        Tn = run.marcher(loop(run))
        try:
            y, _ = Tn.simulate(t, u[:, None])
            r1, r2 = Tn.info, limited()
        except ResponseDiverged as exc:
            raise diverged(exc) from exc
    ser = {f"{s} input": u}
    ser.update({l: y[:, j] for j, l in enumerate(outs2)})
    if lin is not None:
        ser.update({f"{l}:linear": lin["y"][:, j] for j, l in enumerate(outs2)})
    if r2 is not None:
        both = [l for l in outs2 if l in r2["outputs"]]
        ser.update({f"{l}:limited": r2["y"][:, r2["outputs"].index(l)] for l in both})
        limited_summary(out, ase, ctl, V, lims, _limit_facts(ase, r2), law_facts(law, ase, r2), linear=nle is None)
    units = _series_units(_signal_units(v, ase), ser)
    if nle is not None:
        r = r2 or r1
        es = nle.series(ase, r, lin)
        nle.report(out, ase, V, ctl, t, es, r["events"], float(tt[-1]) if what.startswith("table") else 0.0, figure=plots)
        ser.update(es)
        units.update(nle.nl.units())
    write_timehist(out, "response", t, ser, f"Closed-loop response to a {what} added at {s}, V = {V:g} m/s",
                   meta={"V": V, "signal": s, "input": what}, units=units)
    out.summary["response"] = {"V": V, "signal": s, "input": what, "closed_loop_stable": stable,
                               "peak": {l: _num(np.max(np.abs(y[:, j]))) for j, l in enumerate(outs2)},
                               "final": {l: _num(y[-1, j]) for j, l in enumerate(outs2)}}
    if lin is not None:
        out.summary["response"]["peak_linear"] = {l: _num(np.max(np.abs(lin["y"][:, j]))) for j, l in enumerate(outs2)}
    if r2 is not None:
        out.summary["response"]["peak_limited"] = {l: _num(r2["peak"][l]) for l in both}
    out.log(f"response to a {what} at {s}: closed loop {'stable' if stable else 'UNSTABLE'}; peaks "
            + ", ".join(f"{l} {np.max(np.abs(y[:, j])):.4g}" for j, l in enumerate(outs2)))


def _ssdict(S, V, rho):
    return {"velocity": float(V), "density": float(rho), "q": float(0.5 * rho * V * V),
            "A": jlist(S.A, 12), "B": jlist(S.B, 12), "C": jlist(S.C, 12), "D": jlist(S.D, 12),
            "states": list(S.states), "inputs": list(S.inputs), "outputs": list(S.outputs)}


def _loop_stability(V, loop, A) -> dict:
    """One exported system in a row: the root nearest to instability, the least damped oscillation, the unstable roots."""
    lam = np.linalg.eigvals(A)
    tol = 1e-6 * max(1.0, float(np.abs(lam).max()))                 # rigid-body and integrator roots at the origin
    top = lam[int(np.argmax(lam.real))]
    osc = lam[lam.imag > tol]
    row = {"V": float(V), "loop": loop, "states": int(A.shape[0]), "max_real": _num(top.real),
           "max_real_freq_hz": _num(abs(top.imag) / (2 * np.pi)), "unstable_roots": int(np.sum(lam.real > tol)),
           "least_damping_ratio": None, "least_damping_freq_hz": None}
    if osc.size:
        z = -osc.real / np.abs(osc)
        i = int(np.argmin(z))
        row.update(least_damping_ratio=_num(z[i]), least_damping_freq_hz=_num(osc[i].imag / (2 * np.pi)))
    row["stable"] = row["unstable_roots"] == 0
    return row


def _m_statespace(out, v, ase, ctl, Vs, P, **_):
    from ..ase import load_state_space
    vs = [float(x) for x in _lst(v.get("statespace_velocities"))] or [float(v["velocity"])]
    loads, outs = _labels(P, ase)
    extra = [l for l in outs if l not in ase.sensor_names and l not in [a.name for a in ase.actuators]]
    gust = P["table"] is not None
    data, npz, stab = {}, {}, []
    for i, V in enumerate(vs, 1):
        op = ase.plant(V, gust=gust, extra_outputs=extra)
        cl = ase.closed_loop(V, ctl, gust=gust, extra_outputs=extra, external_commands=True)
        for key, S in ((f"open_{i}", op), (f"closed_{i}", cl)):
            data[key] = _ssdict(S, V, ase.rho)
            for m in "ABCD":
                npz[f"{key}.{m}"] = getattr(S, m)
            for m in ("states", "inputs", "outputs"):
                npz[f"{key}.{m}"] = np.array(getattr(S, m), dtype=str)
        stab += [_loop_stability(V, "open", op.A), _loop_stability(V, "closed", cl.A)]
        out.log(f"V = {V:g} m/s: open loop {op.A.shape[0]} states, {len(op.inputs)} inputs, {len(op.outputs)} "
                f"outputs; closed loop {cl.A.shape[0]} states, max Re(lambda) = {stab[-1]['max_real']:.4g}"
                + "".join(f"; {r['loop']} loop unstable" for r in stab[-2:] if not r["stable"]))
    out.data("ase_statespace", data, "ase_statespace",
             "ASE state space x' = A x + B u, y = C x + D u (open: plant inputs wg, wg_dot, commands; "
             "closed: wg, wg_dot, <cmd>_ext)")
    np.savez(out.dir / "ase_statespace.npz", **npz)
    out.file("ase_statespace.npz", "data", "ASE state space (numpy)")
    back = load_state_space(out.dir / "ase_statespace.txt", prefix=f"closed_{len(vs)}")
    ref = data[f"closed_{len(vs)}"]
    err = max(float(np.max(np.abs(np.asarray(getattr(back, m)) - np.asarray(ref[m], float))
                           / max(np.max(np.abs(np.asarray(ref[m], float))), 1e-300)))
              if np.size(ref[m]) else 0.0 for m in "ABCD")
    out.summary["statespace"] = {"velocities": vs, "blocks": list(data), "roundtrip_rel_error": _num(err),
                                 "states_closed": [len(data[f"closed_{i}"]["states"]) for i in range(1, len(vs) + 1)],
                                 "stability": stab}
    out.log(f"ase_statespace.txt / .npz written ({len(data)} systems); txt read-back max relative difference {err:.2e}")


def _m_flutter_freq(out, v, ase, ctl, Vs, P, plots, **_):
    if P["table"] is None:
        raise ValueError("mode flutter_freq needs the tabulated GAFs: structure section has none")
    t0 = time.perf_counter()
    r_ol = ase.flutter_freq(P["table"], Vs, None)
    r_cl = ase.flutter_freq(P["table"], Vs, ctl) if ctl is not None else r_ol
    out.log(f"frequency-domain p-k (tabulated Q, no RFA), open / closed loop: {time.perf_counter() - t0:.1f} s")
    write_flutter(out, r_ol, None, "freq_open", "Open loop, p-k on the tabulated GAFs")
    write_flutter(out, r_cl, None, "freq_closed", "Closed loop, p-k on the tabulated GAFs")

    def first(r):
        # a branch that is already unstable at the first speed is the first instability too (its onset is below)
        pts = sorted((p for p in (getattr(r, "points", None) or []) if p.kind in ("flutter", "unstable-at-start")),
                     key=lambda p: p.velocity)
        return (float(pts[0].velocity), float(pts[0].freq_hz), pts[0].kind == "unstable-at-start") if pts \
            else (np.nan, np.nan, False)
    vfo, ffo, so = first(r_ol)
    vfc, ffc, sc = first(r_cl)
    vso, vsc = _vf_summary(out, ase, Vs, ctl)
    Vmax = float(Vs[-1])
    out.summary["flutter_freq"] = {"V_f_open": _num(vfo), "f_open_hz": _num(ffo), "V_f_closed": _num(vfc),
                                   "f_closed_hz": _num(ffc), "V_f_open_statespace": _num(vso),
                                   "V_f_closed_statespace": _num(vsc)}
    for key, at in (("open", so), ("closed", sc)):
        if at:
            out.summary["flutter_freq"][f"V_f_{key}_at_start"] = True
            out.summary["flutter_freq"][f"V_f_{key}_note"] = at_start_note(float(Vs[0]))
    out.log(f"flutter (tabulated Q): open loop {_vtxt(vfo, Vmax)}, closed loop {_vtxt(vfc, Vmax)}; state space "
            f"(RFA): {_vtxt(vso, Vmax)} / {_vtxt(vsc, Vmax)}")
