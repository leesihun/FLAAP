"""Runtime of the trim extensions (keys: :mod:`flaap.launcher.trim_ext_spec`): applied forces, hinge moments, control
schedules, load constraints and the unsteady stability derivatives."""
from __future__ import annotations

import itertools
import math

import numpy as np

from .trim_ext_spec import force_specs, schedule_specs

HINGE = ".hinge"
HINGE_NOTE = ("aerodynamic hinge moment of the modelled control about its hinge line [N m], positive in the sense of a positive "
              "deflection (control_positive), so a restoring moment is negative; no control inertia or weight")


# ------------------------------------------------------------------------------------------------ applied forces
def applied_forces(out, v: dict, case, stations) -> list[dict]:
    """``applied_forceN`` rows on the structural nodes: ``{name, node, pattern, gen, loads, amp}`` per unit magnitude.

    ``gen = Phi(node)^T F`` drives the rigid and elastic equations; ``loads`` is the contribution to each station cut
    (nodes outboard of the cut plane, :func:`flaap.loads.nodal_load_matrix`)."""
    specs = force_specs(v)
    if not specs:
        return []
    from ..loads import nodal_load_matrix
    from ..nodal_loads import node_ids
    from ..transient import direction_vector, find_node
    from .transient_routes import _row_error
    shapes = getattr(case.modal, "shapes", None)
    if shapes is None:
        raise ValueError("applied_forceN needs the structural node shapes of the model (this structure has none)")
    nodes = np.asarray(case.modal.nodes, float)
    ids, ns = node_ids(case), case.nstruct
    res = []
    for s in specs:
        try:
            j = find_node(nodes, ids, s.get("node"), s.get("at"))
            p = direction_vector(s.get("dof"), s.get("dir"), s.get("mdir"))
        except ValueError as exc:
            raise _row_error(s["key"], exc) from None
        gen = np.zeros(ns)
        g = np.asarray(shapes[j], float).T @ p
        gen[:g.size] = g
        loads = {}
        for st in stations:
            for lab, r in zip(st.labels, nodal_load_matrix(nodes[j:j + 1], st) @ p):
                loads[lab] = float(r)
        res.append({"name": s["name"], "node": j, "id": int(ids[j]), "pattern": p, "gen": gen, "loads": loads,
                    "amp": s["amp"]})
        out.log(f"  applied force {s['name']}: node {int(ids[j])} at ({', '.join(f'{x:.4g}' for x in nodes[j])}) m, unit "
                f"pattern [{', '.join(f'{x:.4g}' for x in p)}]"
                + ("" if s["amp"] is None else f", magnitude {s['amp']:g}"))
    return res


def nodal_applied(case, forces: list, values: dict) -> np.ndarray:
    """(Nn, 6) nodal loads of the applied forces with the magnitudes ``values``."""
    F = np.zeros((np.asarray(case.modal.nodes).shape[0], 6))
    for f in forces:
        F[f["node"]] += f["pattern"] * float(values.get(f["name"], 0.0))
    return F


# ------------------------------------------------------------------------------------------------- hinge moments
def hinge_operators(case) -> dict:
    """``{control.hinge: (N,)}``: hinge moment per unit q per box dCp (the work of the box force through a unit
    deflection; a linked control gives the gain-weighted sum)."""
    names = list(case.modes.names)
    hf = np.real(np.asarray(case.modes.h_f))
    return {c + HINGE: case.mesh.area * hf[:, names.index(c)] for c in case.controls if c in names}


def control_sense(case, name: str) -> str:
    """Where a positive deflection of the control moves the trailing edge, in words: a ``controlN`` surface is trailing
    edge down, a deck control follows its hinge axis (up or down), a fin control moves right or left.  Read from the
    slopes of the boxes, so the gains of a control link count.  ``""`` when the control moves no lifting surface."""
    names, mesh = list(case.modes.names), case.mesh
    if name not in names:
        return ""
    s = -np.real(np.asarray(case.modes.hx_c)[:, names.index(name)])           # leading edge along the box normal
    n = np.asarray(mesh.normal, float)
    if s.size != n.shape[0] or not np.any(s):
        return ""
    te = -s[:, None] * n
    y, on = np.asarray(mesh.colloc)[:, 1], np.abs(s) > 1e-6 * np.abs(s).max()
    flat = np.abs(n[:, 2]) >= 0.5

    def way(mask, comp, words):
        x = te[mask & on, comp]
        return "" if not x.size else words[0] if np.all(x > 0) else words[1] if np.all(x < 0) else "mixed"
    right, left = (way(flat & m, 2, ("up", "down")) for m in (y >= 0, y < 0))
    fin = way(~flat, 1, ("right", "left"))
    if "mixed" in (right, left, fin):
        return "as the gains of its surfaces"
    if right and left and right != left:
        txt = f"trailing edge {right} on the right side, {left} on the left"
    else:
        txt = f"trailing edge {right or left}" if right or left else ""
    if fin:
        txt = f"{txt}; fin trailing edge {fin}" if txt else f"trailing edge {fin}"
    return txt


# ---------------------------------------------------------------------------------------------- control schedules
def _segments(s: dict) -> list:
    """Linear pieces ``(x_lo, x_hi, deg at x = 0, slope)`` of a schedule, held outside the table."""
    x, d = s["x"], s["deg"]
    seg = [(-math.inf, x[0], d[0], 0.0)]
    for a, b, da, db in zip(x, x[1:], d, d[1:]):
        m = (db - da) / (b - a)
        seg.append((a, b, da - m * a, m))
    seg.append((x[-1], math.inf, d[-1], 0.0))
    return seg


def scheduled_trim(v: dict, flight: dict, solve, alpha_fixed=None, log=print):
    """Trim with control schedules.  ``solve(fixed_deg, links)`` runs the linear trim for prescribed control angles
    [deg] and ``links {control: ("alpha", slope)}``; a schedule on Mach, q or EAS is a fixed angle, one on alpha is
    piecewise linear: the piece that contains the solved alpha is found by iteration (then by enumeration).
    Returns ``(result, {control: {variable, value, deg}})``."""
    specs = schedule_specs(v)
    fixed, free_s, info = {}, [], {}
    for s in specs:
        x = flight.get(s["variable"]) if s["variable"] != "alpha" else alpha_fixed
        if x is None:
            free_s.append(s)
            continue
        fixed[s["control"]] = float(np.interp(x, s["x"], s["deg"]))
        info[s["control"]] = {"variable": s["variable"], "value": float(x), "deg": fixed[s["control"]]}
    if not free_s:
        return solve(fixed, {}), info
    segs = [_segments(s) for s in free_s]

    def attempt(idx):
        pieces = [segs[i][j] for i, j in enumerate(idx)]
        res = solve(dict(fixed, **{s["control"]: p[2] for s, p in zip(free_s, pieces)}),
                    {s["control"]: ("alpha", p[3]) for s, p in zip(free_s, pieces)})
        return res, math.degrees(res["alpha"]), pieces

    def piece_of(i, a):
        return next(j for j, p in enumerate(segs[i]) if a <= p[1])

    idx, seen = tuple(piece_of(i, 0.0) for i in range(len(segs))), []
    while idx not in seen:
        seen.append(idx)
        res, a, pieces = attempt(idx)
        new = tuple(j if p[0] - 1e-9 <= a <= p[1] + 1e-9 else piece_of(i, a)
                    for i, (j, p) in enumerate(zip(idx, pieces)))
        if new == idx:
            break
        idx = new
    else:
        for idx in itertools.product(*(range(len(s)) for s in segs)):
            res, a, pieces = attempt(idx)
            if all(p[0] - 1e-9 <= a <= p[1] + 1e-9 for p in pieces):
                break
        else:
            raise ValueError("control schedule: no trim is consistent with the alpha schedule (the schedule changes the "
                             "control faster than the incidence can balance it)")
    for s in free_s:
        info[s["control"]] = {"variable": "alpha", "value": a, "deg": float(np.interp(a, s["x"], s["deg"]))}
    return res, info


# --------------------------------------------------------------------------------------------- dynamic derivatives
def dynamic_derivatives(case, S, c_ref, span, ref, k: float, out=None) -> dict:
    """Rigid-aircraft unsteady derivatives from the harmonic doublet-lattice loads at the reduced frequency ``k``.

    With ``kc = omega c_ref / 2V`` (``kb = omega b / 2V`` laterally), plunge is ``alpha = -i omega h / V``, so
    ``C/alpha = C_alpha + i kc C_alphadot``; pitch about ``ref`` is ``C/theta = C_alpha + i kc (C_alphadot + C_q)``;
    a control ``C/delta = C_delta + i kc C_deltadot``.  Laterally sway gives ``beta = i omega y / V`` and the rates
    follow from the roll and yaw modes.  The values are per unit non-dimensional rate (``alphadot c / 2V`` ...).

    With ``out`` (the run's Output) the ``aic_correction`` of the case is applied, as in the static derivatives."""
    from ..aero.dlm import DLM
    from ..aero.gaf import rigid_aero_modes
    from ..trim import COEFFICIENTS_BY_SYMMETRY, body_coefficient_rows, coefficient_rows
    mesh, bref = case.mesh, float(case.bref)
    sym = mesh.symmetry
    kinds = [m for m, s in (("plunge", "antisymmetric"), ("pitch", "antisymmetric"), ("sway", "symmetric"),
                            ("roll", "symmetric"), ("yaw", "symmetric")) if sym != s]
    if not np.any(np.abs(mesh.normal[:, 1]) > 1e-9):           # a planar wing carries no side force
        kinds = [m for m in kinds if m not in ("sway", "yaw")]
    names = list(case.modes.names)
    modes = rigid_aero_modes(mesh, float(ref[0]), tuple(kinds), y_ref=float(ref[1]))
    ctrl = [c for c in case.controls if c in names]
    if ctrl:
        modes = modes + case.modes.select([names.index(c) for c in ctrl])
    cols = kinds + ctrl
    w = np.asarray(modes.hx_c) + 1j * (k / bref) * np.asarray(modes.h_c)
    zm = None
    corrected = out is not None and str(case.values.get("aic_correction") or "none").lower() != "none"
    if "zona6" in case.extra:                                  # with bodies: the wing-body solution of the case
        import dataclasses

        from ..aero.zona6 import rigid_body_modes
        from .runner import zona6_model
        z = dict(case.extra["zona6"])
        z["body_modes"] = rigid_body_modes(z["bodies"], float(ref[0]), tuple(kinds), float(ref[2]), float(ref[1]))
        zm = zona6_model(dataclasses.replace(case, modes=modes, extra=dict(case.extra, zona6=z)))
        if corrected:
            own = case.extra.get("zona6_model")                 # the model of the static derivatives, with its factors
            if getattr(own, "correction", None) is None:
                from .aero_db import attach_body_correction
                own = zona6_model(case)
                attach_body_correction(out, case, own)
            zm.correction = own.correction
        _, _, cp, _, cb = zm.solve(k, gust=False)
        cp = cp * ~zm.interior[:, None]
    elif corrected:
        from .aero_db import dlm_aero_model
        am = dlm_aero_model(out, case)
        cp = am.correction.solve(am.computed_aic(k), w, k, cols)
    else:
        cp = np.linalg.solve(DLM(mesh, case.mach).aic(k, bref), w)
    re = coefficient_rows(mesh, cp.real, S, c_ref, span, *ref)
    im = coefficient_rows(mesh, cp.imag, S, c_ref, span, *ref)
    if zm is not None:
        for part, x in ((re, cb.real), (im, cb.imag)):
            add = body_coefficient_rows(zm.bodies, x, S, c_ref, span, ref, sym)
            for c in part:
                part[c] = part[c] + add[c]
    C = {c: {m: complex(re[c][j], im[c][j]) for j, m in enumerate(cols)} for c in COEFFICIENTS_BY_SYMMETRY[sym]}
    wv = k / bref                                              # omega / V
    kc, kb = 0.5 * wv * c_ref, 0.5 * wv * span
    out: dict = {}
    for c, x in C.items():
        if "plunge" in x and c in ("CL", "Cm"):
            a = x["plunge"] / (-1j * wv)
            out[f"{c}_alphadot"] = a.imag / kc
            out[f"{c}_q"] = x["pitch"].imag / kc - a.imag / kc
            out[f"{c}_q_plus_alphadot"] = x["pitch"].imag / kc
        if c in ("CY", "Cl", "Cn"):
            bd = 0.0
            if "sway" in x:
                b = x["sway"] / (1j * wv)
                bd = out[f"{c}_betadot"] = b.imag / kb
            if "roll" in x:
                out[f"{c}_p"] = (x["roll"] / (-1j * kb)).real
            if "yaw" in x:                                     # yaw = nose left = +beta, r = -psi_dot
                out[f"{c}_r"] = bd - x["yaw"].imag / kb
        for n in ctrl:
            long = c in ("CL", "Cm")
            out[f"{c}_{n}dot"] = x[n].imag / (kc if long else kb)
    return {k2: float(y) for k2, y in out.items()}
