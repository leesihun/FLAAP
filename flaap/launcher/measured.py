"""Stability derivatives supplied by the user (wind tunnel, flight test, CFD) in place of the computed ones.

Rows ``aero_derivativeN variable=alpha, lift=5.2, pitch=-0.9`` give derivatives of the complete *rigid* aircraft.  The
generalized forces keep their computed elastic part and their unsteady part; only the loads of the rigid-body motions
(and of a named control, or at zero incidence) are changed so that their steady totals equal the given numbers:

1. The aircraft is solved at k = 0 for one unit of every trim variable; ``c0`` are its five coefficients.
2. The missing ``d = c_given - c0`` is put on the panels as the smallest pressure change measured against the computed
   pressure, ``min sum dp^2 / |p|`` with ``C dp = d``:  ``dp = |p| C^T (C |p| C^T)^-1 d``.  The coefficients that
   were not given keep their computed value (``d = 0``) as far as the panels can hold them.
3. A column of the GAF table whose normalwash is a rigid motion, ``w = sum_v (a_v + i k/b b_v) w_v`` over the trim variables
   ``v``, receives ``sum_v (a_v + i k/b b_v) dp_v``.  Plunge is incidence ``-i k/b``, pitch is incidence plus pitch rate, and
   so on.  Elastic columns are left alone.  The gust column receives the increment of the local gust incidence at each
   box (vertical part: alpha, lateral part: -beta).

The increment is quasi-steady: it does not lag the motion.  The boxes inside a body keep their computed pressure, the
load of the body is changed on its own panels.
"""
from __future__ import annotations

import dataclasses

import numpy as np

from ..errors import InputError
from ..trim import (JIG, STATES_BY_SYMMETRY, aircraft_coefficient_rows, coefficient_vectors, trim_parameter_modes)
from .measured_spec import ZERO, specs

RIGID_FIT = 1e-3          # relative residual below which a column is a rigid-body motion
_BUSY = "_measured_inner"


def active(case) -> bool:
    return not case.extra.get(_BUSY) and any(k.startswith("aero_derivative") and k[15:].isdigit() for k in case.values)


class _Quiet:
    """An ``Output`` that keeps the auxiliary solution out of the log, the summary and the file list."""

    def __init__(self, out):
        self._out, self.summary = out, {}

    def log(self, *a, **k):
        pass

    file = stage = log

    def __getattr__(self, name):
        return getattr(self._out, name)


def reference(case, v: dict):
    """``(S modelled, c, b, point)`` the given derivatives refer to."""
    from .trim_routes import reference_lengths, reference_point
    S, c, b, x = reference_lengths(case.mesh, v, case)
    half = 1.0 if case.mesh.symmetry == "none" else 0.5
    if "aero_derivative_area" in v:
        S = half * float(v["aero_derivative_area"])
    p = v.get("aero_derivative_point")
    return (S, float(v.get("aero_derivative_chord", c)), float(v.get("aero_derivative_span", b)),
            reference_point(case, v, x) if p is None else np.asarray([float(t) for t in p]))


def _body_modes(case, nm: int):
    if "zona6" not in case.extra:
        return None
    from ..aero.zona6 import pad_body_modes
    return pad_body_modes(case.extra["zona6"]["body_modes"], nm)


def _steady(out, case, ref, c, b, controls, table_fn):
    """The case at k = 0 with one column per trim variable and named control (rigid aircraft)."""
    states = list(STATES_BY_SYMMETRY[case.mesh.symmetry])
    nm = case.modes.h_c.shape[1]
    idx = [list(case.modes.names).index(n) for n in controls]
    extra = dict(case.extra, **{_BUSY: True})
    extra.pop("zona6_model", None)
    modes = trim_parameter_modes(case.mesh, ref, states, c, b) + case.modes.select(idx)
    bm = _body_modes(case, nm)
    if bm is not None:
        from ..aero.zona6 import BodyModes, trim_parameter_body_modes
        z = dict(extra["zona6"])
        tb = trim_parameter_body_modes(z["bodies"], ref, states, c, b)
        z["body_modes"] = BodyModes(np.concatenate([tb.d, bm.d[..., idx]], -1), np.concatenate([tb.dx, bm.dx[..., idx]], -1))
        extra["zona6"] = z
    drop = ("gaf_file", "gaf_save", "qhh_file", "qhh_k_list", "qhh_mach", "gaf_mach_interp")
    aux = dataclasses.replace(case, modes=modes, extra=extra,
                              values={**{k: x for k, x in case.values.items() if k not in drop}, "k_list": [0.0]})
    return states, aux, table_fn(_Quiet(out), aux, True)


def _smallest_change(C, weight, d):
    """``dp`` of least ``sum dp^2 / weight`` with ``C dp = d``; None when the panels cannot carry ``d``."""
    s = np.abs(C) @ weight                                         # scale of each coefficient on these panels
    if np.any(s <= 0):
        return None
    A = C / s[:, None]
    dp = weight * (A.T @ np.linalg.lstsq((A * weight) @ A.T, d / s, rcond=1e-10)[0])
    return dp if np.allclose(C @ dp, d, rtol=1e-6, atol=1e-9 * max(1.0, float(np.abs(d).max()))) else None


def _contents(case, aux, states, ref, b_ref):
    """``(a, b, rigid)``: per column of the case the displacement-free part ``a`` (ns, nm) and the rate part ``b`` in units
    of the trim variables, ``w = a + i (k/bref) b``, and whether the column is a rigid motion."""
    ns = len(states)
    m, t = case.modes, aux.modes
    bm = _body_modes(case, m.h_c.shape[1])
    H, X, W = [m.h_c], [m.hx_c], [t.hx_c[:, :ns]]
    if bm is not None:
        n = case.extra["zona6"]["bodies"].normal
        nd = lambda q: np.einsum("bk,bkm->bm", n, q)               # noqa: E731
        H, X, W = H + [nd(bm.d)], X + [nd(bm.dx)], W + [nd(aux.extra["zona6"]["body_modes"].dx)[:, :ns]]
    H, X, W = np.vstack(H), np.vstack(X), np.vstack(W)
    size = np.linalg.norm(W, axis=0)
    on = size > 1e-9 * max(float(size.max()), 1e-300)
    a, r = np.zeros((ns, H.shape[1])), np.zeros((ns, H.shape[1]))
    a[on], r[on] = (np.linalg.lstsq(W[:, on], q, rcond=1e-10)[0] for q in (X, H))
    fit = np.ones(H.shape[1], bool)
    for q, z in ((X, a), (H, r)):
        q0 = np.linalg.norm(q, axis=0)
        fit &= np.linalg.norm(q - W @ z, axis=0) <= RIGID_FIT * q0 + 1e-12
    fit &= (np.linalg.norm(X, axis=0) + np.linalg.norm(H, axis=0)) > 0
    # sideways motions of a flat aircraft move no air normal to its panels, so only their names tell what they are
    x0 = float(np.asarray(case.extra["body_axes"]["ref"], float)[0]) if "body_axes" in case.extra else float(ref[0])
    if "beta" in states and not on[list(states).index("beta")]:
        ib, iy = list(states).index("beta"), list(states).index("yaw_rate")
        for j, n in enumerate(m.names):
            if n in ("sway", "lateral") and not fit[j]:
                r[ib, j], fit[j] = 1.0, True
            elif n == "yaw" and not fit[j]:
                a[ib, j], r[ib, j], r[iy, j], fit[j] = 1.0, float(ref[0]) - x0, -0.5 * b_ref, True
    return a, r, fit


def correct_table(out, case, tab, table_fn):
    """Add the increments of the given derivatives to the table of the case and report computed / given values."""
    v = case.values
    S, c, b, ref = reference(case, v)
    names = list(case.modes.names)
    states = list(STATES_BY_SYMMETRY[case.mesh.symmetry])
    off = {"symmetric": ("CY", "Cl", "Cn"), "antisymmetric": ("CL", "Cm")}.get(case.mesh.symmetry, ())
    rows, skipped = {}, []
    for s in specs(v):
        var = s["variable"]
        if not s["given"]:                                         # drag= alone: flaap.launcher.trim_drag
            continue
        given = {k: x for k, x in s["given"].items() if k not in off}
        known = var in states or (var == ZERO and JIG in names) or (var in names and var in case.controls)
        if given and known:
            rows.setdefault(var, {"key": s["key"], "given": {}})["given"].update(given)
        else:
            if var not in (*STATES_BY_SYMMETRY["none"], ZERO) and var not in case.controls and case.controls:
                raise InputError(f"{s['key']}: '{var}' is neither a trim variable nor a control of this model "
                                 f"({', '.join(case.controls)}).", field_name=s["key"], hint="variable=alpha")
            skipped.append(var)
    if skipped:
        out.log(f"  given stability derivatives not used here (no such variable in this run): {', '.join(skipped)}")
        out.summary["derivatives_not_used"] = sorted(set(skipped))
    if not rows:
        return tab
    ctrl = [n for n in rows if n not in states and n != ZERO] + ([JIG] if ZERO in rows else [])
    states, aux, at = _steady(out, case, ref, c, b, ctrl, table_fn)
    cols = states + ctrl
    total = aircraft_coefficient_rows(case.mesh, at, S, c, b, ref)
    nw = case.mesh.n
    sym = case.mesh.symmetry
    vec = coefficient_vectors(case.mesh.area, case.mesh.normal, case.mesh.force_point, S, c, b, ref, sym)
    p0 = np.real(at.cp[0])
    zb = getattr(at, "zona6_bodies", None)
    interior = np.zeros(nw, bool)
    if zb is not None:
        bp, interior = zb["bodies"], np.asarray(zb["interior"], bool)
        vb = coefficient_vectors(bp.area, -bp.normal, bp.centroid, S, c, b, ref, sym)
        vec = {k: np.r_[x * ~interior, vb[k]] for k, x in vec.items()}
        p0 = np.vstack([p0 * ~interior[:, None], np.real(zb["cp"][0])])
    dp, computed, final = {}, {}, {}
    for var, r in rows.items():
        j = cols.index(JIG if var == ZERO else var)
        order = list(r["given"])
        d = np.array([r["given"][k] - total[k][j] for k in order])
        tag = "0" if var == ZERO else f"_{var}"
        for k in order:
            computed[k + tag], final[k + tag] = float(total[k][j]), float(r["given"][k])
        # coefficients that were not given keep their computed value where the panels allow it
        keep = [k for k in vec if k not in order and k not in off and np.any(vec[k])]
        main = np.abs(p0[:, 0])                                    # incidence (symmetric) or sideslip (antisymmetric)
        tries = [np.abs(p0[:, j])] if var != ZERO else []
        weights = [w for w in (*tries, main, np.r_[~interior, np.ones(len(p0) - nw)].astype(float)) if w.any()]
        x = None
        for more in ([keep, []] if keep else [[]]):
            C = np.array([vec[k] for k in order + more])
            x = next((y for y in (_smallest_change(C, w, np.r_[d, np.zeros(len(more))]) for w in weights) if y is not None), None)
            if x is not None:
                break
        if x is not None and keep and not more:
            out.log(f"  {r['key']}: {', '.join(keep)} of {var} change too; the panels cannot hold them")
        if x is None:
            raise InputError(f"{r['key']}: the aerodynamic panels cannot carry {' and '.join(order)} of {var}: no panel has a "
                             "force in that direction (a side force needs a fin, dihedral or a body).", field_name=r["key"],
                             hint="remove that derivative or model the surface that makes the force")
        dp[var] = x
    zero = np.zeros(len(p0))
    D = np.stack([dp.get(s, zero) for s in states], 1)             # (panels, states)
    a, rate, rigid = _contents(case, aux, states, ref, b)
    kb = 1j * np.asarray(tab.k, float) / case.bref
    nm = len(names)
    inc = np.zeros((len(tab.k), len(p0), nm), complex)
    for j, n in enumerate(names):
        if n in dp:                                                # a trim variable or control of the run by name
            inc[:, :, j] = dp[n]
        elif n == JIG:
            inc[:, :, j] = dp.get(ZERO, zero)
        elif n not in case.controls and rigid[j]:
            inc[:, :, j] = (D @ a[:, j])[None] + kb[:, None] * (D @ rate[:, j])[None]
    # trim-variable columns about another point or with other lengths than the given derivatives
    for j, n in enumerate(names):
        if n in states and rigid[j]:
            inc[:, :, j] = (D @ a[:, j])[None] + kb[:, None] * (D @ rate[:, j])[None]
    from ..aero.gaf import gust_origin
    from ..gust_shapes import effective_direction
    g = effective_direction(getattr(case.mesh, "gust_dir", None) if getattr(case.mesh, "gust_dir", None) is not None
                            else (0.0, 0.0, 1.0), sym)
    x = case.mesh.force_point[:, 0]
    if zb is not None:
        x = np.r_[x, bp.centroid[:, 0]]
    phase = np.exp(-kb[:, None] * (x - gust_origin(case.mesh))[None])
    ginc = phase * (g[2] * dp.get("alpha", zero) - g[1] * dp.get("beta", zero))[None]
    HA = case.modes.h_f * (case.mesh.area * ~interior)[:, None]
    if zb is not None:
        bm = _body_modes(case, nm)
        HA = np.vstack([HA, -np.einsum("bk,bkm->bm", bp.normal, bm.d) * bp.area[:, None]])
    res = dataclasses.replace(tab, Q=tab.Q + np.einsum("pi,kpj->kij", HA, inc),
                              Qg=None if tab.Qg is None else tab.Qg + ginc @ HA,
                              cp=None if tab.cp is None else tab.cp + inc[:, :nw],
                              cpg=None if tab.cpg is None else tab.cpg + ginc[:, :nw])
    for k, q in vars(tab).items():                                 # attributes other modules attached to the table
        if k not in res.__dict__ and not k.startswith(("_spl", "_dspl")):
            setattr(res, k, q)
    tz = getattr(tab, "zona6_bodies", None)
    if tz is not None:
        res.zona6_bodies = dict(tz, cp=tz["cp"] + inc[:, nw:], cpg=None if tz.get("cpg") is None else tz["cpg"] + ginc[:, nw:])
        zm = case.extra.get("zona6_model")
        if zm is not None:
            zm.body_cp, zm.body_cpg = res.zona6_bodies["cp"], res.zona6_bodies["cpg"]
    moved = [n for j, n in enumerate(names) if n not in case.controls and rigid[j] and np.any(inc[:, :, j])]
    out.log("  given stability derivatives (complete rigid aircraft, per rad) replace the computed ones:")
    for k in final:
        out.log(f"    {k:<16s} computed {computed[k]:10.4f}   given {final[k]:10.4f}")
    if moved:
        out.log(f"    changed columns: {', '.join(moved)}; elastic modes keep their computed loads")
    out.summary["derivatives_computed"], out.summary["derivatives_given"] = computed, final
    return res


def measured_table(out, case, keep_cp, table_fn):
    """The GAF table of the case (``table_fn``) with the given stability derivatives."""
    case.extra[_BUSY] = True
    try:
        return correct_table(out, case, table_fn(out, case, keep_cp), table_fn)
    finally:
        case.extra.pop(_BUSY, None)
