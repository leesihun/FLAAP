"""``asym_massN``: flutter of a symmetric aircraft that carries a store on one side only, from a half model.

The aerodynamics and the bare aircraft are symmetric about y = 0, so the symmetric (S) and the antisymmetric (A) modes
do not feel each other; the mass on one side is the only thing that couples them.  In the scaling of the half model
(generalized masses and forces of the half y >= 0) the equations of the whole aircraft are

    M = diag(m_S, m_A) + 1/2 m Phi_p^T Phi_p ,   K = diag(k_S, k_A) ,   Q(k) = diag(Q_S(k), Q_A(k))

with ``Phi_p`` the motion of the store point in the S and the A modes (right half) and ``m_S``, ``m_A`` half of the
generalized masses of the whole aircraft.  The factor 1/2 is the same halving: a store of mass m on *both* sides gives
``m Phi_p^T Phi_p`` in each diagonal block and nothing between S and A, which is what a half model has always had.  The
sum is exact for the modes in use; it is not a new eigenvalue problem of the finite elements, so a heavy store
needs enough modes (the log says so).

A structure of the whole aircraft gives both sets of modes itself.  A structure of one half only gives one set:
a wing clamped at the root has the same modes in both, any other one needs ``asym_other_half`` (the half model with the
other conditions at the plane of symmetry).
"""
from __future__ import annotations

import dataclasses
from pathlib import Path

import numpy as np

from ..aero.gaf import GAFTable
from ..errors import InputError
from ..structures.modal import ModalModel
from . import runner as R
from . import words_spec as W
from .builder import build_case
from .flutter_asym_spec import OTHER, OTHER_HALF, mass_keys, parse_mass

PURITY = 0.8            # a mode below this mixes the two symmetries (same limit as builder._select_parity)
K_KEYS = ("mach", "bref", "k_list", "kmin", "kmax", "nk", "k_spacing", "aero_method", "damping", "density", "altitude",
          "velocities")


def _fail(msg, key, hint=None):
    raise InputError(msg, field_name=key, hint=hint)


def _full_span(nodes) -> bool:
    y = np.asarray(nodes, float)[:, 1]
    return bool(y.min() < -0.25 * np.ptp(y) and y.max() > 0.25 * np.ptp(y))


def _other_values(v, base, sym, key, log):
    """(values, base folder) of the half model with the other symmetry."""
    name = v.get(OTHER_HALF)
    if name in (None, "", "none"):
        return {**v, "symmetry": OTHER[sym]}, base
    from .parser import parse_config
    from .specs import _resolve_one
    p = Path(str(name)).expanduser()
    p = p if p.is_absolute() else Path(base) / p
    pc = parse_config(p)
    w, rep = _resolve_one(pc)
    if rep.has_errors():
        d = next(d for d in rep.diagnostics if d.severity.name == "ERROR")
        _fail(f"{p.name} has an error: {d.message}", OTHER_HALF)
    if w.get("symmetry") != OTHER[sym]:
        _fail(f"{p.name} has symmetry {w.get('symmetry')}; the other half model must be {OTHER[sym]}.", OTHER_HALF)
    for k in K_KEYS:                                       # the flight condition is that of this case
        w.pop(k, None)
        if k in v:
            w[k] = v[k]
    log(f"half model of the other symmetry: {p.name}")
    return w, pc.base_dir


def _motion(modal, xyz):
    """Translation and rotation (3, nm) of a point rigidly attached to the nearest structural node, the node, the arm."""
    nodes = np.asarray(modal.nodes, float)
    i = int(np.argmin(np.linalg.norm(nodes - xyz, axis=1)))
    r = xyz - nodes[i]
    sh = np.asarray(modal.shapes, float)[i]
    return sh[:3] + np.cross(sh[3:].T, r).T, sh[3:], i, float(np.linalg.norm(r))


def mass_matrix(sym_modal, anti_modal, rows, full: bool):
    """Mass matrix (half-model scaling) of the masses ``rows`` = [[x, y, z, m, Ixx, Iyy, Izz], ...] on the columns
    [S modes, A modes], and per mass the node and the distance to it."""
    ns = sym_modal.nmodes
    sign = np.ones(ns + anti_modal.nmodes)
    D, info = np.zeros((sign.size, sign.size)), []
    for x in rows:
        p, m, J = np.array(x[:3], float), float(x[3]), np.array(x[4:7], float)
        s = sign.copy()
        if not full and p[1] < 0:                          # left side of a half structure: the mirror image, A reversed
            p[1] = -p[1]
            s[ns:] = -1.0
        a, b = _motion(sym_modal, p), _motion(anti_modal, p)
        u, th = np.hstack([a[0], b[0]]) * s, np.hstack([a[1], b[1]]) * s
        D += 0.5 * (m * u.T @ u + th.T @ (J[:, None] * th))
        info.append({"node": a[2], "distance": a[3]})
    return D, info


def _aero_modes(case):
    """The case without control columns (this solution has none)."""
    n = case.modal.nmodes
    return case if case.modes.nm == n else dataclasses.replace(
        case, modes=case.modes.select(range(n)), names=list(case.names[:n]), controls=[])


def _table(ts, ta, names):
    """Block-diagonal GAF table of the two halves."""
    if ts.k.shape != ta.k.shape or np.max(np.abs(ts.k - ta.k)) > 1e-12:
        raise ValueError("the two half models have different reduced frequencies")
    n, m = ts.Q.shape[1], ta.Q.shape[1]
    Q = np.zeros((ts.k.size, n + m, n + m), complex)
    Q[:, :n, :n], Q[:, n:, n:] = ts.Q, ta.Q
    cp = None if ts.cp is None or ta.cp is None else np.concatenate([ts.cp, ta.cp], axis=2)
    return GAFTable(ts.k, Q, None, ts.mach, ts.bref, names, cp, None, sectional=ts.sectional and ta.sectional)


def build(out, v, base):
    """``(case, table)``: the two half models as one, with the masses of ``asym_massN`` in ``case.M``."""
    from ..aero.shared import shared
    keys = mass_keys(v)
    k0, log = keys[0], out.log
    rows = []
    for k in keys:
        try:
            rows.append(parse_mass(v[k]))
        except ValueError as exc:
            _fail(f"{W.label(k)} {exc}.", k, f"{k} 1.2, 5.0, -0.3, 80")
    first = build_case(v, base)
    sym = getattr(first.mesh, "symmetry", v.get("symmetry", "none"))
    if sym not in OTHER:
        _fail(f"{W.label(k0)} needs a half model; this case models both sides.", "symmetry", "symmetry symmetric")
    if not isinstance(first.modal, ModalModel):
        _fail(f"{W.label(k0)} needs mode shapes at structural nodes; structure {v.get('structure')} has none.", k0)
    full = "half_model_mass_factor" in first.extra
    if full != _full_span(first.modal.nodes):
        raise ValueError("cannot decide whether the structure is a whole aircraft or one half")
    if not full and not v.get(OTHER_HALF):
        f = np.asarray(first.modal.freq_hz)
        if f.min() <= 1e-3 * max(f.max(), 1e-12):
            _fail(f"{W.label(k0)}: the structure is one half of an aircraft that is free to move, so its {sym} modes say nothing "
                  f"about the {OTHER[sym]} ones. Give the half model with the other conditions at the plane of symmetry.",
                  OTHER_HALF, f"{OTHER_HALF} config_{OTHER[sym]}.txt")
        log("  structure of one half, held at the root: the same modes are used for both symmetries")
    log(f"store on one side: the {OTHER[sym]} half model")
    w, base2 = _other_values(v, base, sym, k0, log)
    second = build_case(w, base2)
    if second.mesh.n != first.mesh.n or np.max(np.abs(second.mesh.corners - first.mesh.corners)) > 1e-6 * max(
            float(np.ptp(first.mesh.corners)), 1e-12):
        _fail("The two half models do not have the same aerodynamic panels.", OTHER_HALF)
    if not isinstance(second.modal, ModalModel) or (not full and _full_span(second.modal.nodes)):
        _fail("The two half models must both be structures of one half.", OTHER_HALF)
    first, second = _aero_modes(first), _aero_modes(second)
    for c in (first, second):
        for lab, (_, pur) in (c.extra.get("mode_parity") or {}).items():
            if pur < PURITY:
                _fail(f"{W.label(k0)}: {lab} is neither symmetric nor antisymmetric (purity {pur:.2f}). The bare aircraft must "
                      "be symmetric about y = 0; an aircraft that is not needs a model of both sides.", "symmetry",
                      "symmetry none")
    if full and first.extra.get("mode_parity") is None:
        _fail(f"{W.label(k0)}: the symmetry of the modes cannot be decided (the nodes have no mirror nodes about y = 0).",
              "symmetry", "symmetry none")
    with shared():
        t1, t2 = R.gaf_table(out, first), R.gaf_table(out, second)
    (cs, ts), (ca, ta) = ((first, t1), (second, t2)) if sym == "symmetric" else ((second, t2), (first, t1))
    return _combine(cs, ca, ts, ta, rows, keys, full, first, out)


def _combine(cs, ca, ts, ta, rows, keys, full, first, out):
    ms, ma, log = cs.modal, ca.modal, out.log
    if ms.nodes.shape != ma.nodes.shape or np.max(np.abs(ms.nodes - ma.nodes)) > 1e-6 * max(float(np.ptp(ms.nodes)), 1e-12):
        _fail("The two half models do not have the same structural nodes.", OTHER_HALF)
    names = [f"sym {n}" for n in cs.names] + [f"anti {n}" for n in ca.names]
    ns, n = ms.nmodes, ms.nmodes + ma.nmodes
    vis = None
    if ms.viscous is not None or ma.viscous is not None:
        vis = np.zeros((n, n))
        vis[:ns, :ns] = 0.0 if ms.viscous is None else ms.viscous
        vis[ns:, ns:] = 0.0 if ma.viscous is None else ma.viscous
    cat = lambda a: np.concatenate([np.asarray(getattr(ms, a)), np.asarray(getattr(ma, a))])   # noqa: E731
    modal = ModalModel(ms.nodes, np.concatenate([ms.shapes, ma.shapes], axis=2), cat("omega"), cat("gen_mass"),
                       cat("damping"), ms.fe, ms.name, list(names), ms.node_ids, vis)
    D, info = mass_matrix(ms, ma, rows, full)
    M = np.diag(modal.gen_mass) + D
    extra = {k: x for k, x in first.extra.items()
             if k not in ("mode_parity", "modes_left_out", "force_transfer", "spline_plan", "zona6", "flutter_C", "flutter_Kh")}
    extra["hinge_MKC"] = (M, np.asarray(modal.K, float), np.asarray(modal.C(), float))
    case = dataclasses.replace(first, modal=modal, modes=cs.modes + ca.modes, names=names, controls=[], extra=extra)
    case.modes.names = list(names)
    f0, f1 = np.sort(modal.freq_hz), _frequencies(M, modal.K)
    d = np.sqrt(np.diag(M))
    couple = float(np.max(np.abs(M[:ns, ns:] / np.outer(d[:ns], d[ns:])))) if 0 < ns < n else 0.0
    table = []
    for k, x, i in zip(keys, rows, info):
        node = i["node"] if ms.node_ids is None else int(ms.node_ids[i["node"]])
        table.append({"x": x[0], "y": x[1], "z": x[2], "mass": x[3], "node": node, "distance": R._num(i["distance"])})
        log(f"  {k}: {x[3]:g} kg at ({x[0]:g}, {x[1]:g}, {x[2]:g}) m, on the {'right' if x[1] > 0 else 'left' if x[1] < 0 else 'centre'} "
            f"side, rigidly attached to node {node} at {i['distance']:.4g} m")
    log(f"  symmetric modes {ns}, antisymmetric modes {n - ns}; largest mass coupling between them {couple:.4g} (0 = none, 1 = full)")
    log("  frequencies without the store [Hz]: " + ", ".join(f"{x:.4g}" for x in f0))
    log("  frequencies with the store [Hz]:    " + ", ".join(f"{x:.4g}" for x in f1))
    log("  the store is added on the modes in use (they are not computed again): repeat with more modes when it is heavy")
    out.summary["asym_mass"] = {k: t for k, t in zip(keys, table)}
    out.summary["asym_mass_coupling"] = R._num(couple)
    out.summary["asym_frequencies_hz"] = R.jlist(f1, 8)
    tab = _table(ts, ta, names)
    R._keep(out, "gaf", (case, tab))
    return case, tab


def _frequencies(M, K):
    from scipy.linalg import eigh
    w2 = eigh(np.asarray(K, float), M, eigvals_only=True)
    return np.sqrt(np.maximum(w2, 0.0)) / (2 * np.pi)
