"""Element stresses over a time response (key ``element_stress`` of the routes gust, maneuver, transient and ase / force).

At every instant the net nodal loads - air load of the box pressures, inertia ``-M phi eta''`` and the applied loads -
are put on the finite-element model as a static load (mode acceleration), as the trim does with its loads.  The nodal
load is linear in the response ``x(t)`` = (box pressures, modal accelerations, applied loads), and a response of
thousands of instants moves in a small space: the singular vectors of the scaled history give some tens of load
vectors, the static solution and the stress recovery are made once for each of them, and the stress components of every
element at every instant follow by superposition.  The von Mises and principal stresses are not linear and are formed
at each instant.  The largest stress of an element is therefore the largest over the whole record, not that of
selected instants.

With a trimmed flight before the response (``initial_trim``) its static solution is added: total stresses.  Without it
they are the increments of the response.

Continuous turbulence: the square root of the PSD times the frequency response takes the place of the time history.  The
sum of squares over the frequency lines is the variance of a stress component, and that of the von Mises stress its mean
square, because the square of the von Mises stress is a quadratic form of the components.

Imported modes with their element stresses (key ``mode_stress_file``, :mod:`flaap.io.mode_stress`) have no
finite-element model to solve.  :class:`ModalStressHistory` adds up the stresses of the modes with the modal coordinates
of the response instead (mode displacement method); everything after that - envelope, histories, turbulence - is the same.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field

import numpy as np

from .stress import GROUP_WORDS, element_groups, principal, recover, static_displacement, von_mises

LABEL = re.compile(r"^element(\d+)\.([A-Za-z]\w*)$", re.I)
UNSIGNED = ("von_mises", "von_mises_bottom", "von_mises_top", "principal_max", "principal_min", "stress_max", "stress_min")
TOLERANCE = 1e-9                   # singular values of the scaled load history that are dropped (relative)
_SKIP = ("element", "bending_included")
_QUADRATIC = re.compile(r"^(von_mises.*|principal_.*|stress_(max|min)|s[ab]_(max|min))$", re.I)


@dataclass
class Record:
    """One response: ``dp`` (nt, boxes) [Pa] or None, ``acc`` (nt, ns) modal accelerations, ``ext`` (nt, n) factors of the
    applied nodal loads (:class:`StressHistory` ``patterns``)."""
    name: str
    t: np.ndarray
    dp: np.ndarray | None
    acc: np.ndarray
    ext: np.ndarray | None = None
    sign: float = 1.0
    eta: np.ndarray | None = None      # (nt, ns) modal coordinates, for the stresses of imported modes


@dataclass
class _Table:
    """Stress components of one kind of element for every basis load: ``C`` (r, ne, nk), ``P`` (r, ne, np) bar points."""
    kind: str
    ids: np.ndarray
    keys: list
    C: np.ndarray
    P: np.ndarray | None
    ends: list = field(default_factory=list)      # per bar: number of points of end a, of end b
    fixed: list = field(default_factory=list)     # per element: what does not depend on the load


def _tables(solutions) -> dict:
    """Tables of the results ``[recover(...)]`` of the basis loads."""
    out = {}
    for kind in ("shells", "bars", "rods", "panels", "solids"):
        rows = [s[kind] for s in solutions]
        if not rows or not rows[0]:
            continue
        keys = []
        for r in rows[0]:
            keys += [k for k in r if not k.startswith("_") and k not in _SKIP and not _QUADRATIC.match(k) and k not in keys]
        C = np.array([[[r.get(k, np.nan) for k in keys] for r in s] for s in rows], float)
        P, ends = None, []
        if kind == "bars":
            ends = [tuple(len(p) for p in r["_points"]) for r in rows[0]]
            n = max(a + b for a, b in ends)
            P = np.array([[np.r_[r["_points"][0], r["_points"][1], np.full(n - sum(e), np.nan)] for r, e in zip(s, ends)]
                          for s in rows], float)
        out[kind] = _Table(kind, np.array([int(r["element"]) for r in rows[0]]), keys, C, P, ends,
                           [{k: r[k] for k in ("_centre", "_nodes", "bending_included") if k in r} for r in rows[0]])
    return out


def joined_tables(a: dict, b: dict) -> dict:
    """The tables of two sets of basis loads one after the other (``r`` of a, then of b), for the elements that both have."""
    out = {}
    for kind in a:
        p, q = a[kind], b.get(kind)
        if q is None:
            continue
        at = {str(e): j for j, e in enumerate(q.ids)}
        i = [j for j, e in enumerate(p.ids) if str(e) in at and (not p.ends or p.ends[j] == q.ends[at[str(e)]])]
        k = [n for n in p.keys if n in q.keys]
        if not i or not k and p.P is None:
            continue
        j = [at[str(p.ids[n])] for n in i]
        C = np.concatenate([p.C[:, i][:, :, [p.keys.index(n) for n in k]], q.C[:, j][:, :, [q.keys.index(n) for n in k]]])
        P = None
        if p.P is not None and q.P is not None:
            m = min(p.P.shape[2], q.P.shape[2])            # beyond it: only padding of bars that were left out
            P = np.concatenate([p.P[:, i, :m], q.P[:, j, :m]])
        out[kind] = _Table(kind, p.ids[i], k, C, P, [p.ends[n] for n in i] if p.ends else [],
                           [p.fixed[n] for n in i] if p.fixed else [])
    return out


def _comp(tab: _Table, V, names):
    return np.stack([V[..., tab.keys.index(n)] for n in names], axis=-1)


def _derived(tab: _Table, V, P) -> dict:
    """The results that are not linear in the load, from the components ``V`` (..., nk) and the bar points ``P``."""
    if tab.kind == "shells":
        f = {s: _comp(tab, V, [f"{c}_{s}" for c in ("sx", "sy", "txy")]) for s in ("bottom", "top")}
        vb, vt = von_mises(f["bottom"]), von_mises(f["top"])
        p = [principal(f[s]) for s in ("bottom", "top")]
        return {"von_mises": np.maximum(vb, vt), "von_mises_bottom": vb, "von_mises_top": vt,
                "principal_max": np.maximum(p[0][0], p[1][0]), "principal_min": np.minimum(p[0][1], p[1][1])}
    if tab.kind == "solids":
        s = _comp(tab, V, ("sx", "sy", "sz", "txy", "tyz", "tzx"))
        hi, lo = principal(s)
        return {"von_mises": von_mises(s), "principal_max": hi, "principal_min": lo}
    if tab.kind == "bars":
        return {"stress_max": np.nanmax(P, axis=-1), "stress_min": np.nanmin(P, axis=-1)}
    return {}


_PLY = re.compile(r"^ply\d+_s[12]$")


def _rank(tab: _Table, V, P):
    """Stress that ranks an element (:func:`flaap.stress._size`), (...,) of (..., nk)."""
    if tab.kind == "shells":
        return np.maximum(*(von_mises(_comp(tab, V, [f"{c}_{s}" for c in ("sx", "sy", "txy")])) for s in ("bottom", "top")))
    if tab.kind == "solids":
        return von_mises(_comp(tab, V, ("sx", "sy", "sz", "txy", "tyz", "tzx")))
    if tab.kind == "bars":
        return np.nanmax(np.abs(P), axis=-1)
    if tab.kind == "layers":
        return np.nanmax(np.abs(V[..., [i for i, k in enumerate(tab.keys) if _PLY.match(k)]]), axis=-1)
    if tab.kind in ("points", "quantities"):
        return np.abs(V[..., 0])
    return np.abs(V[..., tab.keys.index("axial_stress" if tab.kind == "rods" else "shear_stress")])


class StressHistory:
    """Stresses of ``case`` over the ``records``.  ``patterns``: ``[(row in nm.nodes, p (6,))]`` of the applied loads.
    ``steady``: ``(u, info)`` of a static solution to add (:func:`flaap.stress.static_displacement`)."""

    def __init__(self, case, nm, records, patterns=(), steady=None):
        groups, sections, nodes, unit = element_groups(case)
        if not groups:
            raise ValueError("this structure has no finite elements with stresses (it needs a Nastran bulk deck, the plate, or "
                             "a shell / solid mesh)")
        if nm is None:
            raise ValueError("this structure has no nodal masses")
        if nm.mass_factor != 1.0:
            raise ValueError("not available for a full-span structure with a half aerodynamic model (the loads act on one half "
                             "only)")
        self.case, self.nm, self.records, self.patterns = case, nm, list(records), list(patterns)
        V = self._basis()
        ls = unit[0]
        us = np.array([1 / ls, 1 / ls, 1 / ls, 1, 1, 1])
        sol = [recover(groups, sections, nodes, static_displacement(case, nm, self.load(v))[0] * us, unit) for v in V]
        if steady is not None:
            sol.append(recover(groups, sections, nodes, np.asarray(steady[0], float) * us, unit))
        self.steady = steady is not None
        if not sol:                                                            # a response without any load
            sol = [recover(groups, sections, nodes, np.zeros((nm.nn, 6)), unit)]
            self.coef = [np.zeros((r.t.size, 1)) for r in self.records]
        self.tables = _tables(sol)
        self.recover = lambda u: recover(groups, sections, nodes, u * us, unit)

    # -------------------------------------------------------------- loads
    def _split(self, x):
        nb = 0 if self.records[0].dp is None else self.records[0].dp.shape[1]
        ns = self.records[0].acc.shape[1]
        return (None if not nb else x[:nb]), x[nb:nb + ns], x[nb + ns:]

    def load(self, x) -> np.ndarray:
        """Net nodal loads (Nn, 6) of one row ``x`` of the response."""
        from .loads_net import _net_nodal
        dp, acc, ext = self._split(np.asarray(x, float))
        F = _net_nodal(self.case, self.nm, dp, acc)[0]
        for a, (j, p) in zip(ext, self.patterns):
            F[j] += a * np.asarray(p, float)
        return F

    def row(self, i: int, k: int) -> np.ndarray:
        r = self.records[i]
        return r.sign * np.concatenate([a[k] for a in (r.dp, r.acc, r.ext) if a is not None])

    def _basis(self) -> np.ndarray:
        """Rows = basis load vectors in the space of ``x``; sets ``coef`` (per record (nt, r)) and ``residual``."""
        from .loads_net import _has_bodies
        r0, nm = self.records[0], self.nm
        w = []
        if r0.dp is not None:
            area = [np.asarray(self.case.mesh.area, float)]
            if _has_bodies(self.case):
                area.append(np.asarray(self.case.extra["zona6_model"].bodies.area, float))
            w.append(np.concatenate(area))
        w.append(np.abs(nm.mul_M(nm.Phi[:, :r0.acc.shape[1]])).sum(0))
        if r0.ext is not None:
            w.append(np.array([np.abs(p).max() for _, p in self.patterns], float))
        w = np.concatenate(w)
        X = [np.hstack([a for a in (r.dp, r.acc, r.ext) if a is not None]) * w for r in self.records]
        seen, n = set(), 0                                                     # the two signs of a gust share a history
        rows = [x for r, x in zip(self.records, X) if (k := id(r.acc)) not in seen and not seen.add(k)]
        n = sum(x.shape[0] for x in rows)
        step = max(1, int(np.ceil(n * w.size * min(n, w.size) / 2e10)))        # long records: a sample finds the space
        U, s, Vt = np.linalg.svd(np.vstack([x[::step] for x in rows]), full_matrices=False)
        keep = s > TOLERANCE * s[0] if s.size and s[0] > 0 else np.zeros(s.size, bool)
        Vt = Vt[keep]
        self.coef = [r.sign * x @ Vt.T for r, x in zip(self.records, X)]
        big = max(float(np.linalg.norm(x, axis=1).max()) for x in rows)
        self.residual = 0.0 if big == 0 else max(float(np.linalg.norm(x - (x @ Vt.T) @ Vt, axis=1).max()) for x in rows) / big
        return Vt / np.where(w > 0, w, 1.0)

    def _coef(self, i: int):
        c = self.coef[i]
        return np.c_[c, np.ones(c.shape[0])] if self.steady else c

    # -------------------------------------------------------------- results
    def _values(self, tab: _Table, c, e=slice(None)):
        """Components (nt, ne, nk) and bar points of the instants with the coefficients ``c`` (nt, r)."""
        V = np.tensordot(c, tab.C[:, e], axes=(1, 0))
        return V, None if tab.P is None else np.tensordot(c, tab.P[:, e], axes=(1, 0))

    def envelope(self) -> dict:
        """``{kind: [record]}``: every element at the instant of its largest stress, with ``t`` and ``run``."""
        self.worst = None                              # (stress, kind, element row, record, instant)
        out = {}
        for kind, tab in self.tables.items():
            ne = tab.ids.size
            best, at = np.full(ne, -1.0), np.zeros((ne, 2), int)
            nc = max(1, int(4e6 // (ne * (len(tab.keys) + (0 if tab.P is None else tab.P.shape[2])))))
            for i in range(len(self.records)):
                c = self._coef(i)
                for a in range(0, c.shape[0], nc):
                    z = _rank(tab, *self._values(tab, c[a:a + nc]))            # (nt, ne)
                    k = z.argmax(0)
                    zk = z[k, np.arange(ne)]
                    up = zk > best * (1 + 1e-12)
                    best[up], at[up, 0], at[up, 1] = zk[up], i, a + k[up]
            c = np.array([self._coef(i)[k] for i, k in at])                    # (ne, r)
            V = np.einsum("er,rek->ek", c, tab.C)
            P = None if tab.P is None else np.einsum("er,rek->ek", c, tab.P)
            rows = self._rows(tab, V, P)
            for r, (i, k) in zip(rows, at):
                r["t"] = float(self.records[i].t[k])
                if len(self.records) > 1:
                    r["run"] = self.records[i].name
            out[kind] = rows
            j = int(best.argmax())
            if self.worst is None or self.worst[1] == "quantities" or best[j] > self.worst[0] and kind != "quantities":
                self.worst = (float(best[j]), kind, j, int(at[j, 0]), int(at[j, 1]))
        self.critical = {k: max(range(len(r)), key=lambda j, r=r, t=self.tables[k]: _row_size(t, r[j])) for k, r in out.items()}
        return out

    @staticmethod
    def _rows(tab: _Table, V, P) -> list:
        """Result records in the order of :func:`flaap.stress.recover` from (ne, nk) components."""
        D = _derived(tab, V, P)
        first = () if tab.kind == "bars" else tuple(D)
        rows = []
        for j, e in enumerate(tab.ids):
            r = {"element": _id(e), **{k: D[k][j] for k in first}}
            r.update({k: V[j, i] for i, k in enumerate(tab.keys) if not np.isnan(V[j, i])})
            if tab.kind == "bars":
                r.update({k: D[k][j] for k in D})
                na, nb = tab.ends[j]
                for tag, p in (("a", P[j, :na]), ("b", P[j, na:na + nb])):
                    if tab.fixed[j].get("bending_included"):
                        r[f"s{tag}_max"], r[f"s{tag}_min"] = p.max(), p.min()
            r.update(tab.fixed[j])
            rows.append(r)
        return rows

    def find(self, label: str):
        """``(table, element row, result name)`` of ``element<ID>.<result>``; ValueError in words."""
        named = [(t, j) for k in ("points", "quantities") if (t := self.tables.get(k)) is not None for j in range(len(t.ids))]
        for t, j in named:
            if str(t.ids[j]).lower() == str(label).strip().lower():
                return t, j, "value"
        m = LABEL.match(str(label).strip())
        if m is None:
            raise ValueError(f"{label}: write elementID.result, such as element110.sa1 or element12.von_mises"
                             + (f", or a name of the stress file, such as {named[0][0].ids[named[0][1]]}" if named else ""))
        e, key, others = int(m.group(1)), m.group(2), []
        for tab in self.tables.values():
            j = np.where(tab.ids == e)[0] if tab.kind not in ("points", "quantities") else np.zeros(0, int)
            if j.size:
                have = {k.lower(): k for i, k in enumerate(tab.keys) if not np.isnan(tab.C[0, j[0], i])}
                have.update({k.lower(): k for k in self._derived_names(tab)})
                if key.lower() in have:
                    return tab, int(j[0]), have[key.lower()]
                others += have.values()                                        # the plies are a table of their own
        if others:
            raise ValueError(f"{label}: element {e} has no result {key}; it has {', '.join(others)}")
        raise ValueError(f"{label}: the structure has no element {e} with stresses")

    @staticmethod
    def _derived_names(tab):
        return {"shells": ("von_mises", "von_mises_bottom", "von_mises_top", "principal_max", "principal_min"),
                "solids": ("von_mises", "principal_max", "principal_min"), "bars": ("stress_max", "stress_min")}.get(tab.kind, ())

    def history(self, label: str, i: int) -> np.ndarray:
        """History (nt,) of ``element<ID>.<result>`` in record ``i``."""
        tab, j, key = self.find(label)
        V, P = self._values(tab, self._coef(i), slice(j, j + 1))
        if key in tab.keys:
            return V[:, 0, tab.keys.index(key)]
        return _derived(tab, V, P)[key][:, 0]

    def check(self) -> dict:
        """The worst instant solved directly: ``info`` of the static solution and ``difference`` of the largest stress."""
        _, kind, j, i, k = self.worst
        u, info = static_displacement(self.case, self.nm, self.load(self.row(i, k)))
        r = self.recover(u)[kind][j]
        got, tab = self._coef(i)[k].copy(), self.tables[kind]
        if self.steady:
            got[-1] = 0.0
        V, P = self._values(tab, got[None], slice(j, j + 1))
        a, b = float(_rank(tab, V, P)[0, 0]), _row_size(tab, r)
        return {**info, "difference": abs(a - b) / max(abs(b), 1e-300) if max(a, b) > 0 else 0.0}


def _id(e):
    return e if isinstance(e, str) else int(e)


class ModalStressHistory(StressHistory):
    """Stresses of imported modes (:class:`flaap.io.mode_stress.ModeStress`) times their modal coordinates.  ``steady``:
    ``(modal coordinates of the file's modes, info)`` of a trimmed flight to add."""

    def __init__(self, case, records, steady=None):
        ms = case.extra["mode_stress"]
        T, self.residual = ms.coordinates(case)
        self.case, self.nm, self.records, self.patterns = case, None, list(records), []
        self.tables, self.steady = ms.tables, steady is not None
        self.offset = 0.0 if steady is None else np.asarray(steady[0], float)
        if any(r.eta is None for r in self.records):
            raise ValueError("the response has no modal coordinates")
        self.coef = [r.sign * r.eta @ T.T for r in self.records]

    def _coef(self, i: int):
        return self.coef[i] + self.offset

    def check(self) -> dict:
        return {"method": MODAL_METHOD, "unbalanced": 0.0, "directions": [], "difference": 0.0}


MODAL_METHOD = "sum of the stresses of the imported modes (mode displacement)"


def _history(case, nm, records, patterns=(), steady=None) -> StressHistory:
    if case.extra.get("mode_stress") is None:
        return StressHistory(case, nm, records, patterns, steady)
    h = ModalStressHistory(case, records, steady)
    if h.residual > 1e-3:
        from .notices import warn
        warn(f"element_stress: the mode shapes of this case are not combinations of the imported modes (residual "
             f"{100 * h.residual:.2g} %); the stresses carry that error")
    return h


def _view(case, nm):
    """What the figure needs of the structure: ``nodes`` in aerodynamic axes."""
    from types import SimpleNamespace
    ms = case.extra.get("mode_stress")
    return nm if ms is None else SimpleNamespace(nodes=ms.aero_nodes(case), mass_factor=1.0)


def nodal_model(case):
    """Nodal mass model of the case; with imported mode stresses it is not needed (None)."""
    from .loads_net import nodal_mass_model
    return None if case.extra.get("mode_stress") is not None else nodal_mass_model(case)[0]


def modal(case) -> bool:
    """True when the stresses come from the imported modes (key ``mode_stress_file``)."""
    return case.extra.get("mode_stress") is not None


def result_unit(case, label) -> str:
    from .trim_objective import element_unit
    ms = case.extra.get("mode_stress")
    u = None if ms is None else ms.unit(label)
    return element_unit(label) if u is None else u


def steady(out, case, v, eta, kind: str, name: str = "element_stress", note=None, file_eta=None, tables=None) -> dict | None:
    """Element stresses of a static state from the stresses of the imported modes.  ``eta``: modal coordinates of the case
    (its structural modes first), or ``file_eta`` those of the file's modes.  Keeps ``(file_eta, info)`` in
    ``case.extra["stress_solution"]``."""
    from .stress import write_element_stress
    ns = np.atleast_2d(case.M).shape[0]
    zero = np.zeros((1, ns))
    x = zero if eta is None else np.asarray(eta, float).ravel()[None, :ns]
    h = _history(case, None, [Record(kind, np.zeros(1), None, zero, eta=x)])
    if tables is not None:
        h.tables = tables
    if file_eta is not None:
        h.coef = [np.asarray(file_eta, float).ravel()[None]]
    res = h.envelope()
    for rows in res.values():
        for r in rows:
            r.pop("t")
    info = h.check()
    if name == "element_stress":
        case.extra["stress_solution"] = (h.coef[0][0], info)
    return write_element_stress(out, case, _view(case, None), None, kind, v, records=res, solved=(None, info), name=name,
                                note=note, more={"basis": MODAL_NOTE})


MODAL_NOTE = ("stresses of the imported modes times their modal coordinates; the local stresses that none of these modes shows are "
              "not included, so check that they no longer change with nmodes")


def modal_rows(case, labels, nv: int, q: float, applied=()):
    """Element results of imported modes as loads of the trim, in the form of :func:`flaap.trim_objective.element_rows`
    (per unit variable and unit q): the stresses follow the modal coordinates, which are trim variables."""
    from .trim_objective import label_problem
    ns = np.atleast_2d(case.M).shape[0]
    h = ModalStressHistory(case, [])
    T, _ = case.extra["mode_stress"].coordinates(case)
    aero = {}
    for lab in map(str, labels):
        tab, j, comp = h.find(lab)
        if comp not in tab.keys:
            raise ValueError(label_problem(lab) or f"{lab}: not a component; element {tab.ids[j]} has {', '.join(tab.keys)}")
        aero[lab] = np.zeros(nv)
        aero[lab][:ns] = T.T @ tab.C[:, j, tab.keys.index(comp)] / q
    return aero, {k: 0.0 for k in aero}, {k: np.zeros(ns) for k in aero}, {f["name"]: {k: 0.0 for k in aero} for f in applied}


def _row_size(tab, r) -> float:
    from .stress import _size
    return float(_size(tab.kind, r))


# ------------------------------------------------------------------ records from the routes
def record(case, nm, name, t, y, labels, ext=None, vacuum=False) -> Record:
    """:class:`Record` of a response whose outputs hold the box pressures and the modal accelerations."""
    from .loads_net import _pressure_indices
    if modal(case):
        return _modal_record(case, name, t, y, labels)
    ns = nm.Phi.shape[1]
    want = [f"etadd:{n}" for n in list(case.names)[:ns]]
    if not all(w in labels for w in want):
        raise ValueError("the response has no modal accelerations")
    at = {s: i for i, s in enumerate(labels)}
    y = np.asarray(y, float)
    return Record(name, np.asarray(t, float), None if vacuum else y[:, _pressure_indices(case, labels)],
                  y[:, [at[w] for w in want]], ext)


def _modal_record(case, name, t, y, labels) -> Record:
    at = {s: i for i, s in enumerate(labels)}
    want = [f"eta:{n}" for n in list(case.names)[:np.atleast_2d(case.M).shape[0]]]
    if not all(w in at for w in want):
        raise ValueError("the response has no modal coordinates")
    eta = np.asarray(y, float)[:, [at[w] for w in want]]
    return Record(name, np.asarray(t, float), None, eta, eta=eta)


def wanted(v: dict) -> bool:
    return bool(v.get("element_stress"))


def outputs(v: dict) -> list[str]:
    x = v.get("stress_outputs")
    return [] if x in (None, "", "none") else [str(a) for a in (x if isinstance(x, (list, tuple)) else [x])]


def _default_label(tab, j) -> str:
    if tab.kind in ("points", "quantities"):
        return str(tab.ids[j])
    if tab.kind == "layers":
        return f"element{tab.ids[j]}." + next(k for i, k in enumerate(tab.keys) if not np.isnan(tab.C[0, j, i]))
    return f"element{tab.ids[j]}." + {"shells": "von_mises", "solids": "von_mises", "rods": "axial_stress",
                                     "panels": "shear_stress"}.get(tab.kind, "stress_max")


def write(out, case, nm, v, kind: str, records, patterns=(), initial=None, basis: str = "") -> dict | None:
    """``element_stress.txt`` (every element at the instant of its largest stress), its figure, the summary
    ``element_stress`` and ``timehist_element_stress.txt``.  ``initial``: the trimmed flight before the response
    (:class:`flaap.launcher.initial_trim.InitialTrim`).  ``basis``: what the increments are measured from."""
    from .errors import InputError
    from .launcher.runner import write_timehist
    from .notices import warn
    from .stress import write_element_stress
    bad = [r.name for r in records if not all(x is None or np.isfinite(x).all() for x in (r.acc, r.dp))]
    if bad:
        warn(f"element_stress: the response grows without limit ({', '.join(map(str, bad[:3]))}); no stresses written")
        return None
    steady = None if initial is None else initial.stress()
    if modal(case) and steady is not None and len(steady[0]) != len(case.extra["mode_stress"].numbers):
        raise InputError(f"{initial.name} has other imported modes than this case: the stresses cannot be added.",
                         field_name="initial_trim", hint="the same structure and mode_stress_file in both files")
    if steady is not None and nm is not None and np.asarray(steady[0]).shape[0] != nm.nn:
        raise InputError(f"The structure of {initial.name} has {np.asarray(steady[0]).shape[0]} nodes and that of this case "
                         f"{nm.nn}: the stresses cannot be added.", field_name="initial_trim", hint="the same structure in both files")
    try:
        h = _history(case, nm, records, patterns, steady)
    except ValueError as e:
        warn(f"element_stress: {e}; no stresses written")
        return None
    asked = outputs(v)
    for lab in asked:
        try:
            h.find(lab)
        except ValueError as e:
            raise InputError(str(e), field_name="stress_outputs") from None
    res = h.envelope()
    info = h.check()
    if info["difference"] > 1e-4 or h.residual > 1e-6:
        warn(f"element_stress: the superposition of {h.coef[0].shape[1]} load vectors differs from the direct solution at the "
             f"critical instant by {100 * info['difference']:.2g} % (load residual {h.residual:.1e})")
    note = (f"total stresses: trimmed flight ({initial.name}, n_z = {initial.nz:g}) + response" if steady is not None else
            f"increments of the response{' ' + basis if basis else ''}, without the stresses of that steady state")
    if modal(case):
        note += "; " + MODAL_NOTE
    labels = asked or [_default_label(h.tables[k], j) for k, j in h.critical.items()]
    run = h.worst[3]
    peaks = []
    for lab in labels:
        Y = [h.history(lab, i) for i in range(len(h.records))]
        rec = {"output": lab}
        for word, f in (("max", np.argmax), ("min", np.argmin)):
            i = int(f([y[f(y)] for y in Y]))
            k = int(f(Y[i]))
            rec.update({word: float(Y[i][k]), f"t_{word}": float(h.records[i].t[k])})
            if len(h.records) > 1:
                rec[f"run_{word}"] = h.records[i].name
        peaks.append(rec)
    title = f"Element stresses, {kind}" + (f", {h.records[run].name}" if len(h.records) > 1 else "")
    write_timehist(out, "element_stress", h.records[run].t, {lab: h.history(lab, run) for lab in labels}, title,
                   {"stresses": note, "run": h.records[run].name}, {lab: result_unit(case, lab) for lab in labels})
    s = write_element_stress(out, case, _view(case, nm), None, kind, v, records=res, solved=(None, info), more={
        "values": "every element at the instant of its largest stress (von Mises; extreme fibre stress of a bar; axial or shear "
                  "stress of a rod or panel); t [s] is that instant" + (", run the response it belongs to" if len(records) > 1 else ""),
        "basis": note, "instants": int(sum(r.t.size for r in h.records)), 
        **({"modes": int(h.coef[0].shape[1])} if modal(case) else {"load_vectors": int(h.coef[0].shape[1])}), "outputs": peaks})
    if s is not None:
        s.update({"basis": note, "total": steady is not None, "t": float(h.records[run].t[h.worst[4]])})
        if len(h.records) > 1:
            s["run"] = h.records[run].name
        if asked:
            s["outputs"] = {p["output"]: {k: x for k, x in p.items() if k != "output"} for p in peaks}
    return s


def write_turbulence(out, case, nm, v, omega, Ht, labels, psd, U_sigma: float) -> dict | None:
    """Continuous turbulence of 1 m/s RMS: ``element_stress.txt`` with the design stress ``U_sigma`` x RMS of every element
    and the summary ``element_stress``.  ``Ht`` (nw, outputs) frequency response, ``psd`` (nw,) of the gust velocity."""
    from .errors import InputError
    from .notices import warn
    from .stress import write_element_stress
    om, dw = np.asarray(omega, float), np.zeros(len(omega))
    dw[1:] += 0.5 * np.diff(om)
    dw[:-1] += 0.5 * np.diff(om)                                                # trapezoid
    a = np.sqrt(np.asarray(psd, float) * dw)[:, None]
    Y = np.vstack([a * Ht.real, a * Ht.imag])
    try:
        h = _history(case, nm, [record(case, nm, "turbulence", np.r_[om, om], Y, labels)])
    except ValueError as e:
        warn(f"element_stress: {e}; no stresses written")
        return None
    c, res = h.coef[0], {}
    G = c.T @ c                                                                # covariance of the basis loads
    L = np.linalg.cholesky(G + 1e-15 * np.trace(G) * np.eye(len(G))).T if len(G) and np.trace(G) > 0 else np.zeros((1, max(len(G), 1)))
    for kind, tab in h.tables.items():
        V = np.tensordot(L, tab.C, axes=(1, 0))                                # sum over the rows of V^2 = variance
        rms = U_sigma * np.sqrt((V ** 2).sum(0))
        P = None if tab.P is None else np.tensordot(L, tab.P, axes=(1, 0))
        rows = []
        for j, e in enumerate(tab.ids):
            r = {"element": _id(e)}
            if kind in ("shells", "solids"):
                if kind == "shells":
                    f = {s: von_mises(_comp(tab, V[:, j], [f"{x}_{s}" for x in ("sx", "sy", "txy")])) for s in ("bottom", "top")}
                    q = {s: U_sigma * float(np.sqrt((x ** 2).sum())) for s, x in f.items()}
                    r.update(von_mises=max(q.values()), von_mises_bottom=q["bottom"], von_mises_top=q["top"])
                else:
                    r["von_mises"] = U_sigma * float(np.sqrt((von_mises(_comp(
                        tab, V[:, j], ("sx", "sy", "sz", "txy", "tyz", "tzx"))) ** 2).sum()))
            r.update({k: rms[j, i] for i, k in enumerate(tab.keys) if not np.isnan(rms[j, i])})
            if P is not None:
                p = U_sigma * np.sqrt((P[:, j] ** 2).sum(0))
                r["stress_max"] = float(np.nanmax(p))
                r["stress_min"] = -r["stress_max"]
            r.update(tab.fixed[j])
            rows.append(r)
        res[kind] = rows
    stats = []
    for lab in outputs(v):
        try:
            tab, j, key = h.find(lab)
        except ValueError as e:
            raise InputError(str(e), field_name="stress_outputs") from None
        if key not in tab.keys:
            raise InputError(f"{lab}: {key} has no zero crossings and no sign in turbulence; its design value is in "
                             "element_stress.txt.", field_name="stress_outputs",
                             hint="a stress component, such as " + f"element{tab.ids[j]}.{tab.keys[0]}")
        y = c @ tab.C[:, j, tab.keys.index(key)]
        m0, m2 = float((y ** 2).sum()), float(((y * np.r_[om, om]) ** 2).sum())
        stats.append({"output": lab, "A_bar": np.sqrt(m0), "N0": np.sqrt(m2 / m0) / (2 * np.pi) if m0 > 0 else 0.0,
                      "design": U_sigma * np.sqrt(m0)})
    note = (f"design stress = U_sigma x RMS per 1 m/s of gust, U_sigma = {U_sigma:.6g} m/s; increments to the 1 g flight stresses, "
            "of either sign; von Mises: root mean square of the von Mises stress")
    if modal(case):
        note += "; " + MODAL_NOTE
    s = write_element_stress(out, case, _view(case, nm), None, "continuous turbulence", v, records=res, solved=(None, {
        "method": MODAL_METHOD if modal(case) else "static solution of each load vector (mode acceleration)",
        "unbalanced": 0.0}), more={
            "basis": note, "U_sigma": U_sigma, "load_vectors": int(c.shape[1]), "outputs": stats})
    if s is not None:
        s.update({"basis": note, "total": False})
        if stats:
            s["outputs"] = {p["output"]: {k: x for k, x in p.items() if k != "output"} for p in stats}
    return s


# ------------------------------------------------------------------ gust and maneuver
def _with_pressures(sysm, tab, case, keep=False):
    """Copy of ``sysm`` whose only aerodynamic outputs are the box pressures (``keep``: besides the others)."""
    import copy

    from .loads_net import add_pressure_outputs
    s2 = copy.copy(sysm)
    s2.groups = list(sysm.groups) if keep else []
    add_pressure_outputs(s2, tab, case)
    return s2


def gust(out, v, case, sysm, tab, V, rho, gradients, uds, profile, initial=None, direct=None) -> dict | None:
    """Element stresses of the discrete gust over every gradient of the sweep (``uds(H)`` the gust velocity); ``direct``:
    the :class:`flaap.gust.DirectGust` of the run (``gust_method direct``)."""
    from . import gust as G
    nm = nodal_model(case)
    sp = _with_pressures(sysm, tab, case)
    ss = sp.state_space(V, rho) if direct is None else direct.of(sp)
    rec = []
    for H in np.unique(np.asarray(gradients, float)):
        r = G.discrete_gust(ss, V, float(H), uds(float(H)), shape=None if profile.shape == "1-cos" else profile)
        a = record(case, nm, f"H = {H:.4g} m", r.t, r.y, r.labels)
        rec.append(a)
        if initial is not None:                                                # the trim stress is not symmetric
            a.name += ", as given"
            rec.append(Record(f"H = {H:.4g} m, opposite sign", a.t, a.dp, a.acc, None, -1.0, a.eta))
    return write(out, case, nm, v, f"{profile.label}, V = {V:g} m/s", rec, initial=initial,
                 basis="to the 1 g level flight, either sign of the gust")


def turbulence(out, v, case, sysm, tab, V, rho, L, spectrum, U_sigma, lines=None) -> dict | None:
    """Element stresses of continuous turbulence; ``lines``: see :func:`flaap.gust.turbulence_response`."""
    from . import gust as G
    om, H, labels = G.turbulence_response(_with_pressures(sysm, tab, case), V, rho, L, tab, lines)
    return write_turbulence(out, case, nodal_model(case), v, om, H, labels, G.psd_function(spectrum)(om, V, 1.0, L), U_sigma)


# ------------------------------------------------------------------ applied loads, store ejection, control commands
def _transient_record(case, nm, name, an, table, t_end, dt):
    """``(Record, patterns)`` of a run of :class:`flaap.transient.TransientAnalysis`.  An instant at which a load jumps is
    there twice, just before and just after the jump."""
    a = an if modal(case) else an.with_pressures(table, case)
    r = a.run(t_end, dt)
    if modal(case):                                                            # the deflection does not jump with a load
        return _modal_record(case, name, r.t, r.y, r.labels), []
    _, hist, pat = a._inputs()
    ns, rows = nm.Phi.shape[1], np.asarray(nm.case_rows)
    jump = np.any(r.y_left != r.y, axis=1)
    k = np.repeat(np.arange(r.t.size), 1 + jump)
    left = np.zeros(k.size, bool)
    left[1:] = k[1:] == k[:-1]
    left = np.r_[left[1:], False]                                              # the first of the two
    t = r.t[k]
    y = np.where(left[:, None], r.y_left[k], r.y[k])
    ext = [np.where(left, h(t, -1), h(t, 1)) for h in hist]
    pats = [(int(rows[j]), np.asarray(p, float)) for j, p in pat]
    at = {s: i for i, s in enumerate(r.labels)}
    for c, f in ({} if a.control is None else a.control.effectors).items():    # forces of the control law
        for j, p in f.nodal:
            ext.append(y[:, at[c]])
            pats.append((int(rows[j]), np.asarray(p, float)))
    acc = y[:, [at[f"etadd:{n}"] for n in a.names[:ns]]]
    for s in a.stores:                                                         # inertia of a store outside the FE mass
        tm = np.where(left, np.nextafter(t, -np.inf), t)
        sg = np.array([s.sign(x) for x in tm], float)
        if np.any(sg):
            F = -sg[:, None] * (acc @ (s.node_mass() @ a.shapes[s.node][:, :ns]).T)
            ext += list(F.T)
            pats += [(int(rows[s.node]), e) for e in np.eye(6)]
    rec = record(case, nm, name, t, y, r.labels, np.stack(ext, axis=1) if ext else None, a.vacuum)
    return rec, pats


def transient(out, v, case, an, table, t_end, dt, kind: str, initial=None, name="response", fixed=None) -> dict | None:
    """Element stresses of a run of the transient analysis ``an``.  ``fixed``: the analysis with fixed controls to compare
    with (route ase / force): its largest stress goes into the summary."""
    from .errors import InputError
    from .notices import warn
    if not modal(case) and (an.elements or (an.control is not None and an.control.hinges)):
        raise InputError("Element stresses are not available with nonlinear elements or an actuator behind a hinge spring: "
                         "the forces of these elements are not part of the static solution.", field_name="element_stress",
                         hint="element_stress false")
    nm = nodal_model(case)
    if nm is None and not modal(case):
        warn("element_stress: this structure has no nodal masses; no stresses written")
        return None
    try:
        rec, pats = _transient_record(case, nm, name, an, table, t_end, dt)
    except ValueError as e:
        warn(f"element_stress: {e}; no stresses written")
        return None
    s = write(out, case, nm, v, kind, [rec], pats, initial=initial, basis="to the steady flight before it" if not an.vacuum
              else "to the state of rest")
    if s is not None and fixed is not None:
        a, p = _transient_record(case, nm, "fixed controls", fixed, table, t_end, dt)
        h = _history(case, nm, [a], p, None if initial is None else initial.stress())
        h.envelope()
        s["max_stress_fixed_controls"] = h.worst[0]
        out.log(f"  largest element stress with fixed controls: {h.worst[0]:.5g} Pa")
    return s


__all__ = ["gust", "turbulence", "transient", "Record", "StressHistory", "record", "write", "write_turbulence", "wanted", "outputs", "GROUP_WORDS"]
