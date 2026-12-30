"""The user's own generalized aerodynamic matrices in place of the computed ones (key ``gaf_replace_file``).

``qhh_file`` / ``gaf_file`` give a whole table; this module replaces parts of the computed one: the matrices of single
(Mach, k) pairs, the control columns, the gust column, or single entries.  What the files do not hold stays computed, so
every route that needs more than Q(k) of the modes (trim, transient, ASE) can use it.

Files
    * OUTPUT4 (binary or text) or DMI cards with matrix names of ZAERO, ``QHHS0102`` (S / A: symmetry, Mach number 1, reduced
      frequency 2), or of Nastran, ``QHH002``; likewise ``QHC...`` (modes x controls) and ``QHG...`` (modes x 1);
    * a text table in the grammar of the result files, one line per entry::

          table gaf
          mach  k    row  column   re      im
          0.8   0.1  1    2        1.25   -0.31
          0.8   0.1  1    aileron  0.40   -0.02
          0.8   0.1  1    gust     0.90   -0.10
          end

Meaning: generalized force = q Q eta, exp(+i omega t), k = omega bref / V; coordinates are the modes of the structure file,
controls in radian with the sign of FLAAP, gust per w_g / V with phase zero at the gust reference point.  Units are those of
the structure file (length^3 for modes that are displacements).
"""
from __future__ import annotations

import copy
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from ..errors import InputError

KEY = "gaf_replace_file"
_ZAERO = re.compile(r"^(QHH|QHC|QHG)([SA])(\d{2})(\d{2})$")
_NASTRAN = re.compile(r"^(QHH|QHC|QHG)(\d{3})$")
K_TOL = 1e-6
FIT_TOL = 1e-3          # a mode of the case that the modes of the file do not reproduce
COND_MAX = 1e6


def _bad(msg, hint=None, key=KEY):
    return InputError(msg, field_name=key, hint=hint)


@dataclass
class Block:
    """One matrix (``row`` / ``col`` None) or one entry of a file."""
    kind: str                       # QHH, QHC, QHG or entry
    k: float
    mach: float | None              # None: the Mach number of the run
    symmetry: str | None            # symmetric, antisymmetric or None (not stated)
    name: str
    data: np.ndarray | complex
    row: object = None
    col: object = None


@dataclass
class Replacement:
    """What :func:`replace` changed."""
    entries: int = 0
    kinds: dict = field(default_factory=dict)      # kind -> set of k indices
    change: float = 0.0                            # largest |dQ| / largest |Q|
    notes: list = field(default_factory=list)
    skipped_mach: set = field(default_factory=set)
    skipped_k: set = field(default_factory=set)


def _index(values, i, what, key, name):
    if values is None:
        raise _bad(f"{name}: the {what} of index {i} is not given.",
                   f"{key} <{what} of index 1, 2, ... in the order of the program that wrote the matrices>", key)
    if not 1 <= i <= len(values):
        raise _bad(f"{name}: {what} number {i}, but {key} has {len(values)} value(s).", None, key)
    return float(values[i - 1])


def is_text_table(path) -> bool:
    """A table in FLAAP's own grammar (else OUTPUT4 / DMI)."""
    with open(path, "rb") as f:
        head = f.read(65536)
    return b"\0" not in head and re.search(rb"^\s*table\s+\w+", head, re.M | re.I) is not None


def _read_table(path: Path) -> list[Block]:
    from ..io.results_txt import check_rows, parse_txt
    need = ("k", "row", "column", "re", "im")
    try:
        found = parse_txt(path.read_text(encoding="utf-8"))["tables"]
        check_rows(path.name, found)
        tabs = list(found.values())
    except (ValueError, KeyError, IndexError) as e:
        raise _bad(f"{path.name}: the table cannot be read ({e}).") from None
    tabs = [(cols, t["rows"]) for t in tabs if all(c in (cols := [str(x).lower() for x in t["columns"]]) for c in need)]
    if not tabs:
        raise _bad(f"{path.name}: no table with the columns mach k row column re im.")
    out = []
    for cols, rows in tabs:
        for row in rows:
            r = dict(zip(cols, row))
            try:
                k, val = float(r["k"]), complex(float(r["re"]), float(r["im"]))
                m = float(r["mach"]) if r.get("mach") is not None else None
            except (KeyError, TypeError, ValueError):
                raise _bad(f"{path.name}: mach, k, re and im must be numbers (line {' '.join(map(str, row))}).") from None
            if not np.isfinite([k, val.real, val.imag]).all() or k < 0:
                raise _bad(f"{path.name}: a value is not usable (line {' '.join(map(str, row))}).")
            out.append(Block("entry", k, m, None, path.name, val, r["row"], r["column"]))
    if not out:
        raise _bad(f"{path.name}: the table has no entries.")
    return out


def read_blocks(path, ks=None, machs=None) -> list[Block]:
    """Matrices and entries of one file; ``ks`` / ``machs``: reduced frequencies and Mach numbers of the indices in the
    matrix names."""
    path = Path(path)
    if not path.is_file():
        raise _bad(f"file of the generalized aerodynamic matrices not found: {path}")
    if is_text_table(path):
        return _read_table(path)
    from ..io.modal_matrices import read_matrices
    mats = read_matrices(path, _bad)
    out = []
    for name, a in mats.items():
        z, n = _ZAERO.match(name), _NASTRAN.match(name)
        if not (z or n):
            continue
        a = np.asarray(a.toarray() if hasattr(a, "toarray") else a, complex)
        a = np.atleast_2d(a)
        kind = (z or n).group(1)
        if kind == "QHG" and 1 in a.shape:
            a = a.reshape(-1, 1)
        if not np.isfinite(a).all():
            raise _bad(f"{path.name}: matrix {name} has values that are not numbers.")
        if kind == "QHH" and a.shape[0] != a.shape[1]:
            raise _bad(f"{path.name}: matrix {name} is {a.shape[0]} x {a.shape[1]}, not square.")
        k = _index(ks, int(z.group(4) if z else n.group(2)), "reduced frequency", "gaf_replace_k", name)
        m = None
        if z and (machs is not None or int(z.group(3)) != 1):
            m = _index(machs, int(z.group(3)), "Mach number", "gaf_replace_mach", name)
        elif n and machs is not None and len(machs) == 1:
            m = float(machs[0])
        sym = {"S": "symmetric", "A": "antisymmetric"}[z.group(2)] if z else None
        out.append(Block(kind, k, m, sym, name, a))
    if not out:
        raise _bad(f"{path.name} holds {', '.join(list(mats)[:8]) or 'no matrix'}; none is a generalized aerodynamic matrix.",
                   "name them QHHS0101, QHCS0101, QHGS0101 (symmetry, Mach number, reduced frequency) or QHH001, QHC001, QHG001")
    return out


# -------------------------------------------------------------------------------------------- coordinates
@dataclass
class Coordinates:
    """Columns of the case against those of the file: ``eta_file = L eta_case``; the last rows of ``L`` are the columns
    the file has no mode for (controls, rigid-body modes FLAAP adds), under their FLAAP names."""
    L: np.ndarray                   # (next, ncol)
    numbers: np.ndarray             # mode number of the file of the first nu rows
    position: np.ndarray            # position of those modes among the modes read
    nread: int
    others: list                    # case column of the remaining rows
    cols: np.ndarray                # case columns the file's modes make up
    names: list
    from_file: bool
    inv: np.ndarray | None = None

    @property
    def nu(self) -> int:
        return len(self.numbers)


def coordinates(case, names) -> Coordinates:
    nc = len(names)
    ns = min(np.atleast_2d(case.M).shape[0], nc)
    mm = case.extra.get("file_modal")
    if mm is None:
        n = np.arange(1, ns + 1)
        return Coordinates(np.eye(nc), n, n - 1, ns, list(range(ns, nc)), n - 1, list(names), False, np.eye(nc))
    from ..io.modal_import import file_mode_numbers
    from ..loads_net import _rot_matrix
    T = case.extra.get("transform")
    ns = min(ns, case.modal.nmodes)
    ids = np.asarray(mm.node_ids if getattr(mm, "node_ids", None) is not None else np.arange(1, len(mm.nodes) + 1), int)
    cids = np.asarray(case.modal.node_ids if getattr(case.modal, "node_ids", None) is not None else ids, int)
    order = np.argsort(ids)
    rows = order[np.clip(np.searchsorted(ids[order], cids), 0, len(order) - 1)]
    if len(cids) != len(case.modal.nodes) or np.any(ids[rows] != cids):
        raise _bad("The generalized aerodynamic matrices belong to the modes of the structure file, but the nodes of this case "
                   "are not those of the file.")
    rot = _rot_matrix(T, len(ids))
    P = np.asarray(mm.dof_vectors(), float)
    P = P if rot is None else np.asarray(rot @ P)
    P = P[(6 * rows[:, None] + np.arange(6)[None, :]).ravel()]
    Pc = np.asarray(case.modal.dof_vectors(), float)[:, :ns]
    w = np.maximum(np.linalg.norm(P, axis=0), 1e-300)
    size = np.maximum(np.linalg.norm(Pc, axis=0), 1e-300)
    c = np.linalg.lstsq(P / w, Pc, rcond=1e-10)[0]
    res = np.linalg.norm(P / w @ c - Pc, axis=0) / size
    om = np.asarray(case.modal.omega, float)[:ns]
    rigid = om <= 1e-3 * max(float(om.max(initial=0.0)), 1e-300)
    off = res > FIT_TOL
    if np.any(off & ~rigid):
        i = int(np.flatnonzero(off & ~rigid)[0])
        raise _bad(f"Mode {i + 1} of this case is not a combination of the modes of the structure file (difference "
                   f"{100 * res[i]:.2g} %), so the matrices of the file cannot be used for it.")
    cols = np.flatnonzero(~off)
    share = np.abs(c[:, cols]) / size[cols]
    used = np.flatnonzero((share > 1e-8).any(axis=1)) if cols.size else np.zeros(0, int)
    t = np.where(share > 1e-10, c[:, cols] / w[:, None], 0.0)[used]
    others = [j for j in range(nc) if j not in set(cols.tolist())]
    nu = len(used)
    L = np.zeros((nu + len(others), nc))
    L[np.ix_(range(nu), cols)] = t
    L[nu + np.arange(len(others)), others] = 1.0
    inv = None
    if L.shape[0] == nc:
        s = np.maximum(np.linalg.norm(L, axis=0), 1e-300)
        if np.linalg.cond(L / s) < COND_MAX:
            inv = np.linalg.inv(L / s) / s[:, None]
    return Coordinates(L, file_mode_numbers(mm)[used], used, mm.nmodes, others, cols, list(names), True, inv)


def _pick(co: Coordinates, n: int, name: str) -> np.ndarray:
    """Rows of an n-mode matrix that belong to the modes in use."""
    if co.from_file:
        if co.nu == 0 or co.numbers.max() <= n:
            return co.numbers - 1
        if n == co.nread:
            return co.position
        raise _bad(f"{name} has {n} modes, but this case uses mode {co.numbers.max()} of the structure file.",
                   "write the matrices for all modes of the structure file, or lower nmodes")
    if n != co.nu:
        raise _bad(f"{name} has {n} modes; this case has {co.nu}.", f"nmodes {n}, or matrices of {co.nu} modes")
    return np.arange(n)


def _where(co: Coordinates, x, name: str) -> int | None:
    """Row of ``L`` of a mode number or a column name; None: a mode of the file that this case does not use."""
    try:
        i = int(x)
        if float(x) != i:
            raise ValueError
    except (TypeError, ValueError):
        low = [str(n).lower() for n in co.names]
        s = str(x).lower()
        cand = [r for r, j in enumerate(co.others) if low[j] == s]
        if cand:
            return co.nu + cand[0]
        if s in low:
            if not co.from_file:
                return low.index(s)
            raise _bad(f"{name}: write the number of the mode in the structure file instead of its name {x}.")
        raise _bad(f"{name}: {x} is neither a mode number nor a column of this case.",
                   "columns: " + ", ".join(str(co.names[j]) for j in co.others) + ", gust" if co.others else None) from None
    hit = np.flatnonzero(co.numbers == i)
    if hit.size:
        return int(hit[0])
    if i < 1 or not co.from_file:
        raise _bad(f"{name}: there is no mode {i}; this case has modes 1 to {co.nu}.")
    return None


# -------------------------------------------------------------------------------------------- replacement
def _groups(A, nu):
    """Rows of ``A`` that must be given together: the modes of the file, then each other column by itself."""
    return [np.arange(nu)] + [np.array([i]) for i in range(nu, A.shape[0])]


def _set_in(Q, G, L, inv, nu, R=None, Rinv=None):
    """``Q`` (case coordinates) with the given entries ``G`` (file coordinates, nan = keep).  ``R``: right-hand
    coordinates (None: a single column)."""
    col = R is None
    if col:
        Q, G, R, Rinv = Q[:, None], G[:, None], np.eye(1), np.eye(1)
    have = ~np.isnan(G)
    if inv is not None and Rinv is not None:
        D = np.where(have, G - inv.T @ Q @ Rinv, 0.0)
        out = Q + L.T @ D @ R
    else:                                    # more or fewer file modes than case modes: whole blocks only
        out = Q.copy()
        for r in _groups(L, nu):
            for c in [np.arange(1)] if col else _groups(R, nu):
                h = have[np.ix_(r, c)]
                if not h.any():
                    continue
                if not h.all():
                    raise _bad("Single entries cannot be replaced here: the modes of this case are combinations of a different "
                               "number of modes of the structure file.", "give complete matrices")
                rc, cc = np.flatnonzero(np.any(L[r] != 0, axis=0)), np.flatnonzero(np.any(R[c] != 0, axis=0))
                out[np.ix_(rc, cc)] = L[np.ix_(r, rc)].T @ G[np.ix_(r, c)] @ R[np.ix_(c, cc)]
    return out[:, 0] if col else out


def replace(tab, blocks, case, *, scale=1.0, symmetry=None, controls=()) -> tuple[object, Replacement]:
    """A copy of the GAF table ``tab`` with the matrices and entries of ``blocks``.  ``scale``: unit factor of the entries."""
    rep = Replacement()
    kv = np.atleast_1d(np.asarray(tab.k, float))
    steady = kv.size == 1 and kv[0] == 0.0
    co = coordinates(case, tab.names)
    syms = {b.symmetry for b in blocks if b.symmetry}
    if symmetry not in ("symmetric", "antisymmetric") and len(syms) > 1:
        raise _bad("The files hold symmetric and antisymmetric matrices, but this model has both wings.",
                   "give the matrices of one kind only")
    n = co.L.shape[0]
    G = np.full((kv.size, n, n), np.nan, complex)
    Gg = np.full((kv.size, n), np.nan, complex)
    missing, wrong_sym, lost = set(), 0, set()
    for b in blocks:
        if b.symmetry and symmetry in ("symmetric", "antisymmetric") and b.symmetry != symmetry:
            wrong_sym += 1
            continue
        if b.mach is not None and abs(b.mach - tab.mach) > 1e-6 * max(1.0, abs(tab.mach)):
            rep.skipped_mach.add(b.mach)
            continue
        i = int(np.argmin(np.abs(kv - b.k)))
        if abs(kv[i] - b.k) > K_TOL * max(b.k, 1e-3):
            (rep.skipped_k if steady else missing).add(b.k)
            continue
        if b.kind == "entry":
            r = _where(co, b.row, b.name)
            c = -1 if str(b.col).lower() == "gust" else _where(co, b.col, b.name)
            if r is None or c is None:
                lost.add(b.row if r is None else b.col)
                continue
            if c == -1:
                Gg[i, r] = b.data * scale
            else:
                G[i, r, c] = b.data * scale
            rep.kinds.setdefault("gust entries" if c == -1 else "entries", set()).add(i)
            rep.entries += 1
            continue
        sel, u = _pick(co, b.data.shape[0], b.name), np.arange(co.nu)
        if b.kind == "QHH":
            G[i][np.ix_(u, u)] = b.data[np.ix_(sel, sel)] * scale
            rep.entries += co.nu ** 2
        elif b.kind == "QHG":
            if b.data.shape[1] != 1:
                raise _bad(f"{b.name} has {b.data.shape[1]} columns; a gust matrix has one.")
            Gg[i, u] = b.data[sel, 0] * scale
            rep.entries += co.nu
        else:
            if not controls:
                note = "the control columns (QHC) are not used: this run has no control surface"
                if note not in rep.notes:
                    rep.notes.append(note)
                continue
            if b.data.shape[1] != len(controls):
                raise _bad(f"{b.name} has {b.data.shape[1]} columns; this case has {len(controls)} control surface(s): "
                           f"{', '.join(controls)}.", "one column per control surface, in this order")
            for j, cn in enumerate(controls):
                G[i][u, _where(co, cn, b.name)] = b.data[sel, j] * scale
            rep.entries += co.nu * len(controls)
        rep.kinds.setdefault(b.kind, set()).add(i)
    if missing:
        ks = sorted(set(kv.tolist()) | missing)
        raise _bad(f"The matrices are given at k = {', '.join(f'{k:g}' for k in sorted(missing))}, which the run does not "
                   "compute.", "k_list " + ", ".join(f"{k:.8g}" for k in ks), "k_list")
    if wrong_sym:
        rep.notes.append(f"{wrong_sym} matrices of the other symmetry are not used ({symmetry} run)")
    if lost:
        rep.notes.append("entries of modes this case does not use are left out: " + ", ".join(map(str, sorted(lost, key=str))))
    if tab.Qg is None and "QHG" in rep.kinds or tab.Qg is None and "gust entries" in rep.kinds:
        rep.notes.append("the gust column is not used: this run has none")
        rep.kinds.pop("QHG", None), rep.kinds.pop("gust entries", None)
    if not rep.kinds:
        return tab, rep
    kept = [str(co.names[j]) for r, j in enumerate(co.others) if np.isnan(G[:, :co.nu, co.nu + r]).all()]
    if kept:
        rep.notes.append("columns that stay computed: " + ", ".join(kept))
    out = copy.copy(tab)
    for a in ("_spl", "_splg", "_dspl", "_dsplg"):
        out.__dict__.pop(a, None)
    out.Q = np.array(tab.Q, complex)
    out.Qg = None if tab.Qg is None else np.array(tab.Qg, complex)
    for i in range(kv.size):
        if not np.isnan(G[i]).all():
            out.Q[i] = _set_in(out.Q[i], G[i], co.L, co.inv, co.nu, co.L, co.inv)
        if out.Qg is not None and not np.isnan(Gg[i]).all():
            out.Qg[i] = _set_in(out.Qg[i], Gg[i], co.L, co.inv, co.nu)
    rep.change = float(np.abs(out.Q - tab.Q).max() / max(np.abs(tab.Q).max(), 1e-300))
    if tab.Qg is not None and np.abs(tab.Qg).max() > 0:
        rep.change = max(rep.change, float(np.abs(out.Qg - tab.Qg).max() / np.abs(tab.Qg).max()))
    return out, rep
