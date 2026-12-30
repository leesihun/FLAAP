"""Structural mass matrix of an imported modal model (keys ``mass_matrix_file``, ``mass_matrix_name``).

A modal import (Nastran ``.f06`` / ``.pch`` / ``.op2``, Abaqus ``.dat``, universal file, ZAERO ``.fre`` ...) carries
mode shapes, frequencies and generalized masses, so the generalized equations are complete, but not where the mass
sits: inertia loads at the nodes, and with them net shear, bending and torsion, need ``M`` itself.

Two matrices serve:

* ``MGG`` (g-set x g-set): the mass matrix.  Inertia loads ``-M u''`` of any motion.
* ``MGH = MGG Phi`` (g-set x modes): inertia loads of the imported modes only, ``-MGH xi''``.  A rigid acceleration
  that is not one of the imported modes (gravity or a load factor on a clamped model) is then an input error.

The elastic forces of the modes follow without a stiffness matrix: ``K Phi = M Phi omega^2``.

File formats (told apart by the content):

* Nastran OUTPUT4, formatted or binary, dense or sparse (``.op4``; :mod:`flaap.io.op4`,
  :func:`flaap.aero.gaf_io.read_op4_binary`).  The rows are the g-set in ascending GRID / SPOINT id: six per GRID, one
  per SPOINT, in the output frame (CD) of each grid; the GRID and SPOINT cards come from the deck that gave the
  coordinates.  A deck that renumbers internally must write the matrix in external order.
* ``DMIG`` cards (MSC Quick Reference Guide, DMIG): grid and component of every term are in the file.
* text lines ``node dof node dof value`` (commas or blanks; lines that start with ``*``, ``#``, ``%`` or ``$`` are
  skipped), the layout of an Abaqus ``*MATRIX OUTPUT`` file.  One triangle or both.

Units: those of the structure file (``units`` / ``length_scale`` / ``mass_scale``).
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import scipy.sparse as sp

from ..errors import InputError
from ..notices import warn

__all__ = ["ImportedMass", "LowRank", "read_matrix_file", "imported_mass", "grid_list"]

_OP4_HEAD = re.compile(r"^\s*\d+\s+-?\d+\s+\d+\s*[1-4]\s*[A-Za-z]\w*.*[EDed]\s*\d+\.\d+")


def _bad(msg, hint=None, field_name="mass_matrix_file"):
    return InputError(msg, field_name=field_name, hint=hint)


class LowRank:
    """``Y diag(d) Y^T`` as an operator.  ``basis``: the motions it is exact for (others raise)."""

    def __init__(self, Y, d, basis=None):
        self.Y, self.d = np.asarray(Y, float), np.asarray(d, float)
        self.shape = (self.Y.shape[0],) * 2
        self.w = self.Q = None
        if basis is not None:
            self.w = np.abs(self.Y).max(axis=1) > 1e-12 * max(np.abs(self.Y).max(), 1e-300)
            self.Q = np.linalg.qr(np.asarray(basis, float)[self.w])[0]

    def __matmul__(self, X):
        X = np.asarray(X)
        if self.Q is not None:
            Xw = X[self.w]
            r = np.linalg.norm(Xw - self.Q @ (self.Q.T @ Xw))
            if r > 1e-3 * max(np.linalg.norm(Xw), 1e-300):
                raise _bad("the mass matrix file holds M Phi of the imported modes only, and this analysis needs the "
                           "inertia of a motion that is not among them (a rigid acceleration or gravity on a clamped "
                           "model, or a mode added by FLAAP)",
                           "write the full mass matrix (MGG) to the file")
        d = self.d if X.ndim == 1 else self.d[:, None]
        return self.Y @ (d * (self.Y.T @ X))


@dataclass
class ImportedMass:
    """Everything in SI units, structure (file) axes, six rows per node in the order of ``ids``."""
    ids: np.ndarray
    nodes: np.ndarray                 # (n, 3)
    Phi: np.ndarray                   # (6n, nm) imported modes
    Y: np.ndarray                     # (6n, nm) M Phi
    gen_mass: np.ndarray
    omega: np.ndarray
    M: object = None                  # (6n, 6n) csr, None when the file holds MGH
    source: str = ""
    residual: float = 0.0             # largest |phi_i^T M phi_j - m_i delta_ij| / sqrt(m_i m_j)
    mass: float | None = None         # translational mass (mean of the three axes) [kg]
    notes: list = field(default_factory=list)

    def operators(self):
        """``(M, K)``; K acts on the imported modes only (``K Phi = M Phi omega^2``)."""
        M = self.M if self.M is not None else LowRank(self.Y, 1.0 / self.gen_mass, self.Phi)
        return M, LowRank(self.Y, self.omega ** 2 / self.gen_mass)

    def free_dofs(self) -> np.ndarray:
        """DOFs that move in some imported mode; the others are constrained (or carry no stiffness)."""
        a = np.abs(self.Phi).max(axis=1).reshape(-1, 6)
        ref = np.array([a[:, :3].max()] * 3 + [a[:, 3:].max()] * 3)
        return (a > 1e-12 * np.maximum(ref, 1e-300)).ravel()


# ------------------------------------------------------------------------------------------------ files
def _coordinate_text(path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    rows = []
    for n, ln in enumerate(Path(path).read_text(encoding="utf-8", errors="replace").splitlines(), 1):
        s = ln.strip()
        if not s or s[0] in "*#%$":
            continue
        t = s.replace(",", " ").split()
        try:
            rows.append((int(t[0]), int(t[1]), int(t[2]), int(t[3]), float(t[4].replace("D", "E").replace("d", "e"))))
        except (ValueError, IndexError):
            raise _bad(f"{Path(path).name}, line {n}: expected 'node dof node dof value', found {s[:60]!r}",
                       "give an OUTPUT4 file (.op4), DMIG cards, or lines 'node dof node dof value'") from None
    if not rows:
        raise _bad(f"{Path(path).name}: no matrix terms found")
    a = np.array([r[:4] for r in rows], int)
    if a[:, [1, 3]].min() < 1 or a[:, [1, 3]].max() > 6:
        raise _bad(f"{Path(path).name}: a degree of freedom must be 1 ... 6")
    return a[:, :2], a[:, 2:], np.array([r[4] for r in rows])


def _dmig(path) -> dict:
    from .nastran import _cards, _f
    heads, terms = {}, {}
    for name, d in _cards(str(path)):
        if name != "DMIG":
            continue
        d = [str(x).strip() for x in d]
        nm = d[0].upper()
        if d[1] == "0" and nm not in heads:
            heads[nm] = (int(d[2] or 1), int(d[3] or 1))
            continue
        gj, cj = int(d[1]), int(d[2] or 0)
        for i in range(4, len(d), 4):
            g = d[i:i + 4]
            if not g[0]:
                continue
            terms.setdefault(nm, []).append((int(g[0]), int(g[1] or 0), gj, cj, _f(g[2]) if len(g) > 2 else 0.0))
    out = {}
    for nm, t in terms.items():
        ifo, tin = heads.get(nm, (6, 1))
        if tin in (3, 4):
            raise _bad(f"DMIG {nm}: a complex matrix cannot be a mass matrix")
        if ifo in (2, 9):
            continue
        a = np.array([x[:4] for x in t], int)
        out[nm] = (np.maximum(a[:, :2], [[0, 0]]), a[:, 2:], np.array([x[4] for x in t]), ifo == 6)
    return out


def read_matrix_file(path) -> dict:
    """``{name: matrix}``: a scipy CSC matrix (OUTPUT4), or ``(row (n, 2), col (n, 2), value, one_triangle)`` with
    node id and degree of freedom per term (DMIG, coordinate text; ``one_triangle`` None = find out)."""
    path = Path(path)
    if not path.is_file():
        raise _bad(f"mass matrix file not found: {path}")
    from ..aero.gaf_io import is_binary_op4, read_op4_binary
    try:
        if is_binary_op4(path):
            return {k: sp.csc_matrix(a) for k, a in read_op4_binary(path).items()}
        with open(path, encoding="utf-8", errors="replace") as f:
            head = [ln for _, ln in zip(range(4000), f) if ln.strip()]
        if not head:
            raise _bad(f"{path.name} is empty")
        if _OP4_HEAD.match(head[0]):
            from .op4 import read_op4_matrices
            return {m.name.upper(): m.data for m in read_op4_matrices(path, sparse=True)}
        if any(ln.lstrip().upper().startswith("DMIG") for ln in head):
            out = _dmig(path)
            if not out:
                raise _bad(f"{path.name}: the DMIG cards hold no real square matrix")
            return out
    except InputError:
        raise
    except (ValueError, NotImplementedError, IndexError) as e:
        from .bad_fields import explain
        raise _bad(f"mass matrix file: {explain(path, e) or e}") from None
    r, c, v = _coordinate_text(path)
    return {path.stem.upper(): (r, c, v, None)}


def _choose(mats: dict, name, fname: str):
    if name:
        n = str(name).strip().upper()
        if n not in mats:
            raise _bad(f"{fname} has no matrix {name!r}; it holds {', '.join(mats)}",
                       f"mass_matrix_name {next(iter(mats))}", "mass_matrix_name")
        return n
    for n in ("MGG", "SMGG", "AMGG", "MGGX", "MGH", "SMGH", "AMGH"):
        if n in mats:
            return n
    if len(mats) == 1:
        return next(iter(mats))
    raise _bad(f"{fname} holds several matrices ({', '.join(mats)}): name the mass matrix",
               f"mass_matrix_name {next(iter(mats))}", "mass_matrix_name")


# ------------------------------------------------------------------------------------------------ grids
def grid_list(source, ids):
    """``(g-set, bulk)``: ``[(id, number of DOFs)]`` in ascending id from the GRID / SPOINT cards of ``source`` (the
    bulk data that gave the coordinates) and its :class:`~flaap.io.nastran.BulkModel`; ``(None, None)`` when there
    is no such deck."""
    if not source or not Path(source).is_file():
        return None, None
    from .nastran import _cards, read_bulk
    try:
        bm = read_bulk(str(source))
        if not bm.grids:
            return None, None
        spts = set()
        for name, d in _cards(str(source)):
            if name not in ("SPOINT", "EPOINT"):
                continue
            t = [str(x).strip().upper() for x in d if str(x).strip()]
            if len(t) == 3 and t[1] == "THRU":
                spts.update(range(int(t[0]), int(t[2]) + 1))
            else:
                spts.update(int(x) for x in t if x.isdigit())
    except (ValueError, OSError):
        return None, None
    g = {int(k): 6 for k in (*bm.grids, *bm.unresolved)}
    g.update({k: 1 for k in spts if k not in g})
    return sorted(g.items()), bm


def _rotation(ids, bm):
    """Block diagonal matrix basic -> output frame (CD) of the grids, or None."""
    if bm is None or not any(int(g) in bm.cd for g in ids):
        return None
    blocks = []
    for g in ids:
        A = np.eye(3)
        if int(g) in bm.cd:
            A = bm.frames[bm.cd[int(g)]].axes_at(bm.grids[int(g)])
        blocks += [A, A]
    return sp.block_diag(blocks, format="csr")


def _from_op4(A, name, ids, source, fname, notes):
    """Rows of the matrix on the nodes ``ids`` (basic axes); ``(matrix, square)``."""
    nr, nc = A.shape
    gset, bm = grid_list(source, ids)
    if gset is not None and sum(n for _, n in gset) == nr:
        off, first = 0, {}
        for g, n in gset:
            first[g] = (off, n)
            off += n
        notes.append(f"rows of {name}: {len(gset)} GRID / SPOINT ids of {Path(source).name} in ascending order")
    elif nr == 6 * len(ids):
        first = {int(g): (6 * i, 6) for i, g in enumerate(np.sort(np.asarray(ids, int)))}
        notes.append(f"rows of {name}: the {len(ids)} nodes with mode shapes in ascending id"
                     + ("" if bm is None else f" ({Path(source).name} has {len(gset)} GRID / SPOINT ids)"))
    else:
        n6 = sum(1 for _, n in gset or [] if n == 6)
        have = (f"{n6} GRIDs" + (f" and {len(gset) - n6} SPOINTs" if len(gset) > n6 else "")
                + f" in {Path(source).name} give {sum(n for _, n in gset)}") if gset else \
            f"the {len(ids)} nodes with mode shapes give {6 * len(ids)}"
        raise _bad(f"{fname}: matrix {name} has {nr} rows, but {have} (six per grid, one per scalar point)",
                   "write the g-set matrix (MGG or MGH), not one of the analysis set (MAA, MHH), of the run that gave "
                   "the modes")
    miss = [int(g) for g in ids if int(g) not in first]
    if miss:
        raise _bad(f"{fname}: nodes {', '.join(map(str, miss[:6]))} of the mode shapes are not in {Path(source).name}")
    rows = np.concatenate([np.arange(first[int(g)][0], first[int(g)][0] + 6) for g in ids])
    A = sp.csr_matrix(A)
    if np.iscomplexobj(A.data):
        A = A.real
    other = np.setdiff1d(np.arange(nr), rows)
    square = nr == nc
    if other.size:
        lost = float(np.abs(A[other]).max()) if other.size else 0.0
        if lost > 1e-9 * max(float(np.abs(A).max()), 1e-300):
            who = [g for g, (o, n) in first.items() if np.abs(A[np.arange(o, o + n)]).max() > 0 and g not in set(ids)]
            raise _bad(f"{fname}: {len(who)} points with mass have no mode shape in the structure file (ids "
                       f"{', '.join(map(str, who[:6]))}{' ...' if len(who) > 6 else ''})",
                       "print the eigenvectors of all grids (DISPLACEMENT = ALL)")
    A = A[rows]
    if square:
        A = A[:, rows]
    R = _rotation(ids, bm)
    if R is not None:
        A = R.T @ A
        if square:
            A = A @ R
    return sp.csr_matrix(A), square


def _from_terms(t, name, ids, source, fname, notes):
    r, c, x, half = t
    pos = {int(g): i for i, g in enumerate(ids)}
    lone = [int(g) for g in np.unique(np.concatenate([r[x != 0, 0], c[x != 0, 0]])) if int(g) not in pos]
    if lone:
        raise _bad(f"{fname}: {len(lone)} nodes with mass have no mode shape in the structure file (ids "
                   f"{', '.join(map(str, lone[:6]))}{' ...' if len(lone) > 6 else ''})",
                   "print the mode shapes of all nodes")
    ok = x != 0
    if min(r[ok, 1].min(initial=1), c[ok, 1].min(initial=1)) < 1:
        raise _bad(f"{fname}: matrix {name} has terms on scalar points; only grids are read")
    i = np.array([6 * pos[int(g)] for g in r[ok, 0]], int) + r[ok, 1] - 1
    j = np.array([6 * pos[int(g)] for g in c[ok, 0]], int) + c[ok, 1] - 1
    A = sp.coo_matrix((x[ok], (i, j)), shape=(6 * len(ids),) * 2).tocsr()
    lower, upper = sp.tril(A, -1), sp.triu(A, 1)
    if half is None:
        half = lower.nnz == 0 or upper.nnz == 0
    if half:
        A = A + lower.T + upper.T
        notes.append(f"{name}: one triangle given, mirrored")
    R = _rotation(ids, grid_list(source, ids)[1])
    return sp.csr_matrix(A if R is None else R.T @ A @ R), True


# ------------------------------------------------------------------------------------------------ main
def imported_mass(path, mm, *, name=None, length_scale=1.0, mass_scale=1.0, source=None, log=print) -> ImportedMass:
    """Mass matrix of the modal model ``mm`` (as read: file axes, SI) from ``path``.  ``source``: the bulk data that
    gave the coordinates (g-set order, output frames)."""
    path = Path(path)
    mats = read_matrix_file(path)
    nm = _choose(mats, name, path.name)
    A = mats[nm]
    ids = np.asarray(mm.node_ids if mm.node_ids is not None else np.arange(1, len(mm.nodes) + 1), int)
    notes: list[str] = []
    A, square = (_from_terms if isinstance(A, tuple) else _from_op4)(A, nm, ids, source, path.name, notes)
    n = len(ids)
    s6 = np.tile([1.0, 1, 1, length_scale, length_scale, length_scale], n)
    S = sp.diags(s6)
    Phi = np.asarray(mm.dof_vectors(), float)
    gm = np.asarray(mm.gen_mass, float).ravel()
    om = np.asarray(mm.omega, float).ravel()
    M = mass = None
    if square:
        M = (mass_scale * (S @ A @ S)).tocsr()
        asym = abs(M - M.T).max() if M.nnz else 0.0
        if asym > 1e-6 * max(abs(M).max(), 1e-300):
            raise _bad(f"{path.name}: matrix {nm} is not symmetric (largest difference {asym:.3g})",
                       "give the mass matrix (MGG)")
        Y = np.asarray(M @ Phi)
        t = [np.tile(np.eye(6)[k], n) for k in range(3)]
        mass = float(np.mean([x @ (M @ x) for x in t]))
    else:
        # translations of the shapes scale with the length unit: M Phi [file] -> ms S (M_file) S (Phi_SI)
        Yf = mass_scale * length_scale * (S @ A.toarray())
        G = Phi.T @ Yf                                               # (modes, columns of the file)
        cols = []
        for i in range(gm.size):
            lab = re.search(r"(\d+)\s*$", str(mm.labels[i]) if mm.labels else "")
            j = int(lab.group(1)) - 1 if lab else i
            if not (0 <= j < G.shape[1] and abs(G[i, j] - gm[i]) <= 0.05 * gm[i]):
                hit = np.flatnonzero(np.abs(G[i] - gm[i]) <= 0.05 * gm[i])
                if hit.size != 1:
                    raise _bad(f"{path.name}: no column of {nm} belongs to mode {i + 1} ({om[i] / 2 / np.pi:.4g} Hz): "
                               "phi^T M phi differs from its generalized mass",
                               "write MGH (or MGG) in the run that gave the modes, and check the units")
                j = int(hit[0])
            cols.append(j)
        Y = Yf[:, cols]
        notes.append(f"{nm} holds M Phi of the modes: inertia loads of the imported modes only")
    G = Phi.T @ Y
    err = np.abs(G - np.diag(gm)) / np.sqrt(np.outer(gm, gm))
    res = float(err.max())
    dia = np.diag(err)
    if np.median(dia) > 0.3:
        ratio = float(np.median(np.diag(G) / gm))
        raise _bad(f"{path.name}: matrix {nm} does not belong to these modes: phi^T M phi is {ratio:.4g} x the "
                   "generalized mass (median of the modes)",
                   "check the units of the matrix, and that it was written in the run that gave the modes")
    if res > 0.02:
        i, j = np.unravel_index(int(err.argmax()), err.shape)
        warn(f"mass matrix {nm}: phi^T M phi of the imported modes differs from the generalized masses by up to "
             f"{100 * res:.1f} % (modes {i + 1}, {j + 1}); the inertia loads carry that error")
    log(f"  mass matrix {nm} of {path.name}: " + (f"{mass:.5g} kg, " if mass is not None else "")
        + f"generalized masses reproduced within {100 * res:.2g} %")
    return ImportedMass(ids, np.asarray(mm.nodes, float), Phi, Y, gm, om, M, f"{nm} of {path.name}", res, mass, notes)
