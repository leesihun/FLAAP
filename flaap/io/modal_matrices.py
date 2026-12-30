"""Generalized mass, stiffness and damping matrices for imported modes (key ``modal_matrices_file``).

The file replaces what the modal run says about the modes with full matrices ``Mhh``, ``Khh``, ``Bhh`` in the
coordinates of those modes: a mass or a spring added after the modal run, modes that are not eigenvectors (shapes
of a test, branch modes, static shapes), dampers.  ZAERO takes the same matrices by ``ASSIGN MATRIX=`` as ``SMHH``,
``SKHH``, ``SBHH``.  A matrix that is not in the file keeps its value from the modal run.

FLAAP keeps the mass and the stiffness of a modal model as numbers per mode, so coupled matrices are carried over
by solving ``Khh c = w^2 Mhh c``: the model gets the modes ``Phi c`` of the coupled system.  They span the same
space, nothing is left out.  ``Bhh`` goes over as the full matrix ``c^T Bhh c``.

Files: Nastran OUTPUT4 (formatted or binary) or DMI cards.  Units: those of the structure file.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from ..errors import InputError
from ..structures.modal import ModalModel

NAMES = {"M": ("SMHH", "MHH", "AMHH", "MXX"), "K": ("SKHH", "KHH", "AKHH", "KXX"), "B": ("SBHH", "BHH", "ABHH", "BXX")}
WORD = {"M": "mass", "K": "stiffness", "B": "damping"}


def _bad(msg, hint=None):
    return InputError(msg, field_name="modal_matrices_file", hint=hint)


def read_matrices(path, bad=_bad) -> dict:
    """``{NAME: matrix}`` of an OUTPUT4 file (binary or text) or DMI cards; ``bad(message)`` makes the error."""
    from ..aero.gaf_io import is_binary_op4, read_op4_binary
    from .mode_stress import _is_dmi
    from .op4 import read_op4_matrices
    path = Path(path)
    try:
        if is_binary_op4(path):
            return {k.upper(): a for k, a in read_op4_binary(path).items()}
        if _is_dmi(path):
            from .nastran import _cards
            from .nastran_aero import _dmi
            return {k.upper(): a for k, a in _dmi(_cards(str(path))).items()}
        return {m.name.upper(): m.data for m in read_op4_matrices(path)}
    except InputError:
        raise
    except (ValueError, NotImplementedError, IndexError) as e:
        from .bad_fields import explain
        raise bad(f"{path.name}: not a Nastran OUTPUT4 file and no DMI cards ({explain(path, e) or e})") from None


def read_modal_matrices(path) -> dict:
    """``{"M" | "K" | "B": (name, square array)}`` of an OUTPUT4 file or DMI cards."""
    path = Path(path)
    if not path.is_file():
        raise _bad(f"file of the generalized matrices not found: {path}")
    mats = read_matrices(path)
    out = {}
    for k, names in NAMES.items():
        nm = next((n for n in names if n in mats), None)
        if nm is None:
            continue
        a = np.asarray(mats[nm].toarray() if hasattr(mats[nm], "toarray") else mats[nm])
        if np.iscomplexobj(a):
            if np.abs(a.imag).max() > 1e-12 * max(np.abs(a).max(), 1e-300):
                raise _bad(f"{path.name}: the {WORD[k]} matrix {nm} is complex.",
                           "write its real part; structural damping goes in the key damping")
            a = a.real
        a = np.atleast_2d(a.astype(float))
        if 1 in a.shape and a.size > 1:
            a = np.diag(a.ravel())                                    # a diagonal given as a vector
        if a.shape[0] != a.shape[1]:
            raise _bad(f"{path.name}: the {WORD[k]} matrix {nm} is {a.shape[0]} x {a.shape[1]}, not square.")
        if not np.isfinite(a).all():
            raise _bad(f"{path.name}: the {WORD[k]} matrix {nm} has values that are not numbers.")
        out[k] = (nm, a)
    if not out:
        raise _bad(f"{path.name} holds {', '.join(mats) or 'no matrix'}; none is a generalized mass, stiffness or "
                   "damping matrix.", "name them SMHH, SKHH, SBHH (or MHH, KHH, BHH)")
    return out


def _coupling(a) -> float:
    """Largest off-diagonal term relative to its diagonal terms."""
    d = np.sqrt(np.abs(np.diag(a)))
    s = np.outer(d, d)
    off = np.abs(a - np.diag(np.diag(a)))
    big = float(np.abs(a).max()) or 1.0
    return float((off / np.maximum(s, 1e-12 * big)).max()) if a.size > 1 else 0.0


def _elastic(M, K):
    """Eigenvectors (columns, largest term +1) and eigenvalues of ``K c = lam M c``."""
    from scipy.linalg import eigh
    lam, c = eigh(K, M)
    c = c / c[np.argmax(np.abs(c), axis=0), np.arange(c.shape[1])]
    return lam, c


def apply_modal_matrices(path, mm, *, length_scale=1.0, mass_scale=1.0, log=print) -> ModalModel:
    """``mm`` (as read: SI, file axes) with the generalized matrices of ``path``."""
    from .modal_import import file_mode_numbers
    path = Path(path)
    got = read_modal_matrices(path)
    n = mm.nmodes
    num = file_mode_numbers(mm)
    sc = float(mass_scale) * float(length_scale) ** 2
    full = {"M": mm.M, "K": mm.K, "B": None}
    for k, (nm, a) in got.items():
        if a.shape[0] != n:
            if a.shape[0] < num.max():
                raise _bad(f"{path.name}: the {WORD[k]} matrix {nm} has {a.shape[0]} rows, but the structure uses "
                           f"{n} modes up to mode {num.max()} of its file.",
                           "one row and column per mode of the structure file, in its order")
            i = num - 1
            out = np.setdiff1d(np.arange(a.shape[0]), i)
            d = np.sqrt(np.abs(np.diag(a))) + 1e-300
            lost = float((np.abs(a[np.ix_(i, out)]) / np.outer(d[i], d[out])).max()) if out.size else 0.0
            a = a[np.ix_(i, i)]
            log(f"  {path.name}: {nm} rows and columns of the {n} modes in use"
                + (f"; their coupling with the modes left out (up to {100 * lost:.2g} %) is dropped" if lost > 1e-6 else ""))
        if k != "B":
            asym = float(np.abs(a - a.T).max() / max(np.abs(a).max(), 1e-300))
            if asym > 1e-3:
                raise _bad(f"{path.name}: the {WORD[k]} matrix {nm} is not symmetric (by {100 * asym:.2g} %).")
            a = 0.5 * (a + a.T)
        full[k] = a * sc
    M, K, B = full["M"], full["K"], full["B"]
    try:
        np.linalg.cholesky(M)
    except np.linalg.LinAlgError:
        raise _bad(f"{path.name}: the generalized mass matrix is not positive definite.",
                   "every mode needs a positive mass; check the order of the modes and the units") from None
    c = np.eye(n)
    lam = np.diag(K) / np.diag(M)
    rig = np.flatnonzero(mm.omega <= 1e-9)
    scale = max(float(np.abs(lam).max()), 1e-300)
    if rig.size and np.abs(K[rig]).max() > 1e-9 * scale * float(np.diag(M).max()):
        rig = np.array([], int)                                       # the rigid modes got a stiffness: springs
    el = np.setdiff1d(np.arange(n), rig)
    mixed = max(_coupling(M), _coupling(K)) > 1e-9
    if mixed:
        if rig.size:                                                  # rigid modes first, in their order
            L = np.linalg.cholesky(M[np.ix_(rig, rig)])
            R = np.zeros((n, rig.size))
            R[rig] = np.linalg.inv(L).T
            R /= np.diag(R[rig])
            c[:, rig] = R
            c[np.ix_(rig, el)] = -np.linalg.solve(M[np.ix_(rig, rig)], M[np.ix_(rig, el)])
        if el.size:
            E = c[:, el]
            lam_e, ce = _elastic(E.T @ M @ E, E.T @ K @ E)
            c[:, el] = E @ ce
            lam = lam.copy()
            lam[el] = lam_e
    lam[rig] = 0.0
    if lam.min() < -1e-9 * scale:
        raise _bad(f"{path.name}: the generalized stiffness matrix gives a negative stiffness.",
                   "check the signs, the order of the modes and the units")
    m = np.einsum("ij,ik,kj->j", c, M, c)
    vis = mm.viscous
    if B is not None:
        vis = B if vis is None else vis + B
    out = ModalModel(mm.nodes, mm.shapes @ c, np.sqrt(np.maximum(lam, 0.0)), m, mm.damping.copy(), mm.fe, mm.name,
                     list(mm.labels) if mm.labels else None, mm.node_ids, None if vis is None else c.T @ vis @ c)
    for k in ("grid_source", "file_scales", "elements", "file_modes"):
        if hasattr(mm, k):
            setattr(out, k, getattr(mm, k))
    names = ", ".join(f"{WORD[k]} {nm}" for k, (nm, _) in got.items())
    out.matrix_note = f"{path.name} ({names})" + ("; modes of the coupled matrices" if mixed else "")
    log(f"  generalized matrices from {out.matrix_note}")
    if {"M", "K"} & set(got):
        f0, f1 = np.sort(mm.freq_hz), np.sort(out.freq_hz)
        log("    frequencies [Hz]: " + ", ".join(f"{a:.4g} -> {b:.4g}" for a, b in list(zip(f0, f1))[:8])
            + (" ..." if n > 8 else ""))
    return out
