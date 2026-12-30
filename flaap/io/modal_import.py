"""Shared pieces of the modal-data importers (``unv``, ``nastran_pch``, ``nastran_op2``, ``abaqus``, ``modal_txt``).

* :class:`ImportFormatError` - the one exception the readers raise for a file they cannot use (a ``ValueError``,
  so the launcher reports it as a run error with the message, never as a traceback of a parsing detail).
* :func:`resolve_gen_mass` - the generalized-mass rule shared by all importers.
* :func:`real_mode` - complex (measured / damped) mode -> real normal mode, with the modal phase collinearity.
* :func:`assemble` - units, axis transform and :class:`~flaap.structures.modal.ModalModel` construction.
* :func:`pick_modes` - rigid / elastic selection and ``nmodes`` like the Nastran ``.f06`` reader.
"""
from __future__ import annotations

import re

import numpy as np
from ..errors import id_phrase as _id_phrase, number_list as _number_list

from ..structures.modal import ModalModel

__all__ = ["ImportFormatError", "resolve_gen_mass", "real_mode", "assemble", "pick_modes", "unit_scales",
           "index_elements", "GEN_MASS_NOTE"]


class ImportFormatError(ValueError):
    """A modal-data file that cannot be imported (unsupported variant, missing block, inconsistent content)."""


class BadRowError(ImportFormatError):
    """The file is of the right kind, but one of its rows is cut or has text in place of a number."""


def missing_rows(seen: dict, what: str) -> str | None:
    """Text of a warning when a node has a row in some modes but not in all (``seen``: mode -> node ids)."""
    every = set().union(*seen.values()) if seen else set()
    gone = [(k, every - set(v)) for k, v in sorted(seen.items()) if every - set(v)]
    if not gone:
        return None
    n = sum(len(x) for _, x in gone)
    return (f"the {what} {min(gone[0][1])} are listed for other modes but not for mode {gone[0][0]}"
            + (f" ({n} such rows in all)" if n > 1 else "") + "; they are taken as zero")


GEN_MASS_NOTE = ("unit generalized mass is assumed. That is right only when the mode shapes are mass-normalised "
                 "(phi^T M phi = 1 in the file's units). Flutter and response results depend on the shape scaling "
                 "relative to the generalized mass: the aerodynamic forces grow with the square of the shape "
                 "amplitude, so a wrong scaling changes the mass ratio and with it the flutter speed. Give the "
                 "values (modal_mass m1 m2 ...) or confirm the normalisation (modal_mass unit)")


def unit_scales(name: str) -> tuple[float, float]:
    """(length_scale, mass_scale) to SI of a FLAAP unit-system name (``si``, ``mm_tonne_s``, ``in_lbf_s``, ...)."""
    from ..launcher.specs import UNIT_ALIASES, UNIT_SYSTEMS          # lazy: the launcher imports flaap.io
    key = str(name).strip().lower()
    key = UNIT_ALIASES.get(key, key)
    if key not in UNIT_SYSTEMS:
        raise ImportFormatError(f"unknown unit system {name!r} (known: {', '.join(UNIT_SYSTEMS)})")
    ls, ms = UNIT_SYSTEMS[key][:2]
    return float(ls), float(ms)


def resolve_gen_mass(file_gm, modal_mass, nm: int, say, tag: str, modes=None) -> np.ndarray:
    """Generalized masses (file units) of ``nm`` modes.

    Rule (the same for every importer): 1) ``modal_mass`` = list of numbers: those values (file units);
    2) ``modal_mass unit``: the user states that the shapes are mass-normalised -> 1; 3) the values of the file
    where it carries them (> 0); 4) otherwise 1 with a WARNING that names the consequence for flutter.
    ``file_gm``: array with nan / 0 where the file has no value, or None.  ``modes``: mode numbers for the message.
    """
    gm = np.full(nm, np.nan)
    if file_gm is not None:
        fg = np.asarray(file_gm, float).ravel()
        gm[:min(nm, fg.size)] = fg[:nm]
    gm[~(gm > 0)] = np.nan
    mmass = modal_mass
    if isinstance(mmass, str):
        t = mmass.replace(",", " ").split()
        mmass = None if not t or t[0].lower() in ("file", "auto", "none") else \
            "unit" if t[0].lower() in ("unit", "1", "mass", "mass_normalised", "mass_normalized") and len(t) == 1 else t
    if mmass is not None and not isinstance(mmass, str):
        try:
            vals = np.array([float(x) for x in np.atleast_1d(mmass)], float)
        except (TypeError, ValueError):
            raise ImportFormatError(f"modal_mass {modal_mass!r}: expected 'file', 'unit' or a list of numbers") from None
        if vals.size == 1 and nm > 1:
            vals = np.full(nm, vals[0])
        if vals.size < nm or np.any(vals[:nm] <= 0):
            raise ImportFormatError(f"modal_mass: {vals.size} value(s) for {nm} modes (need one positive value per "
                                    "mode that is read, in the units of the file)")
        say(f"  {tag}: generalized masses from modal_mass ({nm} values)")
        return vals[:nm].copy()
    if mmass == "unit":
        if np.isfinite(gm).any() and not np.allclose(gm[np.isfinite(gm)], 1.0, rtol=1e-3):
            say(f"  {tag}: WARNING modal_mass unit overrides generalized masses of the file that are not 1 "
                f"({', '.join(f'{x:.4g}' for x in gm[np.isfinite(gm)][:6])})")
        return np.ones(nm)
    miss = ~np.isfinite(gm)
    if miss.any():
        ids = list(range(1, nm + 1)) if modes is None else [int(m) for m in modes]
        which = "all modes" if miss.all() else "mode(s) " + ", ".join(str(ids[i]) for i in np.flatnonzero(miss)[:12])
        say(f"  {tag}: WARNING no generalized mass in the file for {which}: {GEN_MASS_NOTE}")
        gm[miss] = 1.0
    return gm


def real_mode(z) -> tuple[np.ndarray, float, float]:
    """Real normal mode from a complex one: ``(real shape, MPC, phase [rad])``.

    The vector is rotated by the phase that maximises its real part in the least-squares sense
    (``theta = arg(sum z^2) / 2``) and the imaginary rest is dropped.  ``MPC`` is the modal phase collinearity
    (1 = all components on one line of the complex plane = a real mode up to a phase; 0 = no preferred phase),
    computed from the real / imaginary scatter: ``((Sxx - Syy)^2 + 4 Sxy^2) / (Sxx + Syy)^2``.
    """
    z = np.asarray(z, complex)
    x, y = z.real.ravel(), z.imag.ravel()
    sxx, syy, sxy = float(x @ x), float(y @ y), float(x @ y)
    tot = sxx + syy
    if tot == 0.0:
        return np.zeros(z.shape), 1.0, 0.0
    mpc = ((sxx - syy) ** 2 + 4.0 * sxy ** 2) / tot ** 2
    theta = 0.5 * np.arctan2(2.0 * sxy, sxx - syy)
    return (z * np.exp(-1j * theta)).real, float(mpc), float(theta)


def pick_modes(freq_hz, nmodes, rigid: bool, skip_below_hz: float, say, tag: str) -> list[int]:
    """Indices of the modes to keep: elastic modes (f >= ``skip_below_hz``) up to ``nmodes``, with the
    rigid-body modes in front when ``rigid``.  Raises when no elastic mode is left."""
    f = np.abs(np.asarray(freq_hz, float))
    el = [i for i in range(f.size) if f[i] >= skip_below_hz]
    rg = [i for i in range(f.size) if f[i] < skip_below_hz]
    if nmodes is not None:
        el = el[:int(nmodes)]
    if not el:
        raise ImportFormatError(f"{tag}: no elastic modes (frequencies "
                                f"{', '.join(f'{x:.3g}' for x in f[:8])} Hz; threshold {skip_below_hz} Hz)")
    if rg and not rigid:
        say(f"  {tag}: {len(rg)} rigid-body mode(s) below {skip_below_hz} Hz are omitted (rigid_modes false)")
    return (rg if rigid else []) + el


def file_mode_numbers(mm) -> np.ndarray:
    """Number in the structure file (from 1) of each mode of ``mm`` as read."""
    got = getattr(mm, "file_modes", None)
    if got is None:
        got = []
        for i in range(mm.nmodes):
            g = re.search(r"(\d+)\s*$", str(mm.labels[i]) if mm.labels else "")
            got.append(int(g.group(1)) if g else i + 1)
    return np.asarray(got, int)


def index_elements(elements: dict | None, ids) -> dict:
    """Display connectivity given in node ids -> node-index space (elements with unknown nodes are dropped)."""
    pos = {int(g): r for r, g in enumerate(np.asarray(ids).tolist())}
    out = {}
    for k, v in (elements or {}).items():
        el = [[pos[int(g)] for g in e] for e in v if all(int(g) in pos for g in e)]
        if el:
            out[k] = el
    return out


def assemble(ids, coords, shapes, freq_hz, gen_mass, *, length_scale=1.0, mass_scale=1.0, transform=None,
             origin=(0.0, 0.0, 0.0), labels=None, name="import", elements=None, rigid_count: int = 0) -> ModalModel:
    """ModalModel in SI / aero axes from file-unit data.

    ``coords`` (Nn, 3), ``shapes`` (Nn, 6, nm) and ``gen_mass`` are in the units of the file; lengths and
    translations are multiplied by ``length_scale``, generalized masses by ``mass_scale * length_scale^2``
    (rotations are unit free), so the modes stay consistent with their generalized masses.
    ``elements``: ``{"quads" | "tris" | "edges": [[node id, ...]]}`` for display.
    """
    ids = np.asarray(ids, int)
    coords = np.asarray(coords, float).reshape(-1, 3)
    sh = np.asarray(shapes, float)
    nm = sh.shape[2]
    if ids.size != coords.shape[0] or sh.shape[:2] != (coords.shape[0], 6):
        raise ImportFormatError(f"{name}: inconsistent arrays (ids {ids.size}, nodes {coords.shape}, shapes {sh.shape})")
    if not (np.isfinite(coords).all() and np.isfinite(sh).all()):
        raise ImportFormatError(f"{name}: non-finite node coordinates or mode shape values in the file")
    T = np.eye(3) if transform is None else np.asarray(transform, float)
    nodes = (coords * length_scale) @ T.T - np.asarray(origin, float)
    out = np.empty_like(sh)
    out[:, :3] = np.einsum("ij,njm->nim", T, sh[:, :3]) * length_scale
    out[:, 3:] = np.einsum("ij,njm->nim", T, sh[:, 3:])
    gm = np.asarray(gen_mass, float).ravel() * mass_scale * length_scale ** 2
    if gm.size != nm or np.any(~(gm > 0)):
        raise ImportFormatError(f"{name}: the generalized mass of mode(s) "
                                f"{_number_list([int(i) + 1 for i in np.where(~(gm > 0))[0]], 6)} is zero, negative or "
                                "missing; every mode needs a positive generalized mass")
    om = 2.0 * np.pi * np.abs(np.asarray(freq_hz, float).ravel())
    om[:rigid_count] = 0.0
    mm = ModalModel(nodes, out, om, gm.copy(), name=name,
                    labels=list(labels) if labels is not None else [f"mode{i + 1}" for i in range(nm)], node_ids=ids)
    mm.file_scales = (length_scale, mass_scale)
    mm.elements = index_elements(elements, ids)
    return mm
