"""ZAERO free-format modal file (``ASSIGN FEM=<file>, FORM=FREE``; ``structure zaero_fre``).

Format (ZAERO User's Manual, ASSIGN FEM FORM=FREE; checked on the F-16 MA41 example ``f16anti.fre`` against the
modal table ZAERO printed after reading it, ``f16ma41.out``)::

    $ comment lines (any number, also between the blocks)
    NGRID NMODE
    NGRID lines:  grid_id  x  y  z                 (FEM basic coordinates, deck FMLUNIT)
    per mode (NMODE times):
        [$ comment, e.g. "$ MODE 4: MISSILE PITCH MODE."]
        omega  gen_mass                            (omega in rad/s; generalized mass in the deck FMMUNIT)
        NGRID lines:  grid_id  T1 T2 T3 R1 R2 R3   (translations in FMLUNIT, rotations in rad)

The file carries no unit system and no symmetry: the units come from the config (``units in_lbf_s`` for a deck
with FMLUNIT IN / FMMUNIT SLIN) and the boundary condition (``BOUND=SYM | ANTI``) is the config's ``symmetry``.
"""
from __future__ import annotations

import os
import re

import numpy as np

from ..structures.modal import ModalModel
from .modal_import import ImportFormatError, assemble, pick_modes, resolve_gen_mass

__all__ = ["read_fre", "read_zaero_fre", "probe_zaero_fre"]


def _num(tok: str) -> float:
    s = tok.strip()
    # Fortran exponent without the letter: 1.234-5 / 1.234+5
    s = re.sub(r"(?<=[0-9.])([+-])(\d+)$", r"e\1\2", s) if "e" not in s.lower() else s
    return float(s.replace("D", "E").replace("d", "e"))


def read_fre(path: str) -> dict:
    """Raw content of a ``.fre`` file in its own units:
    ``{"ids", "xyz" (Ng, 3), "omega" (nm,), "gen_mass" (nm,), "shapes" (Ng, 6, nm), "titles" [nm]}``."""
    try:
        with open(path, "r", errors="replace") as f:
            lines = f.read().splitlines()
    except OSError as exc:
        raise ImportFormatError(f"{path}: cannot be read ({exc})") from None
    it = iter(enumerate(lines, 1))

    def nxt():
        com = None
        for no, ln in it:
            s = ln.strip()
            if not s:
                continue
            if s.startswith("$"):
                com = s
                continue
            return no, s.replace(",", " ").split(), com
        raise ImportFormatError(f"{path}: unexpected end of file")

    try:
        no, t, _ = nxt()
        if len(t) < 2:
            raise ImportFormatError(f"{path}: line {no}: expected 'NGRID NMODE', got {' '.join(t)!r}")
        ng, nm = int(t[0]), int(t[1])
        if ng < 1 or nm < 1:
            raise ImportFormatError(f"{path}: line {no}: NGRID {ng}, NMODE {nm}")
        ids = np.zeros(ng, int)
        xyz = np.zeros((ng, 3))
        for i in range(ng):
            no, t, _ = nxt()
            if len(t) != 4:
                raise ImportFormatError(f"{path}: line {no}: expected 'grid x y z', got {' '.join(t)!r}")
            ids[i] = int(t[0])
            xyz[i] = [_num(x) for x in t[1:4]]
        pos = {int(g): i for i, g in enumerate(ids)}
        if len(pos) != ng:
            raise ImportFormatError(f"{path}: duplicate grid ids in the grid list")
        om, gm = np.zeros(nm), np.zeros(nm)
        sh = np.zeros((ng, 6, nm))
        titles = []
        for m in range(nm):
            no, t, com = nxt()
            if len(t) != 2:
                raise ImportFormatError(f"{path}: line {no}: expected 'omega gen_mass' of mode {m + 1}, got "
                                        f"{' '.join(t)!r}")
            om[m], gm[m] = _num(t[0]), _num(t[1])
            titles.append(com.lstrip("$").strip() if com else f"MODE {m + 1}")
            seen = np.zeros(ng, bool)
            for _ in range(ng):
                no, t, _ = nxt()
                if len(t) != 7:
                    raise ImportFormatError(f"{path}: line {no}: expected 'grid T1 T2 T3 R1 R2 R3' (mode {m + 1}), "
                                            f"got {' '.join(t)!r}")
                g = int(t[0])
                if g not in pos:
                    raise ImportFormatError(f"{path}: line {no}: grid {g} is not in the grid list")
                seen[pos[g]] = True
                sh[pos[g], :, m] = [_num(x) for x in t[1:7]]
            if not seen.all():
                raise ImportFormatError(f"{path}: mode {m + 1}: {int((~seen).sum())} grid(s) missing")
    except ValueError as exc:
        raise ImportFormatError(f"{path}: not a ZAERO free-format modal file ({exc})") from None
    return {"ids": ids, "xyz": xyz, "omega": om, "gen_mass": gm, "shapes": sh, "titles": titles}


def _label(title: str, m: int) -> str:
    t = title.strip()
    if ":" in t:
        t = t.split(":", 1)[1].strip().rstrip(".")
    t = re.sub(r"[^A-Za-z0-9]+", "_", t).strip("_").lower()
    return f"mode{m + 1}" if not t or t.startswith("mode") else t


def probe_zaero_fre(path: str) -> dict:
    """Inventory for the preflight: ``{"nmodes", "nnodes", "freq_hz", "gen_mass_missing", "rotations"}``."""
    d = read_fre(path)
    return {"nmodes": int(d["omega"].size), "nnodes": int(d["ids"].size), "units": None,
            "freq_hz": [float(x) for x in d["omega"] / (2 * np.pi)],
            "gen_mass_missing": int(np.sum(~(d["gen_mass"] > 0))), "rotations": bool(np.any(d["shapes"][:, 3:]))}


def read_zaero_fre(path: str, nmodes: int | None = None, *, length_scale: float | None = None,
                   mass_scale: float | None = None, transform=None, origin=(0.0, 0.0, 0.0), modal_mass=None,
                   rigid: bool = False, skip_below_hz: float = 1e-3, log=None) -> ModalModel:
    """Modal model (SI) from a ZAERO ``.fre`` file; ``length_scale`` / ``mass_scale`` convert the file units
    (the config's ``units``) to SI; generalized masses scale with ``mass_scale * length_scale^2``."""
    say = log if log is not None else (lambda s: None)
    tag = "zaero_fre"
    d = read_fre(path)
    f = np.abs(d["omega"]) / (2 * np.pi)
    keep = pick_modes(f, nmodes, rigid, skip_below_hz, say, tag)
    nrig = sum(1 for i in keep if f[i] < skip_below_hz)
    gm = resolve_gen_mass(d["gen_mass"][keep], modal_mass, len(keep), say, tag, modes=[i + 1 for i in keep])
    ls, ms = float(length_scale or 1.0), float(mass_scale or 1.0)
    mm = assemble(d["ids"], d["xyz"], d["shapes"][:, :, keep], f[keep], gm, length_scale=ls, mass_scale=ms,
                  transform=transform, origin=origin, labels=[_label(d["titles"][i], i) for i in keep],
                  name=os.path.splitext(os.path.basename(path))[0], rigid_count=nrig)
    mm.file_modes = [int(i) + 1 for i in keep]
    mm.elements = {}
    say(f"  {tag}: {os.path.basename(path)}: {d['ids'].size} grids, {len(keep)} of {f.size} modes "
        f"(length x {ls:g}, mass x {ms:g} to SI)")
    return mm
