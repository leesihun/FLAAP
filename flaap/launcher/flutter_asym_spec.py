"""Keys ``asym_massN`` and ``asym_other_half`` (flutter of a half model with a store on one side only) and their
checks; runtime: :mod:`flaap.launcher.flutter_asym`."""
from __future__ import annotations

import re
from pathlib import Path

from . import words_spec as W
from .diagnostics import Severity
from .ref_config import error_text, first_error

OTHER = {"symmetric": "antisymmetric", "antisymmetric": "symmetric"}
OTHER_HALF = "asym_other_half"
MASS_FORMAT = ("x, y, z, mass [, Ixx, Iyy, Izz]: a mass on one side of the aircraft only (y > 0 right, y < 0 left), at its "
               "centre of gravity [m], mass [kg], moments of inertia about its centre of gravity [kg m^2]. The model is "
               "a half model (symmetry symmetric or antisymmetric); the symmetric and the antisymmetric modes are solved "
               "together, coupled by this mass")
ASYM_INDEXED = {"asym_mass": (re.compile(r"^asym_mass(\d+)$"), MASS_FORMAT)}
ASYM_KEYS: dict[str, tuple[str, str]] = {
    OTHER_HALF: ("with asym_massN and a structure file that has one half of the aircraft only: config file of the same half "
                 "model with the other symmetry (its structure has the other conditions at the plane of symmetry). Not "
                 "needed for a structure of the whole aircraft, nor for a wing clamped at the root", "path"),
}


def mass_keys(vals) -> list[str]:
    rx = ASYM_INDEXED["asym_mass"][0]
    return sorted((k for k in vals if rx.match(k)), key=lambda k: int(rx.match(k).group(1)))


def parse_mass(value) -> list[float]:
    """``[x, y, z, m, Ixx, Iyy, Izz]`` of one row; ValueError with a plain message when it is wrong."""
    row = value if isinstance(value, list) else [value]
    try:
        x = [float(a) for a in row]
    except (TypeError, ValueError):
        raise ValueError("needs numbers: x, y, z, mass, and optionally three moments of inertia") from None
    if len(x) not in (4, 7):
        raise ValueError(f"needs 4 or 7 numbers (x, y, z, mass [, Ixx, Iyy, Izz]), not {len(x)}")
    x += [0.0] * (7 - len(x))
    if min(x[3:]) < 0:
        raise ValueError("has a negative mass or moment of inertia")
    return x


def asym_rules(pc, vals, rep) -> None:
    keys = mass_keys(pc.values)

    def add(code, msg, key, hint=None, sev=Severity.ERROR):
        rep.add(code, sev, msg, field_name=key, location=pc.location(key), hint=hint)

    other = vals.get(OTHER_HALF)
    if not keys:
        if other:
            add("CFG-KEY-003", f"{W.label(OTHER_HALF)} is only read with a store on one side (asym_mass1).", OTHER_HALF,
                "asym_mass1 1.2, 5.0, -0.3, 80", Severity.WARNING)
        return
    if vals.get("mode") == "gaf":
        add("CFG-KEY-003", "A store on one side is not used in mode gaf: the aerodynamics do not depend on it.", keys[0],
            sev=Severity.WARNING)
        return
    for k in keys:
        try:
            m = parse_mass(pc.values[k])
        except ValueError as exc:
            add("CFG-VALUE-005", f"{W.label(k)} {exc}.", k, f"{k} 1.2, 5.0, -0.3, 80")
            continue
        if m[1] == 0 and vals.get("symmetry") in OTHER:
            add("CFG-FLUTP-002", f"{W.label(k)} lies in the plane of symmetry (y = 0): it couples only motions that a store on "
                "one side would couple through its offset, so put it into the structure instead.", k, sev=Severity.WARNING)
    k0 = keys[0]
    sym = vals.get("symmetry")
    deck_sym = "symmetry" not in pc.values and "aero_deck" in pc.values      # AEROS of the deck: known at the run
    if sym not in OTHER and not deck_sym:
        add("CFG-FLUTP-002", f"{W.label(k0)} needs a half model. This case models both sides (symmetry {sym or 'none'}): "
            "there the mass goes into the structure, or into a variation row of the kind point mass.", k0,
            "symmetry symmetric   # or: variation1 point_mass, 1.2, 5.0, -0.3, 80")
    if vals.get("structure") in ("demo_aircraft", "legacy"):
        add("CFG-ROUTE-003", f"{W.label(k0)} needs mode shapes at structural nodes; structure {vals.get('structure')} has none.", k0)
    for k, why in (("hinge_dof", "the control rotations are extra degrees of freedom"),
                   ("mach_list", "it repeats the run at several Mach numbers; use a parameter study of mach"),
                   ("gaf_file", "the stored aerodynamics hold one symmetry only"),
                   ("gaf_save", "two tables would be written, one per symmetry"),
                   ("qhh_file", "the stored aerodynamics hold one symmetry only"),
                   ("tsd_increment", "the correction is made for one symmetry"),
                   ("rigid_body_axes", "a half model declares the motions of one symmetry only")):
        val = vals.get(k)
        if k in pc.values and val not in (None, False, "", "none", "no", []):
            add("CFG-FLUTP-002", f"{W.label(k0)} cannot be combined with {W.label(k)}: {why}.", k)
    if str(vals.get("sweep", "speed")) == "mach":
        add("CFG-FLUTP-002", f"{W.label(k0)} cannot be combined with a sweep over Mach; use a parameter study of mach.", "sweep",
            "study_key mach")
    if str(vals.get("mode_symmetry", "auto")) != "auto":
        add("CFG-FLUTP-002", f"{W.label(k0)} takes the modes of both symmetries; {W.label('mode_symmetry')} must be auto.",
            "mode_symmetry", "mode_symmetry auto")
    if any(re.match(r"^control\d+$", k) for k in pc.values):
        k = next(k for k in pc.values if re.match(r"^control\d+$", k))
        add("CFG-FLUTP-002", f"{W.label(k0)}: control surfaces are not used in this flutter solution; they are left out.", k,
            sev=Severity.NOTICE)
    for k in pc.values:
        if re.match(r"^variation\d+$", k):
            row = pc.values[k] if isinstance(pc.values[k], list) else [pc.values[k]]
            if row and str(row[0]).lower() == "point_mass":
                add("CFG-FLUTP-002", f"{W.label(k)}: a point mass variation of a half model is a mass on both sides and cannot be "
                    f"combined with {W.label(k0)}. To vary the store on one side use a parameter study.", k,
                    f"study_key {k0}")
    if other not in (None, "", "none"):
        p = Path(str(other)).expanduser()
        p = p if p.is_absolute() else pc.base_dir / p
        if not p.is_file():
            add("CFG-PATH-001", f"{W.label(OTHER_HALF)} does not exist: {p}", OTHER_HALF)
            return
        from .parser import parse_config
        try:
            o = parse_config(p).values
        except Exception as exc:                          # noqa: BLE001
            add("CFG-FLUTP-002", f"{W.label(OTHER_HALF)}: {p.name} cannot be read as a config file ({exc}).", OTHER_HALF)
            return
        if sym in OTHER and str(o.get("symmetry", "none")) != OTHER[sym]:
            add("CFG-FLUTP-002", f"{W.label(OTHER_HALF)}: {p.name} has symmetry {o.get('symmetry', 'none')}; this case is {sym}, "
                f"so the other one must be {OTHER[sym]}.", OTHER_HALF, f"symmetry {OTHER[sym]} in that file")
            return
        d = first_error(p, drop=(OTHER_HALF,))
        if d is not None:
            add("CFG-FLUTP-002", f"{W.label(OTHER_HALF)}: {error_text(p, d)}", OTHER_HALF, d.hint)
