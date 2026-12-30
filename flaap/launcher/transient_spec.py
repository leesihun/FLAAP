"""Key catalogue, defaults and validation of the ``transient`` route (response to prescribed nodal
forces, store-ejection loads).

Registered in :mod:`flaap.launcher.specs` from the names exported here::

    INDEXED_PATTERNS.update(TRANSIENT_INDEXED)
    _route("transient", TRANSIENT_DESCRIPTION, TRANSIENT_MODES,
           STRUCT_AERO + FLIGHT + (TRANSIENT_LOAD_KEYS, TRANSIENT_STORE_KEYS), TRANSIENT_DEFAULTS,
           TRANSIENT_REQUIRED, validators=(transient_rules,), mode_keys=TRANSIENT_MODE_KEYS,
           essential=TRANSIENT_ESSENTIAL)

The physics is in :mod:`flaap.transient`; the route function is
:func:`flaap.launcher.transient_routes.route_transient`.

``loadN`` and ``storeN`` are lines of ``field=value`` items (blank or comma separated; a value with
several numbers is written with commas, ``dir=0,0,1``)::

    load1   node=21 dof=fz shape=half_sine amp=20000 t0=0.0 dur=0.05
    load2   at=0.6,3.0,0 dir=0,0,1 shape=table points=0,0,0.01,15000,0.04,0
    store1  node=11 mass=250 cg=0.1,0,-0.3 inertia=4,60,60 t_release=0.02
"""
from __future__ import annotations

import re
from pathlib import Path

from .diagnostics import Severity
from . import words_spec as W

TRANSIENT_DESCRIPTION = ("Transient aeroelastic response to prescribed nodal forces / moments (loadN time histories "
                         "at structural nodes) on the Roger-RFA state space, in flight or in vacuo; store ejection "
                         "(ejector reaction pulses + sudden release of the store mass and weight).")

TRANSIENT_MODES: dict[str, str] = {
    "force": "response of the restrained or free-flying flexible vehicle to the loadN force / moment time "
             "histories: nodal displacement, velocity, acceleration, load factor, station loads (summation of "
             "forces and mode displacement), peaks",
    "eject": "store ejection: the loadN ejector reaction pulses plus, at the release time, the removal of the "
             "store mass from the generalized mass and of its weight n_z g m_s (store_* keys or storeN, several "
             "stores with their own release times)",
    "frequency": "frequency response (steady harmonic) to loadN rows: nodal forces / moments, control-surface "
                 "rotations and prescribed motion of a structural DOF, amplitude and phase of the displacements, "
                 "constraint (SPC) forces and station loads over a frequency list, on the tabulated GAFs",
}

DOFS = ("fx", "fy", "fz", "mx", "my", "mz")
MOTIONS = ("ux", "uy", "uz", "rx", "ry", "rz")
SHAPES = {"step": "step", "pulse": "pulse", "rect": "pulse", "rectangular": "pulse",
          "half_sine": "half_sine", "halfsine": "half_sine", "sine": "half_sine",
          "triangle": "triangle", "triangular": "triangle",
          "one_minus_cos": "one_minus_cos", "1-cos": "one_minus_cos", "1_cos": "one_minus_cos",
          "cosine": "one_minus_cos", "ramp": "ramp", "table": "table"}
SHAPE_NAMES = ("step", "pulse", "half_sine", "triangle", "one_minus_cos", "ramp", "table")
NEEDS_DURATION = ("pulse", "half_sine", "triangle", "one_minus_cos", "ramp")
CURVED = ("half_sine", "one_minus_cos")

LOAD_FORMAT = ("field=value ... [fields: node=ID | at=x,y,z (nearest node); dof=fx|fy|fz|mx|my|mz | dir=dx,dy,dz "
               "(force direction) | mdir=mx,my,mz (moment axis); shape=step|pulse|half_sine|triangle|one_minus_cos|"
               "ramp|table; amp=A [N or N m]; t0=start [s]; dur=duration [s]; table: points=t1,f1,t2,f2,... or "
               "col=K (force column K of load_file); name=label.  Mode frequency: amp is the amplitude "
               "(constant, or the factor of the table points=f1,a1,f2,a2,... / col=K of load_file, f in Hz), "
               "t0 a time delay [s] (phase -w t0), phase=P [deg]; instead of a force: control=NAME (rotation of a "
               "control surface, amp in deg) or node=ID motion=ux|uy|uz|rx|ry|rz (prescribed displacement [m, "
               "rad] of that DOF)]")
STORE_FORMAT = ("field=value ... [fields: node=ID | at=x,y,z (attachment node); mass=m [kg]; cg=dx,dy,dz (c.g. "
                "offset from the node [m]); inertia=Ixx,Iyy,Izz[,Ixy,Ixz,Iyz] about the store c.g. [kg m^2]; "
                "t_release=T [s]; in_model=true|false; name=label]")

TRANSIENT_INDEXED = {
    "load": (re.compile(r"^load(\d+)$"), LOAD_FORMAT),
    "store": (re.compile(r"^store(\d+)$"), STORE_FORMAT),
}

TRANSIENT_LOAD_KEYS: dict[str, tuple[str, str]] = {
    "in_vacuo": ("structural transient without aerodynamics (q = 0); velocity, mach and the aero mesh are not "
                 "used (default false)", "bool"),
    "load_file": ("text file of tabulated load histories for loadN shape=table col=K: columns t, F1, F2, ... "
                  "(blank or comma separated; % # ! comment lines), linear interpolation, zero before the first "
                  "row and held after the last", "path"),
    "t_end": ("simulation end time [s] (default: end of the last load / release + 5 periods of the lowest "
              "elastic mode)", "float"),
    "dt": ("output time step [s] (default: min(T of the highest retained mode / 20, shortest pulse / 50)); "
           "piecewise-linear loads are integrated exactly at any dt, half-sine / 1-cos pulses by their chords",
           "float"),
    "response_nodes": ("structural node ids whose displacement / velocity / acceleration histories are written "
                       "(the loaded and store nodes are always included)", "list"),
    "response_dofs": ("nodal response components: ux, uy, uz, rx, ry, rz (default uz, plus the loaded direction "
                      "at each loaded node)", "list"),
}

TRANSIENT_STORE_KEYS: dict[str, tuple[str, str]] = {
    "store_node": ("eject: structural node id of the store attachment (pylon) node", "int"),
    "store_at": ("eject: attachment point x, y, z instead of store_node (the nearest structural node is used)",
                 "list"),
    "store_mass": ("eject: store mass m_s [kg] (of the modelled half on a symmetric half model)", "float"),
    "store_cg": ("eject: store c.g. offset dx, dy, dz from the attachment node [m] (default 0, 0, 0)", "list"),
    "store_inertia": ("eject: store inertia about its c.g. Ixx, Iyy, Izz [, Ixy, Ixz, Iyz] [kg m^2] (default 0: "
                      "point mass)", "list"),
    "release_time": ("eject: release time [s] (default 0); the ejector loadN should start at this time", "float"),
    "store_in_model": ("eject: true (default) = the modal model contains the store, its mass is removed at the "
                       "release (M - Phi_s^T M_s Phi_s); false = clean modal model, the store mass is added "
                       "until the release", "bool"),
    "nz": ("eject: load factor n_z of the trimmed flight before the release; the released store weight is "
           "n_z g m_s (default 1)", "float"),
}

TRANSIENT_DEFAULTS: dict = {"in_vacuo": False}

# Applied by the route when the key is not given (not logged as defaults in mode force, which does not read them).
EJECT_DEFAULTS: dict = {"release_time": 0.0, "store_in_model": True, "nz": 1.0}

TRANSIENT_REQUIRED: dict[str, tuple[str, ...]] = {"force": (), "eject": ()}

_STORE_ONLY = tuple(TRANSIENT_STORE_KEYS)
TRANSIENT_MODE_KEYS: dict[str, tuple[str, ...]] = {
    **{k: ("eject",) for k in _STORE_ONLY},
    "velocities": (), "methods": (), "weak_crossing_g": (),
    **{k: ("force", "eject") for k in ("hinge_dof", "hinge_frequency", "hinge_stiffness", "hinge_damping",
                                       "nonlinear_residual", "nonlinear_check_tol", "actuator")},
}

TRANSIENT_ESSENTIAL: dict[str, tuple[str, ...]] = {
    "force": ("structure", "velocity", "mach", "altitude", "in_vacuo", "load_file", "t_end", "dt",
              "response_nodes", "damping", "nmodes"),
    "eject": ("structure", "velocity", "mach", "altitude", "store_node", "store_mass", "store_cg",
              "store_inertia", "release_time", "store_in_model", "nz", "t_end", "dt", "response_nodes", "damping",
              "nmodes"),
}

LOAD_FIELDS = ("node", "at", "dof", "dir", "mdir", "shape", "amp", "t0", "dur", "points", "col", "name",
               "phase", "control", "motion")
STORE_FIELDS = ("node", "at", "mass", "cg", "inertia", "t_release", "in_model", "name")


# ----------------------------------------------------------------- field=value lines
def _tok(x) -> str:
    if isinstance(x, bool):
        return "true" if x else "false"
    return repr(x) if isinstance(x, float) else str(x)


def parse_fields(value) -> dict[str, list[str]]:
    """``field=value`` items of a loadN / storeN value (as parsed: a string or a list of tokens) ->
    ``{field: [value tokens]}``.  Tokens without ``=`` continue the value of the field before them."""
    items = value if isinstance(value, (list, tuple)) else [value]
    text = re.sub(r"\s*=\s*", "=", " ".join(_tok(x) for x in items))
    fields: dict[str, list[str]] = {}
    cur = None
    for t in (t for t in re.split(r"[\s,;]+", text) if t):
        if "=" in t:
            k, val = t.split("=", 1)
            k = k.strip().lower()
            if not k:
                raise ValueError(f"'{t}': a field name is missing before '='")
            if k in fields:
                raise ValueError(f"field {k} given twice")
            fields[k] = [val] if val != "" else []
            cur = k
        elif cur is None:
            raise ValueError(f"expected field=value, got {t!r}")
        else:
            fields[cur].append(t)
    return fields


def _floats(fields, key, n=None, what=None):
    try:
        x = [float(t) for t in fields[key]]
    except ValueError:
        raise ValueError(f"{key}={','.join(fields[key])}: numbers expected") from None
    if n is not None and len(x) not in (n if isinstance(n, tuple) else (n,)):
        raise ValueError(f"{key} needs {what or n} values (got {len(x)})")
    return x


def _one(fields, key) -> str:
    if len(fields[key]) != 1:
        raise ValueError(f"{key} needs one value (got {len(fields[key])}: {' '.join(fields[key]) or 'none'})")
    return fields[key][0]


def _where(fields, out, what):
    if "node" in fields and "at" in fields:
        raise ValueError("give node=ID or at=x,y,z, not both")
    if "node" in fields:
        try:
            out["node"] = int(float(_one(fields, "node")))
        except ValueError:
            raise ValueError(f"node={','.join(fields['node'])}: a structural node id (integer) expected") from None
    elif "at" in fields:
        out["at"] = _floats(fields, "at", 3, "three (x, y, z)")
    else:
        raise ValueError(f"the {what} needs node=ID (structural node id) or at=x,y,z (nearest node)")


def load_spec(value, key: str = "load") -> dict:
    """Checked fields of one ``loadN`` value; raises ValueError with an actionable message."""
    f = parse_fields(value)
    bad = [k for k in f if k not in LOAD_FIELDS]
    if bad:
        raise ValueError(f"unknown field(s) {', '.join(bad)}; fields: {', '.join(LOAD_FIELDS)}")
    out: dict = {"name": _one(f, "name") if "name" in f else key}
    if "phase" in f:
        out["phase"] = _floats(f, "phase", 1)[0]
    if "control" in f:                                   # mode frequency: rotation of a control surface
        if any(k in f for k in ("node", "at", "dof", "dir", "mdir", "motion")):
            raise ValueError("control=NAME rotates a control surface: give no node / at / dof / dir / mdir / motion")
        out["control"] = _one(f, "control")
    elif "motion" in f:                                  # mode frequency: prescribed displacement of one DOF
        _where(f, out, "load")
        if any(k in f for k in ("dof", "dir", "mdir")):
            raise ValueError("motion=... prescribes a displacement: give no dof / dir / mdir")
        mo = _one(f, "motion").lower()
        if mo not in MOTIONS:
            raise ValueError(f"motion={mo}: use one of {', '.join(MOTIONS)}")
        out["motion"] = mo
    else:
        _where(f, out, "load")
        if "dof" in f and ("dir" in f or "mdir" in f):
            raise ValueError("give dof=... or dir= / mdir=, not both")
        if "dof" in f:
            d = _one(f, "dof").lower()
            if d not in DOFS:
                raise ValueError(f"dof={d}: use one of {', '.join(DOFS)}")
            out["dof"] = d
        for k in ("dir", "mdir"):
            if k in f:
                x = _floats(f, k, 3, "three")
                if not any(x):
                    raise ValueError(f"{k} must not be the zero vector")
                out[k] = x
        if not any(k in out for k in ("dof", "dir", "mdir")):
            raise ValueError("the load needs a direction: dof=fx|fy|fz|mx|my|mz, dir=dx,dy,dz (force) or "
                             "mdir=mx,my,mz (moment axis)")
    shape = _one(f, "shape").lower() if "shape" in f else ("table" if ("points" in f or "col" in f) else "step")
    if shape not in SHAPES:
        raise ValueError(f"shape={shape}: use one of {', '.join(SHAPE_NAMES)}")
    shape = out["shape"] = SHAPES[shape]
    out["t0"] = _floats(f, "t0", 1)[0] if "t0" in f else 0.0
    if shape == "table":
        out["amp"] = _floats(f, "amp", 1)[0] if "amp" in f else 1.0
        if "points" in f and "col" in f:
            raise ValueError("shape=table: give points=t1,f1,... or col=K (load_file), not both")
        if "points" in f:
            p = _floats(f, "points")
            if len(p) < 4 or len(p) % 2:
                raise ValueError("points needs pairs t1,f1,t2,f2,... (at least two points)")
            if any(b < a for a, b in zip(p[0::2], p[2::2])):
                raise ValueError("points: the times must not decrease")
            out["points"] = p
        elif "col" in f:
            try:
                out["col"] = int(float(_one(f, "col")))
            except ValueError:
                raise ValueError("col needs the force column number of load_file (1 = first)") from None
            if out["col"] < 1:
                raise ValueError("col counts the force columns of load_file from 1")
        else:
            raise ValueError("shape=table needs points=t1,f1,t2,f2,... or col=K with the load_file key")
        if "dur" in f:
            raise ValueError("dur is not used with shape=table (the table gives the times)")
        out["dur"] = 0.0
    else:
        if "amp" not in f:
            raise ValueError("amp=<angle [deg]> is missing" if "control" in out else
                             "amp=<force [N] or moment [N m]> is missing")
        out["amp"] = _floats(f, "amp", 1)[0]
        if "points" in f or "col" in f:
            raise ValueError(f"points / col belong to shape=table (here shape={shape})")
        if shape in NEEDS_DURATION:
            if "dur" not in f:
                raise ValueError(f"shape={shape} needs dur=<duration [s]>")
            out["dur"] = _floats(f, "dur", 1)[0]
            if not out["dur"] > 0:
                raise ValueError(f"dur must be positive (got {out['dur']:g})")
        else:
            if "dur" in f:
                raise ValueError("a step has no duration: use shape=pulse for a rectangular pulse")
            out["dur"] = 0.0
    return out


def _inertia_rule(name: str, I) -> None:
    """Ixx, Iyy, Izz [, Ixy, Ixz, Iyz] of a real body: no axis has a negative moment of inertia."""
    if min(I[:3]) < 0:
        raise ValueError(f"{name}: Ixx, Iyy, Izz must not be negative")
    if len(I) == 6 and any(I[3:]):
        import numpy as np
        a, b, c, d, e, f = I
        if np.linalg.eigvalsh([[a, -d, -e], [-d, b, -f], [-e, -f, c]])[0] < -1e-9 * max(I[:3]):
            raise ValueError(f"{name}: the products of inertia Ixy, Ixz, Iyz are too large for Ixx, Iyy, Izz (about some "
                             "axis the moment of inertia would be negative)")


def store_spec(value, key: str = "store", defaults: dict | None = None) -> dict:
    """Checked fields of one ``storeN`` value."""
    f = parse_fields(value)
    bad = [k for k in f if k not in STORE_FIELDS]
    if bad:
        raise ValueError(f"unknown field(s) {', '.join(bad)}; fields: {', '.join(STORE_FIELDS)}")
    d = dict(EJECT_DEFAULTS, **(defaults or {}))
    out: dict = {"name": _one(f, "name") if "name" in f else key}
    _where(f, out, "store")
    if "mass" not in f:
        raise ValueError("mass=<store mass [kg]> is missing")
    out["mass"] = _floats(f, "mass", 1)[0]
    if not out["mass"] > 0:
        raise ValueError(f"mass must be positive (got {out['mass']:g})")
    out["cg"] = _floats(f, "cg", 3, "three (dx, dy, dz)") if "cg" in f else [0.0, 0.0, 0.0]
    out["inertia"] = _floats(f, "inertia", (3, 6), "3 (Ixx, Iyy, Izz) or 6 (+ Ixy, Ixz, Iyz)") \
        if "inertia" in f else None
    if out["inertia"]:
        _inertia_rule("inertia", out["inertia"])
    out["t_release"] = _floats(f, "t_release", 1)[0] if "t_release" in f else float(d["release_time"])
    if out["t_release"] < 0:
        raise ValueError("t_release must not be negative (the run starts at t = 0 in trimmed flight)")
    if "in_model" in f:
        b = _one(f, "in_model").lower()
        if b not in ("true", "false"):
            raise ValueError("in_model=true or in_model=false")
        out["in_model"] = b == "true"
    else:
        out["in_model"] = bool(d["store_in_model"])
    return out


def _numbered(vals: dict, kind: str) -> list[str]:
    rx = TRANSIENT_INDEXED[kind][0]
    return sorted((k for k in vals if rx.match(k)), key=lambda k: int(rx.match(k).group(1)))


def load_specs(vals: dict) -> list[dict]:
    """All loadN of a config, in number order (ValueError names the key)."""
    out = []
    for k in _numbered(vals, "load"):
        try:
            out.append(dict(load_spec(vals[k], k), key=k))
        except ValueError as exc:
            raise ValueError(f"{k}: {exc}") from None
    return out


def scalar_store(vals: dict) -> dict | None:
    """The store of the store_* keys (None when neither store_mass nor store_node / store_at is given)."""
    if not any(k in vals for k in ("store_mass", "store_node", "store_at")):
        return None
    if "store_mass" not in vals:
        raise ValueError("store_mass: the store mass [kg] is missing")
    if "store_node" not in vals and "store_at" not in vals:
        raise ValueError("store_node: give the attachment node id (store_node) or point (store_at x, y, z)")
    if "store_node" in vals and "store_at" in vals:
        raise ValueError("store_at: give store_node or store_at, not both")
    out: dict = {"name": "store", "key": "store_mass"}
    if "store_node" in vals:
        out["node"] = int(vals["store_node"])
    else:
        at = vals["store_at"]
        if not (isinstance(at, list) and len(at) == 3):
            raise ValueError("store_at: needs three coordinates x, y, z")
        out["at"] = [float(x) for x in at]
    out["mass"] = float(vals["store_mass"])
    if not out["mass"] > 0:
        raise ValueError(f"store_mass: must be positive (got {out['mass']:g})")
    cg = vals.get("store_cg", [0.0, 0.0, 0.0])
    if not (isinstance(cg, list) and len(cg) == 3):
        raise ValueError("store_cg: needs three offsets dx, dy, dz from the attachment node")
    out["cg"] = [float(x) for x in cg]
    I = vals.get("store_inertia")
    if I is not None:
        I = I if isinstance(I, list) else [I]
        if len(I) not in (3, 6):
            raise ValueError("store_inertia: needs Ixx, Iyy, Izz [, Ixy, Ixz, Iyz]")
        I = [float(x) for x in I]
        _inertia_rule("store_inertia", I)
    out["inertia"] = I
    out["t_release"] = float(vals.get("release_time", EJECT_DEFAULTS["release_time"]))
    if out["t_release"] < 0:
        raise ValueError("release_time: must not be negative (the run starts at t = 0 in trimmed flight)")
    out["in_model"] = bool(vals.get("store_in_model", EJECT_DEFAULTS["store_in_model"]))
    return out


def store_specs(vals: dict) -> list[dict]:
    """The store of the store_* keys followed by all storeN (release_time / store_in_model are the
    defaults of the storeN lines)."""
    out = []
    s = scalar_store(vals)
    if s is not None:
        out.append(s)
    for k in _numbered(vals, "store"):
        try:
            out.append(dict(store_spec(vals[k], k, vals), key=k))
        except ValueError as exc:
            raise ValueError(f"{k}: {exc}") from None
    return out


# ----------------------------------------------------------------- validation
def _isnum(x) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def transient_rules(pc, vals: dict, rep) -> None:
    """Route-specific checks (positivity of velocity, density, t_end, dt is a common validator)."""
    def add(code, sev, msg, key, hint=None, strict=False):
        rep.add(code, sev, msg, field_name=key, location=pc.location(key), hint=hint, promote_in_strict=strict)

    mode = vals.get("mode")
    vac = vals.get("in_vacuo") is True
    if not vac and "velocity" not in vals:
        add("CFG-TRANS-001", Severity.ERROR, "The flight speed is missing.", "velocity",
            hint="Give the speed, or leave the air out (in vacuo).   (config line: velocity 120, or in_vacuo true)")
    if vac:
        used = [k for k in ("velocity", "mach", "altitude", "density") if k in pc.values]
        if used:
            add("CFG-TRANS-001", Severity.NOTICE, f"in_vacuo true: {', '.join(used)} not used (no aerodynamics).",
                used[0])
    load_store_rules(pc, vals, rep, mode)


def load_store_rules(pc, vals: dict, rep, mode, closed_loop: bool = False) -> None:
    """Checks of the loadN / storeN rows, the store_* keys and the time step.  ``closed_loop``: ase / mode force, where
    loads and stores are both optional (one of them is needed)."""
    def add(code, sev, msg, key, hint=None, strict=False):
        rep.add(code, sev, msg, field_name=key, location=pc.location(key), hint=hint, promote_in_strict=strict)

    # loads
    commands = [k for k in vals if re.match(r"^command\d+$", k)]
    loads = []
    for k in _numbered(vals, "load"):
        try:
            loads.append(dict(load_spec(vals[k], k), key=k))
        except ValueError as exc:
            add("CFG-TRANS-002", Severity.ERROR, f"{k}: {exc}.", k,
                hint="e.g. load1 node=21 dof=fz shape=half_sine amp=20000 t0=0.0 dur=0.05")
    if closed_loop:
        if not commands and not _numbered(vals, "load") and not _numbered(vals, "store") \
                and not any(k in vals for k in ("store_mass", "store_node", "store_at")):
            add("CFG-TRANS-003", Severity.ERROR, "Nothing acts on the aircraft yet: add a load, a store to release or a "
                "control command.", "load1",
                hint="A load acts at a node of the structure   (config line: load1 node=21 dof=fz shape=half_sine "
                     "amp=20000 t0=0.0 dur=0.05   # or store1 ..., command1 ...)")
    elif mode == "force" and not commands and not _numbered(vals, "load"):
        add("CFG-TRANS-003", Severity.ERROR, "Nothing acts on the aircraft yet: add a load or a control command.",
            "load1", hint="A load acts at a node of the structure   (config line: load1 node=21 dof=fz shape=half_sine "
                          "amp=20000 t0=0.0 dur=0.05   # or command1 ...)")
    if mode != "frequency":
        for ld in loads:
            used = [f for f in ("control", "motion", "phase") if f in ld]
            if used:
                add("CFG-TRANS-010", Severity.ERROR, f"{ld['key']}: {', '.join(used)} belong to the frequency-response "
                    f"mode (mode frequency); a time history has no phase, control rotation or prescribed motion "
                    "in this mode.", ld["key"], hint="command1 control=NAME shape=ramp amp=5 t0=0.2 dur=0.1   # moves a "
                    "control surface in time" if used == ["control"] else "mode frequency")
    need_file = [ld["key"] for ld in loads if "col" in ld]
    if need_file and "load_file" not in vals:
        add("CFG-TRANS-004", Severity.ERROR, f"{need_file[0]} reads column {loads[0].get('col', 1)} of load_file, "
            "which is not given.", "load_file", hint="load_file ejector_force.txt   # columns t, F1, F2, ...")
    elif "load_file" in vals:
        p = Path(str(vals["load_file"]))
        p = p if p.is_absolute() else pc.base_dir / p
        if not p.is_file():
            add("CFG-TRANS-004", Severity.ERROR, f"{W.label('load_file')} not found: {p}.", "load_file")
        elif not need_file:
            add("CFG-TRANS-004", Severity.NOTICE, f"{W.label('load_file')} is given but no loadN uses it (shape=table col=K).",
                "load_file")
    rd = vals.get("response_dofs")
    if rd is not None:
        bad = [str(x) for x in (rd if isinstance(rd, list) else [rd]) if str(x).lower() not in MOTIONS]
        if bad:
            add("CFG-VALUE-001", Severity.ERROR, f"response_dofs: unknown component(s) {', '.join(bad)}; use "
                f"{', '.join(MOTIONS)}.", "response_dofs")
    rn = vals.get("response_nodes")
    if rn is not None and not all(_isnum(x) and float(x) == int(x)
                                  for x in (rn if isinstance(rn, list) else [rn])):
        add("CFG-VALUE-005", Severity.ERROR, "response_nodes needs structural node ids (integers).",
            "response_nodes")

    # stores
    stores = []
    if mode == "eject" or closed_loop:
        try:
            s = scalar_store(vals)
            if s is not None:
                stores.append(s)
        except ValueError as exc:
            key, _, msg = str(exc).partition(": ")
            add("CFG-TRANS-005", Severity.ERROR, f"{W.label(key)}: {msg}.", key,
                hint="remove the store_at line" if "store_node" in vals and "store_at" in vals else
                "store_inertia 4, 60, 60" if key == "store_inertia" else "store_node 11 / store_mass 250 / store_cg 0.1, 0, -0.3 / release_time 0.02")
        for k in _numbered(vals, "store"):
            try:
                stores.append(dict(store_spec(vals[k], k, vals), key=k))
            except ValueError as exc:
                add("CFG-TRANS-005", Severity.ERROR, f"{k}: {exc}.", k,
                    hint="e.g. store1 node=11 mass=250 cg=0.1,0,-0.3 inertia=4,60,60 t_release=0.02")
        if not closed_loop and not stores and not any(k in vals for k in ("store_mass", "store_node", "store_at")) \
                and not _numbered(vals, "store"):
            add("CFG-TRANS-006", Severity.ERROR, "There is no store to release: give the node or point it hangs on, and "
                "its mass.", "store_mass",
                hint="Fill in the store node, the store mass and the release time.   (config line: store_node 11 / "
                     "store_mass 250 / release_time 0.02)")
        nz = vals.get("nz")
        if _isnum(nz) and nz == 0:
            add("CFG-TRANS-006", Severity.NOTICE, "nz 0: no store weight is released (only the mass change and "
                "the ejector loads act).", "nz")
        rel = sorted(s["t_release"] for s in stores)
        if rel:
            for ld in loads:
                if ld["t0"] < rel[0] - 1e-12 and ld["shape"] != "table":
                    add("CFG-TRANS-007", Severity.NOTICE, f"{ld['key']} starts at t0 = {ld['t0']:g} s, before the "
                        f"first release ({rel[0]:g} s): an ejector force is internal to aircraft + store until "
                        "the store is released; here it loads the structure with the store still attached.",
                        ld["key"], hint=f"t0={rel[0]:g} for an ejector reaction")
    elif _numbered(vals, "store"):
        add("CFG-KEY-003", Severity.WARNING, "storeN is only used by transient/eject; it is ignored in mode "
            f"{mode}.", _numbered(vals, "store")[0], hint="mode eject")

    # time step / end time against the loads
    dt, t_end = vals.get("dt"), vals.get("t_end")
    for ld in loads:
        if _isnum(dt) and dt > 0 and ld["dur"] > 0:
            n = ld["dur"] / dt
            if ld["shape"] in CURVED and n < 20:
                add("CFG-TRANS-008", Severity.WARNING, f"dt {dt:g} s gives {n:.3g} steps over the {ld['shape']} "
                    f"pulse of {ld['key']} (duration {ld['dur']:g} s): the pulse is replaced by its chords between "
                    "the samples; use at least 20 steps.", "dt", hint=f"dt {ld['dur'] / 40:.3g}", strict=True)
            elif ld["shape"] not in CURVED and n < 2:
                add("CFG-TRANS-008", Severity.NOTICE, f"dt {dt:g} s is longer than half the duration of "
                    f"{ld['key']} ({ld['dur']:g} s): the load is still integrated exactly (extra steps at its "
                    "breakpoints) but the output samples hardly resolve it.", "dt")
        if _isnum(t_end) and ld["shape"] != "table" and ld["t0"] >= t_end:
            add("CFG-TRANS-009", Severity.WARNING, f"{ld['key']} starts at t0 = {ld['t0']:g} s, not before t_end "
                f"{t_end:g} s: it never acts.", "t_end", strict=True)
    if _isnum(t_end):
        for s in stores:
            if s["t_release"] >= t_end:
                add("CFG-TRANS-009", Severity.WARNING, f"{s['name']} is released at {s['t_release']:g} s, not "
                    f"before t_end {t_end:g} s: no release in this run.", "t_end", strict=True)
