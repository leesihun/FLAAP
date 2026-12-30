"""Parameter study: one or two settings of a case are varied and the case is run for every value.

The keys work with every route (they are part of ``COMMON_KEYS``)::

    study_key      mach                 # the setting that is varied
    study_values   0.5, 0.7, 0.8:0.95:4  # its values; a:b:n = n values from a to b
    study_key2     thickness            # optional second setting: every combination is run
    study_values2  0.003, 0.004
    study_outputs  flutter_pk.velocity  # optional: the results to compare (default: chosen for the analysis)

A setting is a config key, or one value inside a key: ``velocities:2`` (its 2nd value), ``surface1:tip_chord`` or
``surface1:9`` (a field of a row), ``rotor1:mass`` (a ``field=value`` field of a row).

This module reads the keys (:func:`read_settings`), makes the cases (:func:`apply`, :func:`combinations`) and checks
them before the run (:func:`resolve_study`, called by ``specs.resolve``).  The run is in
:mod:`flaap.launcher.study_routes`.
"""
from __future__ import annotations

import difflib
import itertools
import re
import time
from dataclasses import dataclass, replace

from . import words_spec as W
from .diagnostics import DiagnosticReport, Severity
from .parser import NAME_KEYS, PATH_KEYS, ParsedConfig, _scalar, format_value

MAX_RUNS = 200                 # runs of one study (all combinations)
CHECK_RUNS, CHECK_SECONDS = 25, 2.0        # cases checked before the run; the others are checked at their turn

STUDY_KEYS: dict[str, tuple[str, str]] = {
    "study_key": ("Setting that is varied: the case is run once for each of its values. A config key (mach), one value "
                  "of a list (velocities:2) or one field of a row (surface1:tip_chord).", "str"),
    "study_values": ("Values of the varied setting, separated by commas. a:b:n stands for n evenly spaced values from "
                     "a to b, for example 0.5:0.9:5.", "any"),
    "study_key2": ("Second setting to vary (optional). Every combination of the two is run.", "str"),
    "study_values2": ("Values of the second setting, written like the values of the first.", "any"),
    "study_outputs": ("Results to compare, as named in results.txt under summary (flutter_pk.velocity). Leave empty for "
                      "the main results of the analysis.", "any"),
}
# keys that say what is run or where it is written, not how: never varied
NOT_VARIED = ("model", "mode", "title", "output_dir", "plots", "animation", "verbose", "output_json", "export") + tuple(STUDY_KEYS)

W.FIELD_LABELS.update({
    "study_key": "Setting to vary", "study_values": "Values to run",
    "study_key2": "Second setting to vary", "study_values2": "Values of the second setting",
    "study_outputs": "Results to compare",
})
W.KEY_SYNTAX.update({
    "study_key": "study_key mach   # or velocities:2, surface1:tip_chord",
    "study_values": "study_values 0.5, 0.6, 0.7   # or 0.5:0.7:3",
    "study_key2": "study_key2 altitude", "study_values2": "study_values2 0, 5000",
    "study_outputs": "study_outputs flutter_pk.velocity, flutter_pk.freq_hz",
})
W.KEY_GROUP.update({k: "Parameter study" for k in STUDY_KEYS})

_STUDY_EXAMPLE = "study_key mach / study_values 0.5, 0.6, 0.7"

_NUM = r"[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?"
_RANGE_RE = re.compile(rf"^({_NUM}):({_NUM}):(\d+)$")
_KEY_RE = re.compile(r"^([a-z_][a-z0-9_]*)(?:[:.]([a-z0-9_]+))?$")
_RANGE_FIELDS = ("from", "to", "points")                   # velocities, alphas, gust_gradients
_RANGE_WORDS = {"from": "from", "to": "to", "points": "number of points"}
# fields of the rows that are written by position and are not in value_rules.ROW_SHAPES
_ROW_FIELDS = {"twist": ("surface", "root", "tip"), "airfoil": ("surface", "root", "tip"),
               "control": ("name", "surface", "hinge", "eta0", "eta1", "gain"),
               "control_link": ("name", "control", "gain"), "actuator": ("control", "order", "f_hz", "zeta", "tau")}
_ROW_WORDS = {("twist", "root"): "root twist", ("twist", "tip"): "tip twist", ("airfoil", "root"): "root mean line",
              ("airfoil", "tip"): "tip mean line", ("incidence", "degrees"): "incidence",
              ("surface", "name"): "name", ("twist_axis", "chord_fraction"): "chord fraction of the twist axis",
              ("actuator", "f_hz"): "actuator frequency", ("actuator", "zeta"): "actuator damping ratio",
              ("actuator", "tau"): "actuator time constant", ("actuator", "order"): "actuator order"}
_ROW_UNITS = {**{f: "m" for f in ("rlex", "rley", "rlez", "root_chord", "tlex", "tley", "tlez", "tip_chord", "x_nose",
                                  "y", "z", "length", "radius", "px", "py", "pz")}, "degrees": "deg", "f_hz": "Hz",
              "tau": "s"}
# fields of the rows written as field=value: plain name and unit
_FIELD_WORDS = {
    "amp": "amplitude", "dur": "duration", "t0": "start time", "t_release": "release time", "nz": "load factor nz",
    "ny": "lateral load factor ny", "nx": "load factor nx along the flight path", "mach": "Mach number", "beta": "sideslip angle", "gap": "half gap", "offset": "gap offset",
    "inner": "stiffness ratio in the gap", "k3": "cubic stiffness", "knom": "stiffness in the model",
    "scale": "typical amplitude", "friction": "friction limit", "kstick": "friction stiffness",
    "initial": "initial deflection", "kp": "proportional gain", "ki": "integral gain", "kd": "derivative gain",
    "tau": "time constant", "f": "frequency", "fz": "zero frequency", "fp": "pole frequency", "t": "delay",
    "zeta": "damping ratio", "zeta_num": "numerator damping ratio", "zeta_den": "denominator damping ratio",
    "blades": "number of blades", "root_cutout": "root cut-out", "cd0": "zero-lift drag coefficient",
    "cl_max": "largest lift coefficient", "n_radial": "radial stations", "n_azimuth": "azimuth stations",
    "rpm": "rotor speed", "collective": "collective pitch", "mount_damping": "mount damping ratio"}
_FIELD_UNITS = {
    "dur": "s", "t0": "s", "t_release": "s", "velocity": "m/s", "altitude": "m", "density": "kg/m^3", "beta": "deg",
    "f": "Hz", "fz": "Hz", "fp": "Hz", "t": "s", "tau": "s", "radius": "m", "chord": "m", "twist": "deg", "rpm": "rpm",
    "polar_inertia": "kg m^2", "diametral_inertia": "kg m^2", "thrust": "N", "torque": "N m", "collective": "deg",
    "sound_speed": "m/s", "nacelle_mass": "kg", "frequency": "Hz"}
_FIELD_IDS = frozenset({"node", "node2", "comp", "celas", "mode", "col"})          # they say where, not how much


# Lists written by position: the plain names of their places (they are also accepted after the colon, plate_root_le:x)
_XYZ, _INERTIA = ("x", "y", "z"), ("Ixx", "Iyy", "Izz", "Ixy", "Ixz", "Iyz")
_PARTS = {"plate_root_le": _XYZ, "plate_tip_le": _XYZ, "struct_translate": _XYZ, "test_translate": _XYZ,
          "rigid_body_ref": _XYZ, "store_cg": _XYZ, "store_at": _XYZ, "wing_pylon_cg": _XYZ, "store_inertia": _INERTIA,
          "wing_pylon_inertia": _INERTIA, "section_zeta": ("plunge", "pitch", "flap"), "actuator": ("a0", "a1", "a2"),
          "aic_correction_tsd_grid": ("chordwise points", "spanwise points", "normal points"),
          "clamp_range": ("from", "to"), "gust_weights": ("landing", "take-off", "zero fuel"),
          "zona7_fixed_cylinder": ("start x", "axis z", "radius", "length", "panels along", "panels around")}
# ... with one value per item
_ITEMS = {**{k: "sensor" for k in ("feedback_gains", "synthesis_q", "synthesis_measurement_noise")},
          **{k: "actuator" for k in ("synthesis_r", "synthesis_process_noise", "actuator_limit", "actuator_rate_limit")},
          **{k: "control surface" for k in ("control_mass", "hinge_inertia", "hinge_static_moment", "hinge_stiffness",
                                            "hinge_frequency", "hinge_damping")},
          "mode_damping": "mode", "modal_mass": "mode"}
# ... with the numbers after a word (elevator, -25, 20)
_AFTER_WORD = {"control_limits": ("minimum", "maximum"), "trim_constraints": ("minimum", "maximum"),
               "trim_load_weights": ("scale",),
               "trim_links": ("variable", "ratio")}
_SECTION_SIZES = {"biconvex": ("thickness ratio",), "wedge": ("thickness ratio", "crest position"),
                  "bevel": ("thickness ratio", "front bevel length", "aft bevel length")}
# Points of a sweep, rows of a table, numbers that only identify something: not offered (key:2 still works in a config)
_GRIDS = frozenset(W.KEY_EXAMPLE) | {
    "k_list", "qhh_k_list", "aic_correction_k_list", "mach_list", "mach_densities", "altitudes", "vn_altitudes",
    "damping_levels", "damping_table", "command_table", "response_table", "gust_psd_table", "rotor_twist_table",
    "rotor_lag_frequency_table", "elastica_polar", "elastica_alpha_cl", "sweep_pairs", "statespace_velocities",
    "tm_velocities", "scan_velocities", "nonlinear_scan", "map_scales", "rpm_range", "matched_alt_range",
    "turbulence_frequencies"}
_IDS = frozenset({"modes_select", "modes_omit", "test_modes_select", "map_modes", "response_nodes"})


@dataclass(frozen=True)
class Setting:
    """One varied setting: ``key`` (config key), ``index`` (0-based place in its list) or ``name`` (``field=value``
    field), ``values`` in the order of the study."""
    text: str                          # as written: mach, velocities:2, surface1:tip_chord
    key: str
    index: int | None
    name: str | None
    label: str
    unit: str
    values: tuple

    def show(self, v) -> str:
        """The value for a message or a legend: yes / no for a switch, a file by its name."""
        if isinstance(v, bool):
            return "yes" if v else "no"
        if self.key in PATH_KEYS and self.index is None and self.name is None:
            return short_paths(self.values).get(str(v), str(v))
        return format_value(v)

    def with_unit(self, v) -> str:
        return self.show(v) + (f" {self.unit}" if self.unit and _is_num(v) else "")

    @property
    def numeric(self) -> bool:
        return all(_is_num(v) for v in self.values)

    def record(self) -> dict:
        return {"key": self.text, "label": self.label, "unit": self.unit, "n_values": len(self.values)}


def _is_num(v) -> bool:
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def short_paths(paths) -> dict[str, str]:
    """``{path: name}``: the file name, with as many folders before it as it takes to tell the files apart."""
    parts = {str(p): [x for x in re.split(r"[\\/]+", str(p)) if x] for p in paths}
    for n in range(1, max(map(len, parts.values()), default=0) + 1):
        out = {p: "/".join(x[-n:]) for p, x in parts.items()}
        if len(set(out.values())) == len(out):
            break
    return out if parts else {}


def is_study(values: dict) -> bool:
    return any(k in values for k in STUDY_KEYS)


# ----------------------------------------------------------------- values
def _keeps_case(key: str) -> bool:
    return key in PATH_KEYS or key in NAME_KEYS


def _tokens(raw, key: str) -> list[str]:
    raw = str(raw).strip()
    if len(raw) > 1 and raw[0] == raw[-1] == '"' and raw.count('"') == 2:
        raw = raw[1:-1].strip()
        if key in PATH_KEYS:
            return [raw] if raw else []
    if "," in raw:                             # a comma inside "..." belongs to the value
        return [v for t in re.findall(r'(?:"[^"]*"|[^,"])+', raw) if (v := t.strip().strip('"').strip())]
    if key in PATH_KEYS:
        return [raw] if raw else []            # one path; blanks belong to it
    return raw.split()


def path_values(raw) -> list[str]:
    """The files of a ``study_values`` text whose setting is a path key."""
    return _tokens(raw, "structure_file")


def join_values(values) -> str:
    """The ``study_values`` text of some files or names: a value with a comma is quoted, a single one ends with a comma
    so that its blanks do not split it."""
    txt = [f'"{x}"' if "," in str(x) else str(x) for x in values]
    return ", ".join(txt) + ("," if len(txt) == 1 else "")


def parse_values(raw, key: str = "") -> list:
    """The values of a ``study_values`` text for the setting ``key``: numbers and words, ``a:b:n`` spread out, no value
    twice, order kept.  Raises ValueError (the sentence for the user)."""
    import numpy as np
    out = []
    for t in _tokens(raw, key):
        m = _RANGE_RE.match(t)
        if not m:
            new = [_scalar(t, _keeps_case(key))]
        else:
            a, b, n = float(m.group(1)), float(m.group(2)), int(m.group(3))
            if n < 1 or (n == 1 and a != b):
                raise ValueError(f"{t}: the last number is how many values to take from {m.group(1)} to {m.group(2)}; "
                                 "use 2 or more.")
            if n > MAX_RUNS:
                raise ValueError(f"{t} gives {n} values; a study has at most {MAX_RUNS} runs.")
            x = [float(f"{v:.12g}") for v in np.linspace(a, b, n)]
            whole = all(_is_int_text(g) for g in m.group(1, 2)) and all(v == int(v) for v in x)
            new = [int(v) for v in x] if whole else x
        for v in new:
            if not any(type(v) is type(w) and v == w or (_is_num(v) and _is_num(w) and v == w) for w in out):
                out.append(v)
    return out


def _is_int_text(t: str) -> bool:
    return re.fullmatch(r"[+-]?\d+", t) is not None


# ----------------------------------------------------------------- the setting
def _row_kind(key: str):
    from .specs import INDEXED_PATTERNS
    for kind, (rx, text) in INDEXED_PATTERNS.items():
        if rx.match(key):
            return kind, text
    return None, ""


def row_fields(key: str, row=None) -> tuple[str, ...]:
    """The names of the positional fields of an indexed row (surface1 -> name, rlex, ...); () when unknown."""
    from . import value_rules as VR
    kind, _ = _row_kind(key)
    if kind == "actuator" and row is not None and any(isinstance(t, str) for t in _as_list(row)[1:]):
        return ()                                                          # flap, tf, num=..., den=...
    if kind in _ROW_FIELDS:
        return _ROW_FIELDS[kind]
    return tuple(VR.ROW_SHAPES[kind][0]) if kind in VR.ROW_SHAPES else ()


# rows written as field=value
_BY_FIELD = frozenset({"applied_force", "effector", "flight_case", "nonlinear", "sensor", "element", "rotor", "wing_mode", "load",
                       "store", "actuator", "aero_derivative", "command"})


def _named_fields(key: str, row=()) -> list[str]:
    """The ``field=value`` names of a row such as ``rotor1``: those it has, then those of its syntax text."""
    _, text = _row_kind(key)
    has = [m.group(1) for m in (re.match(r"^([a-z_][a-z0-9_]*)=", str(t).lower()) for t in _as_list(row)) if m]
    return list(dict.fromkeys(has + [f for f in re.findall(r"\b([a-z_][a-z0-9_]*)=", text) if f != "field"]))


def _as_list(v) -> list:
    return list(v) if isinstance(v, (list, tuple)) else [v]


def _find_named(row, name: str):
    """Position of ``name=value`` in a row, or None."""
    return next((i for i, t in enumerate(_as_list(row)) if isinstance(t, str) and t.lower().startswith(name + "=")), None)


def _row_title(key: str, row) -> str:
    """'wing' for ``surface1 wing, ...`` / ``rotor1 name=prop``, else the plain name of the row ('Rotor 1')."""
    first = _as_list(row)[0] if row not in (None, []) else None
    if isinstance(first, str) and "=" not in first and _row_kind(key)[0] != "nonlinear":        # its first word is a type
        return first
    i = _find_named(row, "name") if row is not None else None
    return _as_list(row)[i].split("=", 1)[1] if i is not None else W.label(key)


def _field_unit(kind: str, field: str, row) -> str:
    """Unit of a ``field=value`` field; some depend on what the row acts on (rotation or translation)."""
    given = {m.group(1): m.group(2).lower() for m in (
        re.match(r"^([a-z_][a-z0-9_]*)=(.*)$", str(t)) for t in _as_list(row)) if m}
    if kind == "nonlinear":
        comp = given.get("comp", "")
        turns = "control" in given or comp in ("4", "5", "6")
        if not turns and comp not in ("1", "2", "3"):
            return ""                              # celas: the deck says which one it is
        if field in ("gap", "offset", "preload", "scale", "initial"):
            return "deg" if turns else "m"
        return {"k": ("N/m", "N m/rad"), "knom": ("N/m", "N m/rad"), "kstick": ("N/m", "N m/rad"),
                "k3": ("N/m^3", "N m/rad^3"), "friction": ("N", "N m")}.get(field, ("", ""))[turns]
    if field == "amp":
        return "N m" if "mdir" in given or given.get("dof", "").startswith("m") else "N"
    if field == "mass":
        return "" if kind == "wing_mode" else "kg"
    if field.endswith("_rate"):
        return "deg/s"
    if field.endswith("_accel"):
        return "deg/s^2"
    return _FIELD_UNITS.get(field, "")


def part_name(key: str, i: int, row) -> str:
    """The plain name of place ``i`` (0-based) of a list: x, sensor 2, or the word before the number (aileron);
    '' when it has none."""
    kind, _ = _row_kind(key)
    k, row = kind or key, _as_list(row)
    j = next((n for n in range(min(i, len(row)) - 1, -1, -1) if isinstance(row[n], str)), None)
    if j is not None:
        word, n = row[j], i - j - 1
        names = _SECTION_SIZES.get(word.lower()) if k == "thickness_section" else _AFTER_WORD.get(k)
        if names:
            own = names[n] if n < len(names) else ""
            return own if k == "thickness_section" or not own else f"{word} {own}"
        alone = i + 1 >= len(row) or isinstance(row[i + 1], str)
        return word if n == 0 and alone else f"{word} {n + 1}"
    if k == "measured_frequencies":                # mode number, Hz, mode number, Hz
        return f"mode {format_value(row[i - 1])}" if i % 2 else ""
    if k in W.KEY_EXAMPLE and i < 3:
        return _RANGE_WORDS[_RANGE_FIELDS[i]]
    if k in _PARTS and i < len(_PARTS[k]):
        return _PARTS[k][i]
    return f"{_ITEMS[k]} {i + 1}" if k in _ITEMS else ""


def _part_refs(key: str, row) -> list[str]:
    """What is written after the colon for every place of a list: its name when it has one of its own, else its number."""
    row = _as_list(row)
    ref = [_RANGE_FIELDS[i] if key in W.KEY_EXAMPLE and i < 3 else
           re.sub(r"[^a-z0-9]+", "_", part_name(key, i, row).lower()).strip("_") for i in range(len(row))]
    return [r if re.match(r"[a-z]", r) and ref.count(r) == 1 and not isinstance(row[i], str) else str(i + 1)
            for i, r in enumerate(ref)]


def field_label(key: str, field, row, desc: str = "") -> tuple[str, str]:
    """(plain name, unit) of a setting; ``field`` is None, a 0-based position or a ``field=value`` name."""
    from . import value_rules as VR
    if field is None:
        return W.label(key), W.unit_of(desc)
    kind, _ = _row_kind(key)
    if isinstance(field, str):
        word = {"nonlinear": "outer stiffness", "element": "gain"}.get(kind, "k") if field == "k" else _FIELD_WORDS.get(
            field, field.replace("_", " "))
        return f"{_row_title(key, row)}: {word}", _field_unit(kind, field, row)
    if kind:
        names = row_fields(key, row)
        if field < len(names):
            f = names[field]
            unit = "deg" if kind == "twist" and f in ("root", "tip") else _ROW_UNITS.get(f, "")
            word = _ROW_WORDS.get((kind, f)) or VR.ROW_WORDS.get(f, f.replace("_", " "))
            return f"{_row_title(key, row)}: {word}", unit
        return f"{_row_title(key, row)}: {part_name(key, field, row) or f'value {field + 1}'}", ""
    unit = "" if key in W.KEY_EXAMPLE and field == 2 else W.unit_of(desc)
    return f"{W.label(key)}: {part_name(key, field, row) or f'value {field + 1}'}", unit


def _find_setting(text: str, given: dict, vals: dict, spec):
    """(key, index, name, label, unit) of a ``study_key`` text; ValueError with the sentence for the user."""
    text = str(text).strip().lower()
    m = _KEY_RE.match(text)
    if not m:
        raise ValueError(f"{text!r} is not a setting. Write one config key, or key:field for one value of a list or row.")
    key, fld = m.groups()
    known = spec.known_keys
    kind, _ = _row_kind(key)
    if key in NOT_VARIED:
        raise ValueError(f"{W.label(key)} ({key}) cannot be varied in a study.")
    if key not in known and kind is None:
        near = difflib.get_close_matches(key, [k for k in known if k not in NOT_VARIED and _in_use(k, vals, spec.name)], n=1)
        raise ValueError(f"{key!r} is not a setting of this analysis." + (f" Did you mean {near[0]}?" if near else ""))
    if kind is not None and key not in given:
        raise ValueError(f"{W.label(key)} ({key}) is not in the case. Add that row first, then vary one of its values.")
    cur = given[key] if key in given else vals.get(key)
    desc, typ = known.get(key, ("", "any"))
    if fld is None:
        if kind is not None:
            names = row_fields(key, given[key]) or _named_fields(key, given[key])
            raise ValueError(f"{key} is a row of several values: say which one to vary, for example "
                             f"{key}:{_example_field(names)}." + (f" Fields: {', '.join(names)}." if names else ""))
        if typ == "vec" or (isinstance(cur, (list, tuple)) and len(cur) > 1):
            refs = _part_refs(key, cur if cur is not None else [0, 0, 0])
            raise ValueError(f"{W.label(key)} has {len(refs)} values: say which one to vary, for example "
                             f"{key}:{next((r for r in refs if not r.isdigit()), refs[0])}.")
        return (key, None, None) + field_label(key, None, None, desc)
    if kind is not None and not fld.isdigit():
        names = row_fields(key, cur)
        refs = _part_refs(key, cur) if kind not in _BY_FIELD else []
        if fld not in names and not fld.isdigit() and fld in refs:
            fld = str(refs.index(fld) + 1)
        elif names:
            if fld not in names:
                raise ValueError(f"{key} has no field {fld!r}. Fields: {', '.join(names)}.")
            fld = str(names.index(fld) + 1)
        else:
            named = _named_fields(key, cur)
            if fld not in named:
                raise ValueError(f"{key} has no field {fld!r}." + (f" Fields: {', '.join(named)}." if named else ""))
            row = _as_list(cur)
            i = _find_named(row, fld)
            if i is not None and i + 1 < len(row) and _is_num(row[i + 1]) and "," in str(_raw_after(row, i)):
                raise ValueError(f"{fld} of {key} holds several numbers; only a field with one value can be varied.")
            return (key, None, fld) + field_label(key, fld, cur, desc)
    if not fld.isdigit():
        refs = _part_refs(key, cur) if cur is not None else []
        if fld in refs:
            fld = str(refs.index(fld) + 1)
        elif cur is not None:
            named = [r for r in refs if not r.isdigit()]
            raise ValueError(f"{key} has no value {fld!r}. " + (
                f"Its values: {', '.join(named)}." if named else
                f"After the colon give the place of the value in the list, for example {key}:1."))
        else:
            fld = "1"
    i = int(fld) - 1
    if cur is None:
        raise ValueError(f"{W.label(key)} ({key}) has no value in the case. Set it first, then vary one of its values.")
    n = len(_as_list(cur))
    if not 0 <= i < n:
        raise ValueError(f"{key} has {n} value{'s' if n > 1 else ''}, so {text} does not exist.")
    if isinstance(cur, (list, tuple)) and any(isinstance(t, str) and "=" in t for t in cur):
        raise ValueError(f"{key} is written with field names: use one of them, for example {key}:"
                         f"{_example_field(_named_fields(key))}.")
    return (key, i if isinstance(cur, (list, tuple)) else None, None) + field_label(
        key, i if isinstance(cur, (list, tuple)) else None, cur, desc)


def _raw_after(row, i) -> str:
    """The numbers that follow ``name=...`` belong to it (at=1,2,3 is split at the commas)."""
    out = [str(row[i])]
    for t in row[i + 1:]:
        if not _is_num(t):
            break
        out.append(str(t))
    return ",".join(out)


def _example_field(names) -> str:
    skip = ("name", "surface", "node", "at", "control", "kind")
    return next((n for n in names if n not in skip), "2")


def read_settings(pc, vals: dict, spec, rep) -> list[Setting] | None:
    """The varied settings of a config; None when an error was added to ``rep``."""
    n0 = rep.count(Severity.ERROR)

    def add(key, msg, hint=None, line=None):
        rep.add("CFG-STUDY-001", Severity.ERROR, msg, field_name=key, location=pc.location(line or key),
                hint=hint or W.KEY_SYNTAX.get(key))

    given = {k: v for k, v in pc.values.items() if k not in STUDY_KEYS}
    out: list[Setting] = []
    for i, (kk, kv) in enumerate((("study_key", "study_values"), ("study_key2", "study_values2"))):
        if kk not in pc.values and kv not in pc.values:
            if i == 0:
                other = next(k for k in STUDY_KEYS if k in pc.values)
                add(other, f"{W.label(other)} belongs to a parameter study: also give the setting to vary (study_key) "
                    "and its values (study_values).", _STUDY_EXAMPLE)
                return None
            continue
        if kk not in pc.values:
            add(kv, f"{W.label(kv)} are given without a setting to vary ({kk}).", W.KEY_SYNTAX[kk] if i else _STUDY_EXAMPLE)
            continue
        try:
            found = _find_setting(pc.values[kk] if isinstance(pc.values[kk], str) else pc.raw_values.get(
                kk, format_value(pc.values[kk])), given, vals, spec)
        except ValueError as exc:
            add(kk, str(exc))
            continue
        if kv not in pc.values:
            add(kv, f"{found[3]} is to be varied, but its values are missing.", W.KEY_SYNTAX[kv], line=kk)
            continue
        raw = pc.raw_values.get(kv)
        try:
            v = parse_values(format_value(pc.values[kv]) if raw is None else raw, found[0])
        except ValueError as exc:
            add(kv, str(exc))
            continue
        if not v:
            add(kv, f"{W.label(kv)}: no value given.")
            continue
        key, idx, name, label, unit = found
        words = [x for x in v if not _is_num(x)]
        if words and (idx is not None and _is_num(_as_list(given.get(key, vals.get(key)))[idx]) or idx is None and
                      name is None and spec.known_keys.get(key, ("", ""))[1] in ("int", "float")):
            add(kv, f"{label} takes numbers; {', '.join(repr(format_value(x)) for x in words)} "
                f"{'is not a number' if len(words) == 1 else 'are not numbers'}.")
            continue
        out.append(Setting(str(pc.values[kk]).strip().lower(), key, idx, name, label,
                           unit if any(_is_num(x) for x in v) else "", tuple(v)))
    if len(out) == 2 and (out[0].key, out[0].index, out[0].name) == (out[1].key, out[1].index, out[1].name):
        add("study_key2", f"{out[1].label} is already the first setting of the study: choose another one.")
    n = 1
    for s in out:
        n *= len(s.values)
    if n > MAX_RUNS:
        add("study_values2" if len(out) == 2 else "study_values",
            f"The study has {n} runs; at most {MAX_RUNS} are possible. Use fewer values.")
    return out if rep.count(Severity.ERROR) == n0 else None


# ----------------------------------------------------------------- the cases
def combinations(settings) -> list[tuple]:
    """Every combination of the values, the first setting outermost."""
    return list(itertools.product(*(s.values for s in settings)))


def apply(given: dict, settings, combo, vals: dict | None = None) -> dict:
    """The given keys of one case of the study (``vals``: resolved values, for a list that is at its default)."""
    out = {k: v for k, v in given.items() if k not in STUDY_KEYS}
    for s, x in zip(settings, combo):
        if s.name is not None:
            row = _as_list(out[s.key])
            i = _find_named(row, s.name)
            tok = f"{s.name}={format_value(x)}"
            out[s.key] = row + [tok] if i is None else row[:i] + [tok] + row[i + 1:]
        elif s.index is None:
            out[s.key] = x
        else:
            row = _as_list(out[s.key] if s.key in out else (vals or {}).get(s.key))
            out[s.key] = row[:s.index] + [x] + row[s.index + 1:]
    return out


def without_study(pc) -> ParsedConfig:
    """The case itself, without the keys of the study."""
    out = case_config(pc.source_path, pc.locations, {k: v for k, v in pc.values.items() if k not in STUDY_KEYS})
    out.diagnostics.extend(pc.diagnostics.diagnostics)     # a line that could not be read stays an error
    return out


def case_config(pc_path, locations, values: dict) -> ParsedConfig:
    """A parsed config with these given values (what the parser would return for the case written to a file)."""
    return ParsedConfig(pc_path, dict(values), {k: format_value(v) for k, v in values.items()}, dict(locations))


def case_text(text: str, source, values: dict, title: str = "") -> str:
    """The config text of one run of a study: ``text`` (the case with its ``study_*`` lines) without the study and with
    ``values`` (``study_key`` text -> value) put in.  Every other line stays as it is written, except ``output_dir``
    (left out: the folder belongs to the study).  Raises ValueError when a setting is no longer in the case."""
    from .parser import parse_text
    from .specs import ROUTES, resolve
    pc = without_study(parse_text(text, source))
    vals, _ = resolve(pc)
    spec = ROUTES.get(vals.get("model"))
    if spec is None:
        raise ValueError("The case file has no known analysis (model).")
    settings, combo = [], []
    for k, v in values.items():
        key, idx, name, label, unit = _find_setting(k, pc.values, vals, spec)
        v = _scalar(v, _keeps_case(key)) if isinstance(v, str) else v
        settings.append(Setting(k, key, idx, name, label, unit, (v,)))
        combo.append(v)
    new = apply(pc.values, settings, combo, vals)
    if title:
        new["title"] = title
    changed = [k for k in dict.fromkeys([s.key for s in settings] + (["title"] if title else []))]
    drop, out = {*STUDY_KEYS, "output_dir"}, []
    for line in text.splitlines():
        body, hash_, comment = line.partition("#")
        w = body.replace("=", " ", 1).split(None, 1)
        key = w[0].lower() if w and not body.lstrip().startswith("%") else ""
        if key in drop:
            continue
        if key in changed:
            changed.remove(key)
            # the comment of a varied line spoke of the old value
            line = f"{w[0]:<15s}{format_value(new[key])}"
        out.append(line)
    out += [f"{k:<15s}{format_value(new[k])}" for k in changed]
    return "\n".join(out) + "\n"


def describe_combo(settings, combo) -> str:
    return ", ".join(f"{s.label} {s.with_unit(x)}" for s, x in zip(settings, combo))


def _who(settings, combos, idx) -> str:
    """The cases ``idx`` in words, by one setting alone when that is exact."""
    hit = {combos[i] for i in idx}
    checked = set(combos)
    for j, s in enumerate(settings):
        vals = [v for v in s.values if any(c[j] == v for c in hit)]
        if {c for c in checked if any(c[j] == v for v in vals)} == hit:
            txt = [s.with_unit(v) for v in vals]
            return f"{s.label} " + (", ".join(txt) if len(txt) <= 5 else ", ".join(txt[:4]) + f" and {len(txt) - 4} more")
    txt = [describe_combo(settings, c) for c in combos if c in hit]
    return "; ".join(txt[:3]) + (f" and {len(txt) - 3} more" if len(txt) > 3 else "")


def _check_order(settings, combos) -> list[int]:
    """The cases to check first: the ends of every setting, then the first row and column, then the others."""
    ends = [{s.values[0], s.values[-1]} for s in settings]
    first = [s.values[0] for s in settings]

    def rank(i):
        c = combos[i]
        if all(x in e for x, e in zip(c, ends)):
            return 0
        return 1 if any(x == f for x, f in zip(c, first)) or len(settings) == 1 else 2
    return sorted(range(len(combos)), key=lambda i: (rank(i), i))


# the value itself cannot be read (no such choice, no such file, not a whole number): a typing error, not a case to leave out
_WRONG = ("CFG-TYPE-001", "CFG-TYPE-002", "CFG-VALUE-001", "CFG-PATH-001")
_IGNORED = ("CFG-KEY-001", "CFG-KEY-002", "CFG-KEY-003", "CFG-CONFLICT-002")


def resolve_study(pc, report, resolve_one):
    """``specs.resolve`` of a config with study keys: the values of the base case (as Studio shows it) with
    ``vals["_study"]``, and one report for all cases.

    What is reported is what the cases of the study say: a finding of every case as it is; a finding of some cases once,
    at the values that cause it (CFG-STUDY-002 refused, CFG-STUDY-003 warning).  A case that is refused does not stop
    the others, so it is an error only when no case can run."""
    from .specs import ROUTES
    rep = report or DiagnosticReport()
    rep.extend(pc.diagnostics.diagnostics)
    given = {k: v for k, v in pc.values.items() if k not in STUDY_KEYS}
    raw = {k: pc.raw_values.get(k, format_value(pc.values[k])) for k in STUDY_KEYS if k in pc.values}
    vals, brep = resolve_one(case_config(pc.source_path, pc.locations, given))
    spec = ROUTES.get(vals.get("model")) if isinstance(vals.get("model"), str) else None
    settings = read_settings(pc, vals, spec, rep) if spec and vals.get("mode") in spec.modes else None
    if settings is None:                           # no study to check: the base case alone
        rep.extend(brep.diagnostics)
        vals.update({k: pc.values[k] for k in raw})
        return vals, rep
    missing = [s for s in settings if s.key not in given]
    combos = combinations(settings)
    if missing:                                    # the base case shows the first value of a setting that is not given
        base = apply(given, missing, tuple(s.values[0] for s in missing), vals)
        vals, _ = resolve_one(case_config(pc.source_path, pc.locations, base))
    loc = {s.key: pc.location("study_values2" if i else "study_values") for i, s in enumerate(settings)}
    fld = {s.key: "study_values2" if i else "study_values" for i, s in enumerate(settings)}
    found: dict[tuple, dict[int, object]] = {}
    refused, checked, t0 = set(), [], time.perf_counter()
    for i in _check_order(settings, combos)[:CHECK_RUNS]:
        if checked and time.perf_counter() - t0 > CHECK_SECONDS:
            break
        _, vrep = resolve_one(case_config(pc.source_path, {**pc.locations, **loc}, apply(given, settings, combos[i], vals)))
        checked.append(i)
        seen: dict[tuple, int] = {}
        for d in vrep.diagnostics:
            k = (d.code, d.field, d.severity)
            seen[k] = seen.get(k, 0) + 1
            found.setdefault(k + (seen[k],), {})[i] = d
            if d.severity is Severity.ERROR:
                refused.add(i)
    done = [combos[i] for i in checked]
    none_runs = len(refused) == len(checked)
    for (code, field, sev, _n), hits in found.items():
        d = hits[min(hits)]
        at = {"field": fld.get(field, field), "location": loc.get(field) or d.location}
        if field in fld and str(d.hint or "").startswith("Config syntax:"):      # the line to write is study_values
            d = replace(d, hint=f"Config syntax: {W.KEY_SYNTAX[fld[field]]}")
        if sev is Severity.ERROR and field in fld and code in _WRONG:
            typ = spec.known_keys.get(field, ("", ""))[1]
            for msg in dict.fromkeys(hits[i].message for i in sorted(hits)):
                rep.add("CFG-STUDY-001", sev, msg, field_name=fld[field], location=loc[field],
                        hint=f"{fld[field]} true, false" if typ == "bool" else None)
            continue
        if len(hits) == len(checked):
            if code in _IGNORED and field in fld and (code != "CFG-CONFLICT-002" or "ignored" in d.message):
                key = "study_key2" if fld[field].endswith("2") else "study_key"
                rep.add("CFG-STUDY-001", Severity.ERROR, f"{d.message} Every run of the study would give the same result.",
                        field_name=key, location=pc.location(key), hint="choose a setting that this analysis reads")
            elif sev is not Severity.NOTICE or field not in fld:
                rep.extend([replace(d, **at)])
            continue
        if sev is Severity.NOTICE:
            continue
        who, n = _who(settings, done, [checked.index(i) for i in hits]), len(hits)
        text = d.message
        for s in settings:                                                      # the label is already in ``who``
            text = text.removeprefix(f"{s.label}: ")
        head = f"With {who} ({n} of {len(checked)} runs): {text}"
        where = {"field_name": "study_values2" if len(settings) == 2 and _by_second(settings, done, hits, checked)
                 else "study_values"}
        where["location"] = pc.location(where["field_name"])
        if sev is Severity.ERROR:
            rep.add("CFG-STUDY-002", Severity.ERROR if none_runs else Severity.WARNING,
                    head + ("" if none_runs else f" {'This run is' if n == 1 else 'These runs are'} left out."),
                    hint=d.hint, **where)
        else:
            rep.add("CFG-STUDY-003", Severity.WARNING, head, hint=d.hint, promote_in_strict=d.promote_in_strict, **where)
    if len(checked) < len(combos):
        rep.add("CFG-STUDY-004", Severity.NOTICE, f"{len(checked)} of the {len(combos)} runs were checked now; the others "
                "are checked when they start.", field_name="study_values", location=pc.location("study_values"))
    vals.update({k: pc.values[k] for k in raw})
    outputs = [t for t in _tokens(raw.get("study_outputs", ""), "") if t.lower() not in ("auto", "default")]
    vals["_study"] = {"settings": settings, "given": given, "raw": raw, "outputs": outputs, "n_runs": len(combos),
                      "refused": sorted(refused), "resolved": {k: v for k, v in vals.items() if not k.startswith("_")}}
    return vals, rep


def _by_second(settings, done, hits, checked) -> bool:
    """Whether the second setting alone decides which cases are hit (the message then belongs to its values)."""
    hit = {done[checked.index(i)] for i in hits}
    v = {c[1] for c in hit}
    return {c for c in done if c[1] in v} == hit and len(v) < len({c[1] for c in done})


# ----------------------------------------------------------------- what can be varied (Studio)
def _in_use(key: str, vals: dict, model: str) -> bool:
    """Whether the choices of the case let the run read ``key`` (the rules by which Studio shows a field)."""
    return W.why_unused(key, vals, model) is None


def candidates(pc, vals: dict) -> list[dict]:
    """The settings of a case that can be varied: ``[{key, also, label, unit, group, set, now, words, path, offer}]``,
    first those that are in the config, then those at a default or not given.  ``also`` is the setting written with the
    place of the value (surface1:5), ``words`` lists the choices of a choice setting, ``path`` marks an input file.
    Without ``offer`` it is a point of a sweep or of a table: it can be varied, but a list of settings leaves it out."""
    from .specs import INDEXED_PATTERNS, ROUTES, key_is_read
    spec = ROUTES.get(vals.get("model"))
    if spec is None or vals.get("mode") not in spec.modes:
        return []
    known = spec.known_keys
    out = []

    def add(ref, label, unit, now, is_set, group, words=(), path=False, also="", offer=True):
        out.append({"key": ref, "also": also, "label": label, "unit": unit,
                    "now": None if now is None else format_value(now), "set": bool(is_set), "group": group,
                    "words": list(words), "path": path, "offer": offer})

    for key, v in pc.values.items():               # rows: every number of the row
        kind, _ = _row_kind(key)
        if kind is None or key in known:
            continue
        row, names = _as_list(v), row_fields(key, v)
        if names or kind == "thickness_section":
            refs = _part_refs(key, row)
            for i, x in enumerate(row[:len(names)] if kind == "body" else row):      # after a body's shape: a node id
                if _is_num(x) or (kind == "airfoil" and i > 0):
                    lab, unit = field_label(key, i, v)
                    add(f"{key}:{names[i] if i < len(names) else refs[i]}", lab, unit, x, True, W.label(key),
                        also=f"{key}:{i + 1}")
        else:
            for i, t in enumerate(row):
                m = re.match(r"^([a-z_][a-z0-9_]*)=(.+)$", t) if isinstance(t, str) else None
                if m and re.fullmatch(_NUM, m.group(2)) and not (i + 1 < len(row) and _is_num(row[i + 1])):
                    lab, unit = field_label(key, m.group(1), v)
                    add(f"{key}:{m.group(1)}", lab, unit, _scalar(m.group(2), False), True, W.label(key),
                        offer=m.group(1) not in _FIELD_IDS)
    for key, (desc, typ) in known.items():
        if key in NOT_VARIED or not key_is_read(spec, vals["mode"], key, vals) or any(
                rx.match(key) for rx, _ in INDEXED_PATTERNS.values()):
            continue
        given = key in pc.values
        if not given and not _in_use(key, vals, vals["model"]):
            continue
        v = pc.values[key] if given else vals.get(key, W.UNSET_CHOICE.get(key))
        if v is None and typ in ("int", "float"):  # a default that only the key's description states
            m = re.search(rf"\bdefault ({_NUM})[;)]", desc)
            v = _scalar(m.group(1), typ == "int") if m else None
        words = W.route_values(key, vals["model"]) if typ in ("str", "any") else ()
        if isinstance(v, (list, tuple)) and (len(v) > 1 or typ == "vec"):
            refs = _part_refs(key, v)
            for i, x in enumerate(v):
                if _is_num(x) and not (key == "measured_frequencies" and i % 2 == 0):
                    lab, unit = field_label(key, i, v, desc)
                    add(f"{key}:{refs[i]}", lab, unit, x, given, W.label(key), also=f"{key}:{i + 1}",
                        offer=key not in _GRIDS and key not in _IDS)
        elif typ in ("int", "float") or _is_num(v if not isinstance(v, (list, tuple)) else (v or [None])[0]):
            add(key, *field_label(key, None, None, desc), _as_list(v)[0] if v not in (None, []) else None, given, "")
        elif typ == "bool":
            add(key, W.label(key), "", v, given, "", ("true", "false"))
        elif words:
            add(key, W.label(key), "", v, given, "", words)
        elif given and typ == "path" and key not in ("aero_cache", "gaf_save", "mesh_save"):
            add(key, W.label(key), "", v, given, "", path=True)
    out.sort(key=lambda c: not c["set"])           # stable: the settings of the case first
    return out
