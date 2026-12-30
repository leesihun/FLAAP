"""Text in a numeric field, and signs / minimum counts that are known nonsense, refused at the field.

``specs.resolve`` types the plain keys (float, int, bool).  The keys the routes read as a list of numbers,
the fields inside indexed rows (``surfaceN``, ``stationN``, ...) and the vectors had no check, so
``hinge_frequency abc`` passed the preflight and the run stopped on a conversion error.  This module is the one
place that knows the shape of those values:

* :data:`LIST_SHAPES` - key -> shape of its list (numbers, whole numbers, name / number pairs ...);
* :data:`ROW_SHAPES` - the positional fields of the indexed rows that are numbers;
* :data:`LIST_RANGES` - sign rules of the list elements (negative stiffness, mass, ...);
* :func:`check` - called by ``specs.resolve`` after the plain type checks and before the route validators.

A field that already has an error of its own (an earlier rule named it) is not reported twice.  Messages name
the setting by ``words_spec.label(key)``; the config syntax example goes into the hint.
"""
from __future__ import annotations

import math
import re

from . import words_spec as W
from .diagnostics import Severity


def _shape(text: str):
    """'n*' -> ((), ('n',)); '(s n)*' -> ((), ('s', 'n')); 's n' -> (('s', 'n'), ()); 'n n n' -> head only."""
    text = text.strip()
    if text.endswith("*"):
        body = text[:-1].strip().strip("()")
        return (), tuple(body.split())
    return tuple(text.split()), ()


# kinds: n number, i whole number, s any text
_NUMS = ("hinge_frequency hinge_stiffness hinge_damping hinge_inertia hinge_static_moment control_mass k_list "
         "qhh_k_list aic_correction_k_list mach_list mach_densities altitudes damping_levels feedback_gains "
         "mode_damping section_zeta statespace_velocities scan_velocities tm_velocities rpm_range map_scales "
         "matched_alt_range vn_altitudes gust_weights store_at store_cg store_inertia actuator actuator_limit actuator_rate_limit").split()
_INTS = "map_modes modes_omit modes_select response_nodes aic_correction_tsd_grid".split()
LIST_SHAPES: dict[str, tuple] = {
    **{k: _shape("n*") for k in _NUMS},
    **{k: _shape("i*") for k in _INTS},
    **{k: _shape("(n n)*") for k in ("command_table", "response_table", "damping_table", "sweep_pairs")},
    **{k: _shape("(s n)*") for k in ("deflections", "trim_fixed", "trim_load_weights", "trim_weights",
                                     "group_thickness")},
    "control_limits": _shape("(s n n)*"),
    "trim_constraints": _shape("(s n n)*"),
    "trim_links": _shape("(s s n)*"),
    "struct_rotate": _shape("(s n)*"),
    "nonlinear_scan": _shape("n n n"),
}
_WHAT = {"n": "a number", "i": "a whole number"}
_EXAMPLE = {"n*": "1.0, 2.0", "i*": "1, 2", "(n n)*": "0, 0, 1, 5", "(s n)*": "aileron, 5", "(s n n)*": "elevator, -25, 20",
            "n n n": "0, 1.2, 13"}
_FORM = {"n*": "numbers separated by commas", "i*": "whole numbers separated by commas",
         "(n n)*": "pairs of numbers", "(s n)*": "a name and a number, repeated",
         "(s n n)*": "a name and two numbers, repeated", "n n n": "three numbers (first, last, count)"}


def _shape_name(shape) -> str:
    head, cyc = shape
    if cyc:
        return "(" + " ".join(cyc) + ")*" if len(cyc) > 1 else cyc[0] + "*"
    return " ".join(head)


# positional fields of the indexed rows that are numbers: kind -> (field names, kinds)
ROW_SHAPES = {
    "surface": ("name rlex rley rlez root_chord tlex tley tlez tip_chord nchord nspan".split(), "snnnnnnnnii"),
    "control": ("name surface hinge eta0 eta1".split(), "ssnnn"),         # gain / antisym: _indexed_rules
    "station": ("name px py pz ax ay az".split(), "snnnnnn"),
    "body": ("name x_nose y z length radius".split(), "snnnnn"),
    "incidence": ("surface degrees".split(), "sn"),
    "twist_axis": ("surface kind chord_fraction".split(), "ssn"),
}
# plain names of the row fields (the column headings of the form are the same words)
ROW_WORDS = {"rlex": "root leading edge x", "rley": "root leading edge y", "rlez": "root leading edge z",
             "root_chord": "root chord", "tlex": "tip leading edge x", "tley": "tip leading edge y",
             "tlez": "tip leading edge z", "tip_chord": "tip chord", "nchord": "number of chordwise panels",
             "nspan": "number of spanwise panels", "hinge": "hinge position", "eta0": "inboard span fraction",
             "eta1": "outboard span fraction", "gain": "gain", "px": "x", "py": "y", "pz": "z",
             "ax": "axis x", "ay": "axis y", "az": "axis z", "x_nose": "nose x", "y": "y", "z": "z",
             "length": "length", "radius": "radius", "degrees": "angle", "chord_fraction": "chord fraction"}

# keys that name things, each of them once: key -> values of one entry (the first one is the name)
NAME_LISTS = {"rigid_body_axes": 1, "hinge_dof": 1, "trim_free": 1, "deflections": 2, "trim_fixed": 2, "control_limits": 3}
# pairs that start with a time
TIME_TABLES = ("command_table", "response_table")

# sign rules of list elements: key -> (test, what, first index, step)
LIST_RANGES = {
    **{k: ((lambda x: x >= 0), "0 or larger", 0, 1) for k in (
        "hinge_frequency", "hinge_stiffness", "hinge_damping", "hinge_inertia", "control_mass", "k_list",
        "qhh_k_list", "mach_list", "section_zeta")},
    **{k: ((lambda x: x > 0), "larger than 0", 0, 1) for k in (
        "mach_densities", "statespace_velocities", "scan_velocities", "tm_velocities", "gust_weights")},
    **{k: ((lambda x: x >= 1), "1 or larger", 0, 1) for k in (
        "map_modes", "response_nodes")},          # modes_select / modes_omit: flutter_spec (CFG-VALUE-005)
    "aic_correction_tsd_grid": ((lambda x: x >= 2), "2 or larger", 0, 1),
    "sweep_pairs": ((lambda x: x > 0), "larger than 0", 0, 2),
    "group_thickness": ((lambda x: x > 0), "larger than 0", 1, 2),       # name, thickness, name, thickness, ...
}
# zero is meaningful for these only in some combination: say what a negative value is
_RANGE_WORDS = {"hinge_inertia": "an inertia", "control_mass": "a mass", "hinge_stiffness": "a stiffness",
                "hinge_frequency": "a frequency", "hinge_damping": "a damping ratio"}


def _tokens(x):
    """Flat list of the elements of a value: text elements are split on blanks, numbers are kept."""
    out = []
    for e in (x if isinstance(x, (list, tuple)) else [x]):
        if isinstance(e, str):
            for t in e.replace(",", " ").split():
                try:
                    out.append(float(t) if re.fullmatch(r"[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?", t) else t)
                except ValueError:
                    out.append(t)
        else:
            out.append(e)
    return out


def _is_num(t) -> bool:
    return isinstance(t, (int, float)) and not isinstance(t, bool) and math.isfinite(t)


def _is_int(t) -> bool:
    return _is_num(t) and float(t) == int(t)


def _kind_ok(kind: str, t) -> bool:
    return {"n": _is_num, "i": _is_int}.get(kind, lambda _t: True)(t)


def _show(t) -> str:
    return f"{t:g}" if _is_num(t) else str(t)


def _field_errors(rep, key) -> bool:
    return any(d.field == key and d.severity is Severity.ERROR for d in rep.diagnostics)


def _finite_rules(pc, known, rep):
    """A number too large for the computer (1e400), inf and nan are no values of any key."""
    for key, v in pc.values.items():
        if _field_errors(rep, key):
            continue
        xs = v if isinstance(v, (list, tuple)) else [v]
        i = next((i for i, t in enumerate(xs) if isinstance(t, float) and not math.isfinite(t)), None)
        if i is None:
            continue
        where = f"value {i + 1}" if len(xs) > 1 else "the value"
        rep.add("CFG-TYPE-002", Severity.ERROR,
                f"{W.label(key)}: {where} is '{xs[i]}', which is not a finite number.", field_name=key,
                location=pc.location(key), hint=W.type_hint(key, known[key][1]) if key in known else None)


def _list_rules(pc, known, rep):
    for key, (head, cyc) in ((k, v) for k, v in LIST_SHAPES.items() if k in known and k in pc.values):
        x = pc.values[key]
        if x is None or _field_errors(rep, key):
            continue
        toks = _tokens(x)
        if key == "nonlinear_scan" and [str(t).lower() for t in toks] == ["none"]:
            continue
        if isinstance(x, str) and x.strip().lower() in ("", "none") and key not in ("nonlinear_scan",):
            continue
        shape = _shape_name((head, cyc))
        for i, t in enumerate(toks):
            kind = head[i] if i < len(head) else (cyc[(i - len(head)) % len(cyc)] if cyc else "s")
            if _kind_ok(kind, t):
                continue
            what = _WHAT.get(kind, "text")
            rep.add("CFG-TYPE-002", Severity.ERROR,
                    f"{W.label(key)} takes {_FORM.get(shape, 'numbers')}; value {i + 1} is '{_show(t)}', which is not "
                    f"{what}.", field_name=key, location=pc.location(key),
                    hint=W.KEY_SYNTAX.get(key) or W.syntax_hint(f"{key} {_EXAMPLE.get(shape, '1.0, 2.0')}"))
            break
        else:
            n = len(x) if isinstance(x, (list, tuple)) else 1
            if len(cyc) > 1 and (len(toks) - len(head)) % len(cyc) and (n - len(head)) % len(cyc):
                rep.add("CFG-TYPE-002", Severity.ERROR,
                        f"{W.label(key)} takes {_FORM.get(shape, 'groups of values')}; there {'is' if n == 1 else 'are'} "
                        f"{n} value{'' if n == 1 else 's'}, so the last group is not complete.", field_name=key,
                        location=pc.location(key),
                        hint=W.KEY_SYNTAX.get(key) or W.syntax_hint(f"{key} {_EXAMPLE.get(shape, '1.0, 2.0')}"))
                continue
            _list_range(pc, key, toks, rep)


def _list_range(pc, key, toks, rep):
    r = LIST_RANGES.get(key)
    if r is None:
        return
    ok, what, first, step = r
    for i in range(first, len(toks), step):
        t = toks[i]
        if _is_num(t) and not ok(t):
            noun = _RANGE_WORDS.get(key)
            sentence = (f"{W.label(key)} {_show(t)} is out of range: {noun} must be {what}." if noun else
                        f"{W.label(key)} value {i + 1} ({_show(t)}) is out of range: it must be {what}.")
            rep.add("CFG-RANGE-012", Severity.ERROR, sentence, field_name=key, location=pc.location(key),
                    hint=W.syntax_hint(f"{key} <value>   # {what}"))
            return


def _entry_rules(pc, known, rep):
    """Lists that name the same thing twice, and tables whose time goes back."""
    for key, step in NAME_LISTS.items():
        if key not in known or key not in pc.values or _field_errors(rep, key):
            continue
        names = [str(t).strip().lower() for t in _tokens(pc.values[key])[::step]]
        twice = next((n for i, n in enumerate(names) if n in names[:i]), None)
        if twice is not None:
            rep.add("CFG-VALUE-009", Severity.ERROR, f"{W.label(key)}: {twice} is given twice.", field_name=key,
                    location=pc.location(key), hint="Give each name once.")
    for key in TIME_TABLES:
        if key not in known or key not in pc.values or _field_errors(rep, key):
            continue
        t = [x for x in _tokens(pc.values[key])[::2] if _is_num(x)]
        i = next((i for i, (a, b) in enumerate(zip(t, t[1:])) if b < a), None)
        if i is not None:
            rep.add("CFG-VALUE-009", Severity.ERROR, f"{W.label(key)}: the times must not go back ({t[i + 1]:g} s comes "
                    f"after {t[i]:g} s).", field_name=key, location=pc.location(key),
                    hint=W.KEY_SYNTAX.get(key) or W.syntax_hint(f"{key} 0, 0, 0.5, 1, 1, 0"))


def _row_rules(pc, known, rep):
    from .specs import INDEXED_PATTERNS
    for key, val in pc.values.items():
        for kind, (rx, _fmt) in INDEXED_PATTERNS.items():
            if not rx.match(key):
                continue
            if _field_errors(rep, key) or not isinstance(val, list):
                break
            if kind == "twist":
                _twist(pc, key, val, rep)
            elif kind in ROW_SHAPES:
                names, kinds = ROW_SHAPES[kind]
                for i, t in enumerate(val[:len(kinds)]):
                    if _kind_ok(kinds[i], t):
                        continue
                    fld = ROW_WORDS.get(names[i], names[i])
                    rep.add("CFG-TYPE-002", Severity.ERROR,
                            f"{W.row_label(key)}: the {fld} (value {i + 1}) must be {_WHAT[kinds[i]]}, got "
                            f"'{_show(t)}'.", field_name=key, location=pc.location(key),
                            hint=W.syntax_hint(f"{key} {INDEXED_PATTERNS[kind][1].split('(')[0].strip()}"))
                    break
                else:
                    if kind == "station" and any(_is_num(t) for t in val[7:]):
                        rep.add("CFG-TYPE-002", Severity.ERROR,
                                f"{W.row_label(key)}: a station has six numbers (point x, y, z and direction x, y, z), "
                                f"then surface names; there are {sum(map(_is_num, val[1:]))} numbers.", field_name=key,
                                location=pc.location(key),
                                hint=W.syntax_hint(f"{key} {INDEXED_PATTERNS[kind][1].split('(')[0].strip()}"))
            break


def _twist(pc, key, val, rep):
    """twistN: surface, then numbers or eta:deg pairs."""
    for i, t in enumerate(val[1:], start=2):
        parts = str(t).split(":") if isinstance(t, str) else [t]
        if len(parts) > 2 or not all(_is_num(_try_float(p)) for p in parts):
            rep.add("CFG-TYPE-002", Severity.ERROR,
                    f"{W.row_label(key)}: value {i} must be an angle in degrees or a span fraction and angle "
                    f"written 0.5:2.0, got '{_show(t)}'.", field_name=key, location=pc.location(key),
                    hint=W.syntax_hint(f"{key} wing, 2.0, -1.0"))
            return


def _try_float(p):
    if isinstance(p, (int, float)) and not isinstance(p, bool):
        return p
    try:
        return float(str(p))
    except ValueError:
        return None


def _vec_rules(pc, known, rep):
    for key, (_d, typ) in known.items():
        if typ != "vec" or key not in pc.values or _field_errors(rep, key):
            continue
        v = pc.values[key]
        if isinstance(v, list):
            bad = next(((i, t) for i, t in enumerate(v) if not _is_num(t)), None)
            if bad:
                rep.add("CFG-TYPE-002", Severity.ERROR,
                        f"{W.label(key)} takes numbers separated by commas; value {bad[0] + 1} is "
                        f"'{_show(bad[1])}', which is not a number.", field_name=key, location=pc.location(key),
                        hint=W.type_hint(key, "vec"))


def _misc_rules(pc, known, rep):
    if "zona7_control" in known and "zona7_control" in pc.values:
        x = pc.values["zona7_control"]
        if not (isinstance(x, str) and x.strip().lower() == "auto") and not _is_num(x):
            rep.add("CFG-TYPE-002", Severity.ERROR,
                    f"{W.label('zona7_control')} is 'auto' or a chord fraction between 0 and 1; got '{_show(x)}'.",
                    field_name="zona7_control", location=pc.location("zona7_control"),
                    hint=W.syntax_hint("zona7_control auto   # or 0.95"))


def _hinge_inertia_rule(pc, known, rep):
    """A hinged control needs a positive mass or inertia (box_hinge_moments refuses an all-zero inertia)."""
    h = pc.values.get("hinge_dof")
    if h in (None, "none", "", []) or "hinge_dof" not in known:
        return
    if any(_field_errors(rep, k) for k in ("control_mass", "hinge_inertia", "hinge_dof")):
        return
    names = h if isinstance(h, list) else [h]
    if [str(n).lower() for n in names] == ["all"]:
        return                                      # the number of controls is known only after the build

    def vals(key):
        if key not in pc.values:
            return None
        t = _tokens(pc.values[key])
        return t if t and all(_is_num(y) for y in t) else None
    m, inertia = vals("control_mass"), vals("hinge_inertia")
    if m is None and inertia is None:
        return                                      # CFG-HINGE-002 already says one of them is needed
    for i in range(len(names)):
        pick = lambda lst: None if lst is None else (lst[0] if len(lst) == 1 else (lst[i] if i < len(lst) else None))  # noqa: E731
        # box_hinge_moments: an explicit hinge_inertia replaces the one that follows from the mass
        eff = pick(inertia) if inertia is not None else pick(m)
        if (eff or 0.0) > 0:
            continue
        rep.add("CFG-RANGE-013", Severity.ERROR,
                f"The control surface {names[i]} has no inertia about its hinge: it needs a {W.label('control_mass').lower()} "
                f"or a {W.label('hinge_inertia').lower()} larger than 0 (an explicit inertia replaces the one from the mass).",
                field_name="control_mass", location=pc.location("control_mass" if m is not None else "hinge_inertia"),
                hint=W.syntax_hint("control_mass 3.7   # kg, one value per hinged control surface, in the order of the list"))
        return


def check(pc, known, rep) -> None:
    """The numeric-field rules (see the module docstring); ``known`` is the key catalogue of the route."""
    _finite_rules(pc, known, rep)
    _list_rules(pc, known, rep)
    _entry_rules(pc, known, rep)
    _row_rules(pc, known, rep)
    _vec_rules(pc, known, rep)
    _misc_rules(pc, known, rep)
    _hinge_inertia_rule(pc, known, rep)
