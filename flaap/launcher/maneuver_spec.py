"""Rows ``commandN``: a time history of one control surface each (maneuver / command; with applied loads or a store
ejection in transient / force, eject and ase / force).

Several rows act at the same time; rows of the same control add up.  ``control`` + ``command_table`` is the one-row
form of the same input and may be combined with the rows.  Pure-python (no solver import), so that ``specs`` can check
the rows before the run.
"""
from __future__ import annotations

import re

from . import words_spec as W
from .ase_spec import PRESET_CONTROLS, control_names, effector_specs
from .diagnostics import Severity
from .transient_spec import CURVED, _isnum, load_spec

COMMAND_FORMAT = ("field=value ... [fields: control=NAME (control surface; ase: or force effector); "
                  "shape=step|pulse|half_sine|triangle|one_minus_cos|ramp|table; amp=A [deg, positive trailing edge "
                  "down; force effector: N or N m]; t0=start [s]; dur=duration [s]; "
                  "table: points=t1,deg1,t2,deg2,... (amp then scales the angles); name=label.  Rows of the same "
                  "control add up; the actuator, if given, acts on every command]")
MANEUVER_INDEXED = {"command": (re.compile(r"^command(\d+)$"), COMMAND_FORMAT)}
EXAMPLE = "command1 control=aileron shape=ramp amp=5 t0=0.2 dur=0.1"


def command_keys(vals: dict) -> list[str]:
    rx = MANEUVER_INDEXED["command"][0]
    return sorted((k for k in vals if rx.match(k)), key=lambda k: int(rx.match(k).group(1)))


def command_spec(value, key: str = "command") -> dict:
    """Checked fields of one ``commandN`` value; raises ValueError with an actionable message."""
    c = load_spec(value, key)
    if "control" not in c:
        raise ValueError("control=NAME (the control surface to move) is missing" if "motion" not in c else
                         "a command moves a control surface: control=NAME, not motion=")
    for f in ("phase", "col"):
        if f in c:
            raise ValueError(f"{f} is not used by a command" + ("; give the table as points=t1,deg1,..." if f == "col"
                                                               else "; use t0 for a delay"))
    return c


def command_specs(vals: dict) -> list[dict]:
    """Every command of a run: ``control`` + ``command_table`` first, then the rows in number order."""
    out = []
    ct = vals.get("command_table")
    if ct not in (None, "none"):
        ct = [float(x) for x in ct]
        out.append({"key": "command_table", "name": "command_table", "control": str(vals.get("control", "elevator")),
                    "shape": "table", "points": ct, "amp": 1.0, "t0": 0.0, "dur": 0.0})
    for k in command_keys(vals):
        try:
            out.append(dict(command_spec(vals[k], k), key=k))
        except ValueError as exc:
            raise ValueError(f"{k}: {exc}") from None
    return out


def _jumps(c: dict) -> bool:
    """The command changes by a jump (infinite rate of the control surface)."""
    if c["shape"] == "table":
        p = c["points"]
        return any(a == b for a, b in zip(p[0::2], p[2::2])) or (p[1] != 0.0 and p[0] + c["t0"] > 0.0)
    return c["shape"] in ("step", "pulse")


def command_rules(pc, vals: dict, rep) -> None:
    """The rows of maneuver / command (:func:`row_rules`)."""
    if vals.get("mode") == "command":
        row_rules(pc, vals, rep)


CONTROL_HINT = ("Add a control surface on the wing.   (config line: control1 aileron, wing, 0.75, 0.5, 0.8333 = name, surface, "
                "hinge, inner and outer span position as fractions)")
ACTUATOR_HINT = "actuator 394800, 12750, 188   # 10 Hz, damping 0.7, lag 0.01 s"


def transient_command_rules(pc, vals: dict, rep) -> None:
    """commandN of transient / force and eject: the rows, and CFG-TRANS-011 (no actuator, no air, hinge degree of freedom)."""
    keys = command_keys(vals)
    if not keys:
        if "actuator" in pc.values and vals.get("mode") != "frequency":
            rep.add("CFG-KEY-003", Severity.WARNING, "actuator is only used by commandN rows; there are none.",
                    field_name="actuator", location=pc.location("actuator"), hint=EXAMPLE)
        return

    def add(msg, key, hint, sev=Severity.ERROR, code="CFG-TRANS-011"):
        rep.add(code, sev, msg, field_name=key, location=pc.location(key), hint=hint)
    if vals.get("mode") == "frequency":
        add(f"{keys[0]} is only used by the modes force and eject; it is ignored in mode frequency.", keys[0],
            "load1 control=NAME amp=1   # a control rotation as harmonic excitation", Severity.WARNING, "CFG-KEY-003")
        return
    row_rules(pc, vals, rep, actuated=True)
    if not control_names(vals) and "aero_deck" not in pc.values and vals.get("structure") not in (*PRESET_CONTROLS, "nastran"):
        rep.add("CFG-REQ-002", Severity.ERROR, "A control command needs a control surface, and the case has none.",
                field_name="control1", location=pc.location(keys[0]), hint=CONTROL_HINT)
    if vals.get("actuator") in (None, "none"):
        add(f"{keys[0]} needs an actuator: next to applied loads a control surface moves through its actuator "
            f"({W.label('actuator')}).", "actuator", ACTUATOR_HINT)
    if vals.get("in_vacuo") is True:
        add(f"{keys[0]} moves a control surface, but in_vacuo true leaves the air out.", keys[0], "in_vacuo false")
    if vals.get("hinge_dof") is True:
        add(f"{keys[0]} and hinge_dof true exclude each other: the control surface is either moved by its actuator or "
            "free on its hinge spring.", "hinge_dof", "hinge_dof false, or model ase / mode force (command through the spring)")


def ase_command_rules(pc, vals: dict, rep) -> None:
    """commandN of ase / force; the command goes through the actuators of the control settings."""
    keys = command_keys(vals)
    if not keys:
        return
    if vals.get("mode") != "force":
        rep.add("CFG-KEY-003", Severity.WARNING, f"{keys[0]} is only used in mode force; it is ignored in mode "
                f"{vals.get('mode')}.", field_name=keys[0], location=pc.location(keys[0]), hint="mode force")
        return
    row_rules(pc, vals, rep, actuated=True, more=[e["name"] for e in effector_specs(vals, lambda *_a: None)])


def row_rules(pc, vals: dict, rep, actuated: bool = False, more=()) -> None:
    """CFG-MAN-001 row not readable, 002 unknown control, 003 jump without an actuator, 004 row that never acts or is
    coarser than the time step.  ``actuated``: every command goes through an actuator and the run splits its steps at
    the corners of the commands; ``more``: names a row may move besides the control surfaces."""

    def add(code, sev, msg, key, hint=None):
        rep.add(code, sev, msg, field_name=key, location=pc.location(key), hint=hint)

    names = None
    if "aero_deck" not in pc.values and vals.get("structure") not in PRESET_CONTROLS:
        names = control_names(vals)
        names = names + [m for m in more if m not in names] if names else None
    act = vals.get("actuator")
    dt, t_end = vals.get("dt", 0.005), vals.get("t_end")
    for k in command_keys(vals):
        try:
            c = command_spec(vals[k], k)
        except ValueError as exc:
            add("CFG-MAN-001", Severity.ERROR, f"{k}: {exc}.", k, EXAMPLE)
            continue
        if names is not None and c["control"] not in names:
            add("CFG-MAN-002", Severity.ERROR, f"{k}: there is no control surface {c['control']!r}; the case has "
                f"{', '.join(names)}.", k, f"control={names[0]}")
        if not actuated and act in (None, "none") and _jumps(c):
            add("CFG-MAN-003", Severity.WARNING, f"{k} jumps, and no actuator is given: the control surface moves within "
                "one time step, so the peaks of the loads at the jump depend on the time step.", k,
                f"shape=ramp with dur= the time the control needs, or the key actuator ({W.label('actuator')})")
        if _isnum(t_end) and c["shape"] != "table" and c["t0"] >= t_end:
            add("CFG-MAN-004", Severity.WARNING, f"{k} starts at t0 = {c['t0']:g} s, not before the end of the "
                f"simulation ({t_end:g} s): it never acts.", k, f"t_end {c['t0'] + max(c['dur'], 1.0) + 1:g}")
        elif _isnum(dt) and dt > 0 and c["dur"] > 0 and c["dur"] / dt < (20 if c["shape"] in CURVED else 2):
            add("CFG-MAN-004", Severity.WARNING, f"{k} lasts {c['dur']:g} s, only {c['dur'] / dt:.3g} time steps: the "
                "samples do not follow it.", "dt", f"dt {c['dur'] / 40:.3g}")
