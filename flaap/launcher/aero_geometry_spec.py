"""Keys and preflight rules of the aero-geometry details a ZAERO / Nastran aero deck gives and a plain surfaceN /
bodyN row does not:

* ``chord_spacingN`` / ``span_spacingN``: the box division lines of a surfaceN (AEFACT LRCHD / LTCHD / LSPAN),
  with a different chordwise division at the tip;
* ``attachN``: surfaces that move rigidly with one structural grid (ZAERO ATTACH: store / missile fins);
* ``spline_axisN``: a beam spline along a given axis for one surface (ZAERO SPLINE2 with a CID: launcher rail);
* ``body_sectionsN``: the section table of bodyN (ZAERO BODY7 / SEGMESH; circular, elliptic or point sections,
  open ends), ``body_caps`` (flat end panels), ``body_gridsN`` (the structural grids of the body spline, ZAERO
  SPLINE2 on a body), ``body_carry`` (carry-through boxes of a wing whose root sits at the body side, ZAERO
  CAERO7 ATTCHR), ``body_thickness`` (lift of thick bodies above Mach 1), ``body_method`` (source panels or slender-body theory for the bodies), ``body_wake`` (wake tube
  behind a blunt base, ZAERO PBODY7 WAKE).

Hooked into :mod:`flaap.launcher.specs` (AERO_KEYS, INDEXED_PATTERNS, COMMON_VALIDATORS); the builder side is in
:mod:`flaap.launcher.builder` (``surface_spacings``, ``surface_attachments``, ``spline_axes``, ``body_panels``,
``body_grid_ids``, ``carry_through_surfaces``).
"""
from __future__ import annotations

import math
import re

from .diagnostics import Severity

GEOMETRY_KEYS: dict[str, tuple[str, str]] = {
    "body_method": ("aerodynamics of the bodies: zona6 (default: potential flow; below Mach 1 a closed 3-D "
                    "source-panel body, no net lift of a closed body; from Mach 1 up line doublets on the body axis, "
                    "linear supersonic theory) | slender (unsteady slender-body theory of Munk / "
                    "Bisplinghoff-Ashley-Halfman: the lift sits where the section area grows, so a pointed nose with a "
                    "cylinder behind it has C_N,alpha = 2 per base area and none on the cylinder; no Mach correction; "
                    "below Mach 1 the DLM wing boxes and the bodies do not interact, only the carry-through boxes of body_carry "
                    "put their load on the body)", "str"),
    "body_thickness": ("aero_method zona7 with bodies above Mach 1: off (default: linear theory of the body axis) | "
                       "shock_expansion (the lift of the thick body: second-order shock-expansion method of Syvertson and "
                       "Dennis, NACA TN 3527 / Report 1328; its difference to the linear lift is added to every body strip, "
                       "steady value times the cross flow of the moment. Matters most on a long cylinder behind a nose, "
                       "where linear theory gives too little lift. For Mach 3 and above: below, the method gives too much lift and linear "
                       "theory is closer to measurements (CFG-BODY-016). Round bodies only; the wing does not see it)", "str"),
    "body_caps": ("bodies: flat end panels of a blunt body end: auto (default: the built-in shapes and "
                  "profile tables closed, circle / ellipse / points section tables open as a ZAERO SEGMESH body) | "
                  "yes | no", "str"),
    "body_wake": ("wake behind the blunt rear end of a source-panel body (aero_method zona6, Mach below 1): none "
                  "(default: the base is closed by body_caps or left open; potential flow then turns around its edge and takes "
                  "most of the lift away) | tube (the flow separates at the base edge: a tube of the base section, 5 base "
                  "diameters long, carries the cross flow of the base downstream; a pointed nose with a cylinder then "
                  "has C_N,alpha close to 2 per base area; the rear cap is left out, the base pressure itself "
                  "(drag) is not predicted; ZAERO PBODY7 WAKE)", "str"),
    "body_carry_load": ("body_method slender: the load of the carry-through boxes of body_carry goes onto the body "
                        "strip they lie in (true, default: the lift the wing carries over to the body) or is dropped "
                        "(false: only the circulation of the exposed wing continues through the body)", "bool"),
    "body_carry": ("aero_method zona6 (Mach below 1; from Mach 1 up the panels around the body do this): auto adds, for every surfaceN whose root lies at the side of a bodyN "
                   "(CFG-BODY-007), a carry-through surface inside the body from the root straight in to the body "
                   "axis (same chord and chordwise boxes, wing root strip width; ZAERO CAERO7 ATTCHR) | none "
                   "(default: the surfaces as given)", "str"),
}
GEOMETRY_INDEXED = {
    "chord_spacing": (re.compile(r"^chord_spacing(\d+)$"),
                      "surface, d0 [, d1, ..., dn] [, tip, d0, ..., dn] (chordwise box division lines of that surfaceN "
                      "as fractions 0 ... 1 (percent when the last is 100) or one word linear | cosine | sine; "
                      "nchord + 1 values; after 'tip' a different division at the tip, joined to the root one by "
                      "straight lines)"),
    "span_spacing": (re.compile(r"^span_spacing(\d+)$"),
                     "surface, d0 [, d1, ..., dn] (spanwise box division lines, nspan + 1 fractions 0 ... 1 or "
                     "linear | cosine | sine)"),
    "attach": (re.compile(r"^attach(\d+)$"),
               "grid, surface [, surface ...] (these surfaces move rigidly with that structural grid, no spline: "
               "ZAERO ATTACH; none instead of a grid = these surfaces are at rest, such as a fixed root fairing; "
               "names may use * and ?)"),
    "spline_axis": (re.compile(r"^spline_axis(\d+)$"),
                    "surface, ax, ay, az (beam spline of that surface along this axis - 1 0 0 for a chordwise "
                    "launcher rail - needs mode shapes with rotations)"),
    "body_sections": (re.compile(r"^body_sections(\d+)$"),
                      "kind, value [, ...] (section table of bodyN, or a file holding it: profile x r ... | circle "
                      "x r ... | ellipse x dy dz ry rz ... | points n x y1..yn z1..zn ...; x from the nose of bodyN, "
                      "offsets from its axis y, z; with body_method slender, zona7 and sonic the force follows the "
                      "apparent mass of the polygon of the points - 24 points or more for a round contour)"),
    "body_grids": (re.compile(r"^body_grids(\d+)$"),
                   "grid [, grid ...] (structural grids of the body spline of bodyN instead of the nodes inside "
                   "it; one grid = rigid attach; 'a, thru, b' ranges; none = the body is at rest)"),
    "body_flow": (re.compile(r"^body_flow(\d+)$"),
                  "inlet=<mass-flow ratio 0 to 1> [, area=<capture area>] [, x=<inlet>] [, exit=<exhaust>] "
                  "[, base_cp=<Cp>] [, base_area=<area>] (air that flows through bodyN, positions from its nose: its "
                  "lateral momentum loads the body, 2 x ratio x area x incidence at the inlet in steady flow; defaults: "
                  "section at the inlet, x 0, rear end. base_cp: pressure on the blunt base, a drag in a trim with "
                  "surge)"),
}
CHOICES = {"body_thickness": ("off", "shock_expansion"), "body_caps": ("auto", "yes", "no"), "body_wake": ("none", "tube"), "body_carry": ("none", "auto"), "body_method": ("zona6", "slender")}


def _f(x) -> bool:
    try:
        return math.isfinite(float(x))
    except (TypeError, ValueError):
        return False


def _rows(vals, kind):
    rx = GEOMETRY_INDEXED[kind][0]
    return sorted((k for k in vals if isinstance(k, str) and rx.match(k)), key=lambda k: int(rx.match(k).group(1)))


def _lst(v):
    return v if isinstance(v, list) else [v]


def geometry_rules(pc, vals, rep):
    """CFG-GEOM-00x: the rows of this module refer to existing surfaces / bodies and parse; CFG-BODY-009 / 010:
    body tables and grids."""
    from . import words_spec as W
    for key, ok in CHOICES.items():
        if key in vals and str(vals[key]).strip().lower() not in ok:
            rep.add("CFG-VALUE-001", Severity.ERROR, W.choice_message(key, vals[key], ok), field_name=key,
                    location=pc.location(key), hint=f"{key} {ok[0]}")
    if str(vals.get("body_method", "zona6")).strip().lower() == "slender" and vals.get("tsd_increment") \
            and vals.get("tsd_interaction"):
        rep.add("CFG-BODY-011", Severity.ERROR, "body_method slender has no body source-panel matrix, so the "
                "two-way TSD pressure feedback (tsd_interaction) with the body panels is not available.",
                field_name="body_method", location=pc.location("body_method"),
                hint="body_method zona6   # or tsd_interaction false")
    if str(vals.get("body_thickness", "off")).strip().lower() == "shock_expansion":
        machs = [x for x in [vals.get("mach"), *_lst(vals.get("mach_list"))] if x is not None and _f(x)]
        bodies = any(isinstance(k, str) and re.fullmatch(r"body\d+", k) for k in vals) or "aero_deck" in vals \
            or vals.get("body_auto")
        why = ("there is no body in this case" if not bodies else
               "the method needs a supersonic flow, and no Mach number of this case is above 1"
               if machs and not any(float(x) > 1.0 for x in machs) else "")
        if why:
            rep.add("CFG-BODY-015", Severity.WARNING, f"{W.label('body_thickness')}: {why}; the setting is not read.",
                    field_name="body_thickness", location=pc.location("body_thickness"), hint="body_thickness off",
                    promote_in_strict=True)
        low = [float(x) for x in machs if 1.0 < float(x) < 3.0]           # body_shock_expansion.MACH_CHECKED
        if low and not why:
            rep.add("CFG-BODY-016", Severity.WARNING, f"{W.label('body_thickness')}: at Mach {min(low):g} the "
                    "shock-expansion method gives too much lift. For bodies measured between Mach 1.5 and 2.4 its lift slope "
                    "is 29 % too high on average, that of linear theory 5 %. The method agrees with measurements from "
                    "Mach 3 to 6.3.", field_name="body_thickness", location=pc.location("body_thickness"),
                    hint="body_thickness off   # below Mach 3")
    if str(vals.get("body_wake", "none")).strip().lower() == "tube":
        machs = [x for x in [vals.get("mach"), *_lst(vals.get("mach_list"))] if x is not None and _f(x)]
        why = ("slender-body theory already takes the flow as separated at the base; body_wake is not read"
               if str(vals.get("body_method", "zona6")).strip().lower() == "slender" else
               "from Mach 1 up a blunt base does not act upstream; body_wake is not read there"
               if machs and all(float(x) >= 1.0 for x in machs) else "")
        if why:
            rep.add("CFG-BODY-013", Severity.WARNING, f"{W.label('body_wake')}: {why}.", field_name="body_wake",
                    location=pc.location("body_wake"), hint="body_wake none", promote_in_strict=True)
    surf = {}
    for k in vals:
        if isinstance(k, str) and re.fullmatch(r"surface\d+", k):
            s = _lst(vals[k])
            if len(s) >= 11 and _f(s[9]) and _f(s[10]):
                surf[str(s[0])] = (int(float(s[9])), int(float(s[10])))
    names = list(surf)

    def known(pat):
        from fnmatch import fnmatchcase
        p = str(pat)
        return any(n == p or (any(c in p for c in "*?[") and fnmatchcase(n, p)) for n in names)

    for kind in ("chord_spacing", "span_spacing"):
        for k in _rows(vals, kind):
            f = _lst(vals[k])
            loc = pc.location(k)
            if str(f[0]) not in surf:
                rep.add("CFG-GEOM-001", Severity.ERROR, f"{k}: there is no surface named {f[0]}.", field_name=k,
                        location=loc, hint=f"{k} <surface name>, 0, 0.5, 1")
                continue
            nc, ns = surf[str(f[0])]
            parts = [f[1:]]
            low = [str(x).lower() for x in f[1:]]
            if kind == "chord_spacing" and "tip" in low:
                i = low.index("tip")
                parts = [f[1:1 + i], f[2 + i:]]
            n = nc if kind == "chord_spacing" else ns
            for part in parts:
                if len(part) == 1 and str(part[0]).lower() in ("linear", "cosine", "sine"):
                    continue
                if not all(_f(x) for x in part):
                    rep.add("CFG-GEOM-002", Severity.ERROR, f"{k}: give linear | cosine | sine or the division "
                            "fractions 0 ... 1.", field_name=k, location=loc, hint=GEOMETRY_INDEXED[kind][1])
                    break
                a = [float(x) for x in part]
                if a and abs(a[-1] - 100.0) < 1e-6:
                    a = [x / 100.0 for x in a]
                if len(a) != n + 1:
                    rep.add("CFG-GEOM-002", Severity.ERROR, f"{k}: {len(a)} division values for the {n} "
                            f"{'chordwise' if kind == 'chord_spacing' else 'spanwise'} boxes of {f[0]}; give {n + 1}.",
                            field_name=k, location=loc, hint=GEOMETRY_INDEXED[kind][1])
                    break
                if abs(a[0]) > 1e-6 or abs(a[-1] - 1.0) > 1e-6 or any(b <= c for c, b in zip(a, a[1:])):
                    rep.add("CFG-GEOM-002", Severity.ERROR, f"{k}: the division values must increase from 0 to 1.",
                            field_name=k, location=loc, hint=GEOMETRY_INDEXED[kind][1])
                    break
    attached = {}
    for k in _rows(vals, "attach"):
        f = _lst(vals[k])
        loc = pc.location(k)
        t = str(f[0]).strip().lower()
        if t not in ("nearest", "auto", "none") and not (_f(t) and float(t).is_integer()):
            rep.add("CFG-VALUE-005", Severity.ERROR, f"{k}: the first value is the structural grid id, nearest, or none for a "
                    "surface at rest.",
                    field_name=k, location=loc, hint=f"{k} 30007, fin1, fin2")
        for p in f[1:]:
            if names and not known(p):
                rep.add("CFG-GEOM-001", Severity.ERROR, f"{k}: there is no surface named {p}.", field_name=k,
                        location=loc, hint=f"{k} {f[0]}, <surface name>")
            attached[str(p)] = k
    for k in _rows(vals, "spline_axis"):
        f = _lst(vals[k])
        loc = pc.location(k)
        if names and not known(f[0]):
            rep.add("CFG-GEOM-001", Severity.ERROR, f"{k}: there is no surface named {f[0]}.", field_name=k,
                    location=loc, hint=f"{k} <surface name>, 1, 0, 0")
        if len(f) < 4 or not all(_f(x) for x in f[1:4]) or not any(float(x) != 0 for x in f[1:4]):
            rep.add("CFG-VALUE-005", Severity.ERROR, f"{k}: give the surface name and a nonzero axis x, y, z.",
                    field_name=k, location=loc, hint=f"{k} rail, 1, 0, 0")
        if str(f[0]) in attached:
            rep.add("CFG-GEOM-003", Severity.WARNING, f"{k}: surface {f[0]} is attached rigidly by "
                    f"{attached[str(f[0])]}; its spline axis is not used.", field_name=k, location=loc)
    bodies = {k[4:]: k for k in vals if isinstance(k, str) and re.fullmatch(r"body\d+", k)}
    for kind in ("body_sections", "body_grids", "body_flow"):
        for k in _rows(vals, kind):
            n = GEOMETRY_INDEXED[kind][0].match(k).group(1)
            loc = pc.location(k)
            if n not in bodies:
                rep.add("CFG-BODY-009", Severity.ERROR, f"{k}: there is no body{n} row.", field_name=k, location=loc,
                        hint=f"body{n} store, 0, 0, 0, 1.0, 0.1")
                continue
            if kind == "body_flow":
                from ..aero.inlet_flow import EXAMPLE, parse_flow
                from .measured_spec import path_equation
                try:
                    fl = parse_flow(vals[k])
                except ValueError as exc:
                    rep.add("CFG-BODY-014", Severity.ERROR, f"{k}: {exc}.", field_name=k, location=loc,
                            hint=f"{k} {EXAMPLE}")
                    continue
                if fl.base_cp is not None and not path_equation(vals):
                    rep.add("CFG-BODY-014", Severity.NOTICE, f"{k}: base_cp is not used here. The base pressure is a drag; it "
                            "enters a trim with the force equation along the flight path.", field_name=k, location=loc,
                            hint="model trim, mode static, with surge in rigid_body_axes")
            elif kind == "body_sections":
                from .builder import body_section_table
                try:
                    sk, T = body_section_table(vals[k], pc.base_dir)
                except (ValueError, OSError) as exc:
                    rep.add("CFG-BODY-009", Severity.ERROR, f"{k}: {exc}.", field_name=k, location=loc,
                            hint=GEOMETRY_INDEXED[kind][1])
                    continue
                b = _lst(vals[bodies[n]])
                if len(b) >= 6 and _f(b[4]) and _f(b[5]) and float(b[4]) > 0:
                    L, R = float(b[4]), float(b[5])
                    xs = float(T[-1, 0])
                    rmax = (float(T[:, 1].max()) if sk in ("profile", "circle") else
                            float(T[:, 3:5].max()) if sk == "ellipse" else None)
                    if abs(xs - L) > 0.02 * L or (rmax is not None and abs(rmax - R) > 0.1 * max(R, 1e-12)):
                        rep.add("CFG-BODY-010", Severity.NOTICE,
                                f"{k}: the table runs to x = {xs:g} with largest radius "
                                f"{'?' if rmax is None else f'{rmax:g}'}; body{n} gives length {L:g}, radius {R:g} "
                                "(used for the checks, the nodes inside the body and the attach point; the panels "
                                "follow the table).", field_name=k, location=loc,
                                hint=f"body{n}: length = last x of the table, radius = largest section radius")
            else:
                toks = [str(t).strip().lower() for t in _lst(vals[k])]
                if toks != ["none"] and (not toks or not all(_f(t) or t == "thru" for t in toks)):
                    rep.add("CFG-VALUE-005", Severity.ERROR, f"{k}: give structural grid ids (and 'a, thru, b'), or none for a body at rest.",
                            field_name=k, location=loc, hint=f"{k} 1001, thru, 1010")
                b = _lst(vals[bodies[n]])
                if len(b) > 7:
                    rep.add("CFG-BODY-009", Severity.ERROR, f"{k}: body{n} already attaches to grid {b[7]}; give "
                            "either the attach field of the body row or body_grids.", field_name=k, location=loc)
