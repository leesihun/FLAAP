"""``trim_other_half``: an asymmetric flight condition of a symmetric aircraft from two half-model trims.

A steady flight condition with sideslip, roll or yaw rate splits exactly (linear aerodynamics and structure) into a
symmetric part (incidence, load factor, pitch rate, elevator) and an antisymmetric part (sideslip, roll and yaw rate,
aileron, rudder).  Each part is one half-model trim; the key names the config file of the other one.  With ``S`` and
``A`` the loads of the modelled right half in the two runs::

    right side = S + A          left side = S - A

The left values are in the mirrored sense, i.e. as if the left wing were the right one (bending up is positive on both
sides).  A half model gives half of the load of a surface in the symmetry plane (a centreline fin): ``whole = 2 (S + A)``;
its air load is all in A (side force, rolling and yawing moment), its weight and inertia along x and z all in S.
This is the superposition ZAERO uses for its asymmetric trim (XZSYM = YES).

Written to ``trim_sides.txt``: the trim variables of both parts, the control angles, hinge moments and station loads of
the two sides, and the spanwise loads.  With ``loads_output`` or ``element_stress`` also ``nodal_loads_sides.txt`` (net
force and moment at every grid of the right and of the left side, in the axes of the aircraft), and with
``element_stress`` ``element_stress_right.txt`` / ``element_stress_left.txt``.  A von Mises stress is not linear in the
load: the displacements of the two static solutions are added and subtracted, ``u_S + u_A`` and ``u_S - u_A``, and the
stresses recovered from those.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from ..errors import InputError
from ..io.results_txt import write_result
from .trim_halves_spec import KEY, OTHER


def _fail(msg: str, hint: str | None = None):
    raise InputError(msg, field_name=KEY, hint=hint)


def _other_run(out, path: Path, v: dict, folder: str = "other_half", what: str = "other half of the flight condition",
               fail=_fail, drop=(KEY,), force=None):
    """The trim of the other config, in ``cases/<folder>/``: its ``TrimResult`` with the notes of trim_general.
    ``drop``: keys of that file to leave out; ``force``: values to run it with."""
    _fail = fail
    from .parser import parse_config
    from .runner import Output
    from .specs import _resolve_one
    from .trim_routes import trim_general
    pc = parse_config(path)
    for k in drop:                                     # the two files may name each other
        pc.values.pop(k, None)
    w, rep = _resolve_one(pc)
    if rep.has_errors():
        d = next(d for d in rep.diagnostics if d.severity.name == "ERROR")
        _fail(f"{path.name} has an error: {d.message}")
    if (w.get("model"), w.get("mode")) != ("trim", "static"):
        _fail(f"{path.name} is not a static trim (model {w.get('model')}, mode {w.get('mode')}).")
    for k in ("loads_output", "element_stress"):
        if v.get(k) and not w.get(k):
            w[k] = v[k]                                # net loads / stresses of this run: the other half needs them too
    w.update(force or {})
    where = f"cases/{folder}/"
    folder = out.dir / "cases" / folder
    folder.mkdir(parents=True, exist_ok=True)
    out.log(f"{what}: {path.name} -> {where}")
    sub, tr, err = Output(folder, verbose=False), None, None
    try:
        from .atmosphere_spec import air_of
        with air_of(w, pc.base_dir):
            tr = trim_general(sub, w, pc.base_dir)
    except (ValueError, np.linalg.LinAlgError) as exc:
        err = str(exc).removeprefix("trim/static: ")
        sub.log(f"ERROR: {err}")
    write_result(folder / "results.txt", "results", {
        "title": w.get("title", path.stem), "model": "trim", "mode": "static", "status": "ok" if err is None else "error",
        "error": err, "summary": sub.summary, "artifacts": sub.artifacts}, what)
    sub.finish("finished" if err is None else "failed")
    sub.close()
    if err is not None:
        _fail(f"{path.name} could not be trimmed: {err}")
    return tr


def _check_pair(a, b, name: str):
    """The two runs must be halves of one flight condition."""
    if a.half["symmetry"] not in OTHER:
        _fail("Two trims are combined only for half models: this case has symmetry none, which already holds both sides.")
    if b.half["symmetry"] != OTHER[a.half["symmetry"]]:
        _fail(f"{name} is a {b.half['symmetry']} model; the other half of a {a.half['symmetry']} trim must be "
              f"{OTHER[a.half['symmetry']]}.")
    for k, what, unit in (("velocity", "speed", " m/s"), ("density", "density", " kg/m^3"), ("mach", "Mach number", ""),
                          ("S", "reference area", " m^2"), ("span", "reference span", " m")):
        x, y = float(a.half[k]), float(b.half[k])
        if abs(x - y) > 1e-4 * max(abs(x), abs(y)):
            _fail(f"The two trims are not one flight condition: {what} {x:g}{unit} here, {y:g}{unit} in {name}.")


def _in_plane(mesh, boxes) -> bool:
    """All of these boxes lie in the plane y = 0."""
    y = np.abs(np.asarray(mesh.corners, float)[boxes][:, :, 1])
    size = float(np.ptp(np.asarray(mesh.corners, float).reshape(-1, 3), axis=0).max()) or 1.0
    return y.size > 0 and float(y.max()) <= 1e-9 * size


def _controls_in_plane(case) -> set:
    from .trim_ext import HINGE, hinge_operators
    ops = hinge_operators(case)
    return {lab[:-len(HINGE)] for lab, op in ops.items() if _in_plane(case.mesh, np.nonzero(op)[0])}


def _stations_in_plane(case, stations) -> set:
    """Stations whose free body holds aero boxes of the symmetry plane only (the root of a centreline fin)."""
    c = np.asarray(case.mesh.corners, float).mean(axis=1)
    out = set()
    for s in stations:
        on = s.outboard(c)
        if s.box_mask is not None:
            on = on & np.asarray(s.box_mask, bool)
        if s.surfaces:
            ok = [i for i, sf in enumerate(case.mesh.surfaces) if any((sf.name or "").startswith(p) for p in s.surfaces)]
            on = on & np.isin(np.asarray(case.mesh.surface_id), ok)
        if on.any() and _in_plane(case.mesh, np.nonzero(on)[0]):
            out.add(s.name)
    return out


def _net_loads(tr) -> dict:
    """``{station.component: value}`` of the net (aero + inertia) loads by force summation, empty without them."""
    d = getattr(tr, "net", None) or {}
    return {f"{r['station']}.{c}": float(r[c]) for r in d.get("stations", []) if r["part"] == "net" and r["method"] == "fsm"
            for c in ("Fx", "Fy", "Fz", "Mx", "My", "Mz")}


def side_rows(sym: dict, anti: dict, plane=()) -> tuple[list, list]:
    """``(two-sided rows, centreline rows)`` of ``{name: value}`` dictionaries of the two runs; ``plane`` names the
    quantities of a surface in the symmetry plane.  A quantity only one run has is zero in the other."""
    both, centre = [], []
    for n in list(sym) + [k for k in anti if k not in sym]:
        s, a = float(sym.get(n, 0.0)), float(anti.get(n, 0.0))
        if n in plane:
            centre.append((n, s, a))
        else:
            both.append({"name": n, "right": s + a, "left": s - a, "symmetric": s, "antisymmetric": a})
    return both, centre


def combine_halves(out, v: dict, base, tr) -> dict:
    """Run the other config and write ``trim_sides.txt``; ``tr`` is the result of this run."""
    p = Path(str(v[KEY])).expanduser()
    p = p if p.is_absolute() else Path(base) / p
    if not p.is_file():
        _fail(f"The config of the other half does not exist: {p}.")
    ot = _other_run(out, p, v)
    _check_pair(tr, ot, p.name)
    s, a = (tr, ot) if tr.half["symmetry"] == "symmetric" else (ot, tr)
    num = lambda x: float(f"{float(x):.7g}")                                  # noqa: E731

    variables, controls = [], []
    for part, t in (("symmetric", s), ("antisymmetric", a)):
        for n, x in t.half["user"].items():
            if n in t.half["controls"] or (n in t.half["rigid"] and not x):
                continue
            variables.append({"name": n, "value": num(x), "unit": t.half["units"].get(n, "deg"), "from": part})
    plane = _controls_in_plane(a.half["case"]) | _controls_in_plane(s.half["case"])
    # deflections: a centreline control turns by the antisymmetric angle; hinge moments: both halves of it, 2 A (no S)
    ds, da = ({c: t.half["user"][c] for c in t.half["controls"]} for t in (s, a))
    two, one = side_rows(ds, da, plane)
    hs, ha = s.hinge_moments, a.hinge_moments
    htwo, hone = side_rows(hs, ha, plane)
    hinge = {r["name"]: r for r in htwo}
    for r in two:
        h = hinge.get(r["name"], {})
        controls.append({"control": r["name"], "right_deg": num(r["right"]), "left_deg": num(r["left"]),
                         "right_hinge": num(h.get("right", 0.0)), "left_hinge": num(h.get("left", 0.0))})
    centre_h = {n: 2.0 * x for n, _, x in hone}
    centre = [{"control": n, "deg": num(x), "hinge": num(centre_h.get(n, 0.0))} for n, _, x in one]

    # station loads: net (aero + inertia) when both runs have them, else the loads of the trims themselves
    ns, na = _net_loads(s), _net_loads(a)
    net = bool(ns and na)
    ls_, la = (ns, na) if net else (dict(s.loads), dict(a.loads))
    st_plane = _stations_in_plane(a.half["case"], a.stations) | _stations_in_plane(s.half["case"], s.stations)
    names = [n for n in ls_ if n in la and (ls_[n] or la[n])]                # Fy, Mz of a flat wing are exactly 0
    left_out = sorted({n.rsplit(".", 1)[0] for n in list(ls_) + list(la) if n not in ls_ or n not in la})
    pl = {n for n in names if n.rsplit(".", 1)[0] in st_plane}
    ltwo, lone = side_rows({n: ls_[n] for n in names}, {n: la[n] for n in names}, pl)
    unit = lambda n: "N" if n.rsplit(".", 1)[-1].startswith("F") else "N m"   # noqa: E731
    loads = [{"load": r["name"], "unit": unit(r["name"]), **{k: num(r[k]) for k in ("right", "left", "symmetric",
                                                                                    "antisymmetric")}} for r in ltwo]
    fin = [{"load": n, "unit": unit(n), "whole": num(2.0 * (x + y))} for n, x, y in lone]
    if left_out:
        out.log(f"  station(s) {', '.join(left_out)} are not in both trims: no side loads for them")
    fe = all(t.half["fe"] for t in (s, a))
    data = {"symmetric_run": "this run" if s is tr else "cases/other_half", "antisymmetric_run":
            "this run" if a is tr else "cases/other_half",
            "sense_note": "left values as on the mirrored (right) side: bending up is positive and a deflection has the "
                          "same sense on both sides; a centreline surface is given as a whole (2 x the half model)",
            "loads_part": "aero + inertia" if net or fe else "aerodynamic part only",
            "span_part": "aero + inertia" if fe else "aerodynamic part only",
            "variables": variables}
    for k, r in (("controls", controls), ("centre_controls", centre), ("loads", loads), ("centre_loads", fin),
                 ("span", _span(s, a, num))):
        if r:
            data[k] = r
    out.data("trim_sides", data, "trim_sides", "Right and left side of the asymmetric flight condition")
    out.summary["trim_sides"] = {"file": "trim_sides.txt", "other_run": "cases/other_half",
                                 "other_config": p.name, "other_residual": num(ot.residual)}
    _log(out, data)
    _nodal_sides(out, s, a, num)
    _stress_sides(out, s, a, v)
    return data


MIRROR = np.array([1.0, -1.0, 1.0, -1.0, 1.0, -1.0])           # force and moment vector seen in the plane y = 0


def _same_grids(s, a, key: str) -> bool:
    """Both runs kept ``key`` and stand on the same finite element grids."""
    if getattr(s, key, None) is None or getattr(a, key, None) is None:
        return False
    x, y = (np.asarray(t.nodal[0].nodes, float) for t in (s, a))
    return x.shape == y.shape and np.allclose(x, y, rtol=0.0, atol=1e-6 * max(float(np.ptp(x, axis=0).max()), 1e-30))


def nodal_sides(FS, FA, plane):
    """``(right, left)`` (Nn,6) net nodal loads of the two sides in the axes of the aircraft; a grid of the symmetry plane
    (``plane``) carries the load of both halves, the same in both arrays."""
    R, L = FS + FA, (FS - FA) * MIRROR
    both = np.asarray(plane, bool)[:, None]
    return np.where(both, R + L, R), np.where(both, R + L, L)


def _nodal_sides(out, s, a, num):
    if not _same_grids(s, a, "nodal"):
        if getattr(s, "nodal", None) is not None and getattr(a, "nodal", None) is not None:
            out.log("  the two trims do not have the same grids: no nodal loads of the two sides")
        return
    nm = s.nodal[0]
    X = np.asarray(nm.nodes, float)
    plane = np.abs(X[:, 1]) <= 1e-9 * max(float(np.ptp(X, axis=0).max()), 1e-30)
    R, L = nodal_sides(np.asarray(s.nodal[1], float), np.asarray(a.nodal[1], float), plane)
    ids = [int(i) for i in nm.node_ids]
    comp = ("Fx", "Fy", "Fz", "Mx", "My", "Mz")
    rows = [{"grid": ids[i], "side": side, "x": num(X[i, 0]), "y": num(sg * X[i, 1]) + 0.0, "z": num(X[i, 2]),
             **{c: num(F[i, j]) + 0.0 for j, c in enumerate(comp)}}
            for side, sg, F, on in (("right", 1.0, R, ~plane), ("left", -1.0, L, ~plane), ("centre", 0.0, R, plane))
            for i in np.nonzero(on)[0] if np.any(F[i])]
    out.data("nodal_loads_sides", {
        "loads_part": "net: air loads, inertia and applied forces",
        "axes_note": "x downstream, y to the right, z up, for both sides (the left side is not mirrored here): N, N m",
        "grid_note": "a row of the left side has the id of the grid that it is the mirror image of; centre: grids in the "
                     "symmetry plane, the load of both halves of the aircraft",
        "nodes": rows}, "nodal_loads_sides", "Net nodal loads of the right and the left side")
    out.summary["trim_sides"]["nodal_file"] = "nodal_loads_sides.txt"


def _stress_sides(out, s, a, v):
    if v.get("element_stress") and all(t.half["case"].extra.get("mode_stress") is not None for t in (s, a)):
        return _modal_stress_sides(out, s, a, v)
    if not _same_grids(s, a, "fe_solution"):
        if v.get("element_stress"):
            out.log("  no element stresses of the two sides: both half models need them on the same grids")
        return
    from ..stress import write_element_stress
    (us, i_s), (ua, i_a) = s.fe_solution, a.fe_solution
    worst = max((i_s, i_a), key=lambda i: i["unbalanced"])
    case, nm = s.half["case"], s.nodal[0]
    for side, u in (("right", us + ua), ("left", us - ua)):
        write_element_stress(out, case, nm, None, f"{side} side", v, solved=(u, worst), name=f"element_stress_{side}",
                             note="elements of the right side" if side == "right" else
                             "the left side seen in the mirror: element ids, axes and x y z are those of the right-hand "
                             "element; an element in the symmetry plane has the same stresses in both files")


def _modal_stress_sides(out, s, a, v):
    """The two sides from the stresses of imported modes (of one file, or a file of the symmetric and one of the
    antisymmetric modes)."""
    from ..stress_history import joined_tables, steady
    es, ea = (getattr(t, "fe_solution", (None,))[0] for t in (s, a))
    if es is None or ea is None:
        out.log("  no element stresses of the two sides: both half models need element_stress")
        return
    tables = joined_tables(*(t.half["case"].extra["mode_stress"].tables for t in (s, a)))
    if not tables:
        out.log("  no element stresses of the two sides: the mode stresses of the halves have no element in common")
        return
    for side, e in (("right", np.r_[es, ea]), ("left", np.r_[es, -np.asarray(ea)])):
        steady(out, s.half["case"], v, None, f"{side} side", name=f"element_stress_{side}", file_eta=e, tables=tables,
               note=None if side == "right" else "the left side seen in the mirror: element ids and axes are those of the "
                                                 "right-hand element")


def _span(s, a, num) -> list:
    """Spanwise loads of the two sides at the automatic span cuts (rows by y), when both runs cut at the same y."""
    from . import response as R
    if s.span is None or a.span is None:
        return []
    ys, ya = (np.array([st.point[1] for st in t.span[0]], float) for t in (s, a))
    if ys.shape != ya.shape or not np.allclose(ys, ya, rtol=1e-6, atol=1e-9):
        return []
    rows = [{"y": num(y)} for y in ys]
    for c in ("Fz", "Mx", "My"):
        x, z = ([float(t.span[2][list(t.span[1]).index(lab)]) for lab in R.span_labels(t.span[0], "")[c]] for t in (s, a))
        for r, p, q in zip(rows, x, z):
            r[f"{c}_right"], r[f"{c}_left"] = num(p + q), num(p - q)
    return rows


def _log(out, d: dict):
    out.log("Right and left side (symmetric + antisymmetric trim; left in the mirrored sense)")
    for r in d["variables"]:
        out.log(f"  {r['name']:>14s} = {r['value']: .6g} {r['unit']}")
    for r in d.get("controls", ()):
        out.log(f"  {r['control']:>14s} : right {r['right_deg']: .5g} deg, left {r['left_deg']: .5g} deg; hinge moment right "
                f"{r['right_hinge']: .6g}, left {r['left_hinge']: .6g} N m")
    for r in d.get("centre_controls", ()):
        out.log(f"  {r['control']:>14s} : {r['deg']: .5g} deg; hinge moment {r['hinge']: .6g} N m (whole surface)")
    for r in d.get("loads", ()):
        out.log(f"  {r['load']:>14s} : right {r['right']: .6g}, left {r['left']: .6g} {r['unit']} ({d['loads_part']})")
    for r in d.get("centre_loads", ()):
        out.log(f"  {r['load']:>14s} : {r['whole']: .6g} {r['unit']} (whole centreline surface)")
