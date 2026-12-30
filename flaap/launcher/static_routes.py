"""Route of ``model modal``, ``mode static``: the linear static solution of a Nastran bulk / run deck under its own
loads, without aerodynamics or modes.

The deck's FORCE / MOMENT / GRAV cards (combined by LOAD cards) of the SUBCASE's LOAD set (or ``load_set``) are
applied with the SUBCASE's SPC / MPC sets (:meth:`flaap.io.nastran_fe.NastranFE.static`).  Output: ``static.txt``
(grid displacements in the basic axes, SI through ``length_scale``; applied load resultant; external work
1/2 F.u, which the Nastran .f06 prints in its EPSILON table) and ``element_stress.txt`` (:mod:`flaap.stress`).
"""
from __future__ import annotations

from types import SimpleNamespace

import numpy as np

from ..errors import InputError


def pick_subcase(deck, v) -> dict:
    """``{"id", "load", "spc", ...}`` of the SUBCASE the run solves: key ``subcase`` (default: the first of the case
    control); ``load_set`` replaces its LOAD, ``spc_set`` its SPC."""
    subs = deck.subcases or [{"id": 1}]
    want = v.get("subcase")
    if want is None:
        sc = dict(subs[0])
    else:
        hit = [s for s in subs if s["id"] == int(want)]
        if not hit:
            raise InputError(f"The deck has no SUBCASE {int(want)} (it has "
                             f"{', '.join(str(s['id']) for s in subs)}).", field_name="subcase",
                             hint=f"subcase {subs[0]['id']}")
        sc = dict(hit[0])
    if v.get("load_set") is not None:
        sc["load"] = int(v["load_set"])
    if v.get("spc_set") is not None:
        sc["spc"] = int(v["spc_set"])
    if sc.get("load") is None:
        raise InputError("The case control of the deck selects no LOAD set: give the load set to apply.",
                         field_name="load_set", hint="load_set 1")
    return sc


def _elements(deck, node_ids) -> dict:
    """Element outlines for a deformed-shape view (as in modes.txt): ``quads`` / ``tris`` / ``edges`` as 0-based rows
    of the displacements table (shells, bars / beams and rods; elements with a grid that is not a row are left out)."""
    pos = {int(g): i for i, g in enumerate(node_ids)}
    out: dict = {}
    for kind, key, n in (("quad", "quads", 4), ("tri", "tris", 3)):
        els = [[pos.get(int(g)) for g in e[2][:n]] for e in deck.shells.get(kind, ())]
        els = [e for e in els if len(e) == n and None not in e]
        if els:
            out[key] = els
    edges = [[pos.get(int(b["ga"])), pos.get(int(b["gb"]))] for b in list(deck.bars) + list(deck.rods)
             if b.get("ga") and b.get("gb")]
    edges = [e for e in edges if None not in e]
    if edges:
        out["edges"] = edges
    return out


def route_static(out, v, base):
    from ..io.nastran_fe import build_nastran_fe, read_fe_deck
    from ..stress import write_element_stress
    from .builder import _path, fe_factors, nastran_fe_deck
    if not nastran_fe_deck(v, base):
        raise InputError("The static solution needs structure nastran with a bulk or run deck (.bdf, .dat, .nas).",
                         field_name="structure_file", hint="structure_file wing.bdf")
    out.stage("Structure")
    deck = read_fe_deck(str(_path(v, "structure_file", base)))
    factors = fe_factors(v)
    if factors:                                                   # tuned properties (flaap.gvt), as in the modes
        from ..gvt import apply_deck_factors
        apply_deck_factors(deck, factors)
    sc = pick_subcase(deck, v)
    fe = build_nastran_fe(deck, spc=sc.get("spc"), mpc=sc.get("mpc"),
                          unsupported=str(v.get("unsupported_cards", "error")),
                          laminate_shear=str(v.get("nastran_laminate_shear", "energy")),
                          corner_thickness=str(v.get("nastran_corner_thickness", "mean")), stress=True)
    if fe.spc_dofs.size == 0:
        raise InputError("The model has no SPC: a free structure has no static solution under unbalanced loads. Select "
                         "an SPC set in the case control (SPC = n) of the subcase.", field_name="structure_file")
    ls, ms = float(v.get("length_scale", 1.0)), float(v.get("mass_scale", 1.0))
    out.log(f"  nastran deck: {len(fe.node_ids)} grids, SUBCASE {sc['id']}: LOAD {sc['load']}, SPC "
            f"{sc.get('spc', 'none')}" + (f", MPC {sc['mpc']}" if sc.get("mpc") else ""))
    out.stage("Static solution")
    try:
        F = fe.load_vector(sc["load"])
    except ValueError as exc:
        if "not found" not in str(exc):
            raise
        raise InputError(f"The deck has no load set {sc['load']} (FORCE, MOMENT, GRAV or LOAD).",
                         field_name="load_set", hint="load_set 1") from exc
    u = fe.static(F)                                              # deck units, basic axes
    work = 0.5 * float(F @ u.reshape(-1))
    usi = u * np.array([ls, ls, ls, 1.0, 1.0, 1.0])
    f6 = F.reshape(-1, 6)
    x0 = np.asarray(fe.nodes, float)
    res = np.r_[f6[:, :3].sum(0), (f6[:, 3:] + np.cross(x0, f6[:, :3])).sum(0)] * np.r_[[ms * ls] * 3, [ms * ls * ls] * 3]
    num = lambda x: float(f"{float(x):.7g}")                      # noqa: E731
    rows = [{"grid": int(g), **{c: num(a) for c, a in zip(("t1", "t2", "t3", "r1", "r2", "r3"), r)},
             **{c: num(a) for c, a in zip(("x", "y", "z"), p)}}
            for g, r, p in zip(fe.node_ids, usi, x0 * ls)]
    k = int(np.argmax(np.linalg.norm(usi[:, :3], axis=1)))
    data = {"subcase": int(sc["id"]), "load_set": int(sc["load"]), "spc_set": sc.get("spc", "none"),
            "external_work": num(work * ms * ls * ls),
            "load_resultant": [num(x) for x in res],
            "units": {"t1": "m", "t2": "m", "t3": "m", "r1": "rad", "r2": "rad", "r3": "rad", "x": "m", "y": "m",
                      "z": "m", "external_work": "J", "load_resultant": "N, N, N, N m, N m, N m"},
            "axes_note": "displacements t1 t2 t3 [m] and r1 r2 r3 [rad] in the basic axes of the deck (not the grids' "
                         "CD frames), x y z the grid positions [m]; load resultant Fx Fy Fz [N] and Mx My Mz [N m] about "
                         "the basic origin; external work 1/2 F.u [J] (the EXTERNAL WORK of a Nastran .f06)",
            "displacements": rows,
            **_elements(deck, fe.node_ids)}       # element outlines of the deformed-shape view, after the table
    out.data("static", data, "static", f"Static solution, SUBCASE {sc['id']}")
    out.summary["static"] = {"file": "static.txt", "subcase": int(sc["id"]), "load_set": int(sc["load"]),
                             "max_displacement": num(np.linalg.norm(usi[k, :3])), "max_displacement_grid": int(fe.node_ids[k]),
                             "external_work": num(work * ms * ls * ls),
                             "load_resultant": [num(x) for x in res]}
    out.log(f"  largest displacement {np.linalg.norm(usi[k, :3]):.6g} m at grid {int(fe.node_ids[k])}; external work "
            f"{work * ms * ls * ls:.7g} J")
    out.stage("Element stresses")
    case = SimpleNamespace(extra={"nastran_fe": fe}, values=v, modal=None)
    nm = SimpleNamespace(mass_factor=1.0, nodes=x0 * ls)
    write_element_stress(out, case, nm, None, f"static solution, SUBCASE {sc['id']}", v,
                         solved=(usi, {"method": "restrained static solution", "unbalanced": 0.0}))
    return case
