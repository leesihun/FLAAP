"""Route ``trim`` / ``mode survey``: the static trim of many flight cases and the envelope of their loads.

1. the cases come from the maneuver and gust V-n diagram (:mod:`flaap.vn_diagram`, one diagram per altitude) and / or
   from the ``flight_caseN`` rows;
2. every case is one general static trim (:func:`flaap.launcher.trim_routes.trim_general`) with its own result folder
   ``cases/<name>/``; the structure is built once and cases at one Mach number share one aerodynamic matrix;
3. station, span and hinge loads of all cases -> envelope with the critical case and the loads that act with it.

A case that cannot be trimmed (limits, constraints, Mach number) is listed with its reason and left out of the envelope.
"""
from __future__ import annotations

import math

import numpy as np

from ..atmosphere import isa
from ..errors import InputError
from ..vn_diagram import RHO0, vn_diagram
from .diagnostics import from_exception
from .progress import S_AERO
from .runner import (Output, _num, _plt, build_case, write_aero_mesh, write_cp, write_modes, write_result)
from .trim_ext_spec import case_specs, survey_source
from .trim_routes import reference_lengths, reference_point, rigid_modes, trim_context, trim_general

S_CASES = "Load cases"
BLUE, RED, GREY = "#2f6690", "#b84d48", "0.55"


def _list(x) -> list:
    return [] if x in (None, "", "none") else list(x) if isinstance(x, (list, tuple)) else [x]


# ----------------------------------------------------------------------------------------------------- flight cases
def _mach_of(v: dict, V: float, sound: float, mach=None) -> float:
    """Mach number of the aerodynamics of one case."""
    if mach is not None:
        return float(mach)
    if str(v.get("survey_mach", "flight")).lower() == "fixed":
        return float(v.get("mach", 0.0))
    step = float(v.get("survey_mach_step", 0.05))
    return round(round(V / sound / step) * step, 6)


def _row_cases(v: dict) -> list[dict]:
    """``flight_caseN`` rows -> case records; the true airspeed comes from ``velocity``, ``eas`` or Mach number and
    altitude."""
    out = []
    for c in case_specs(v):
        h = c.get("altitude")
        if h is None and "density" not in c:
            h = float(v["altitude"]) if "altitude" in v else None
        rho = c.get("density", isa(h).density if h is not None else float(v.get("density", RHO0)))
        sound = isa(h if h is not None else 0.0).speed_of_sound
        V = c.get("velocity")
        if V is None:
            V = c["eas"] * math.sqrt(RHO0 / rho) if "eas" in c else c["mach"] * sound
        out.append({"name": c["name"], "source": "flight_case", "kind": "given", "velocity": V,
                    "altitude": h, "density": rho, "nz": c.get("nz", 1.0),
                    "mach": _mach_of(v, V, sound, c.get("mach")),
                    "fixed": {k: c[k] for k in ("pitch_rate", "roll_rate", "yaw_rate", "beta") if k in c},
                    "keys": {k: c[k] for k in ("ny", "nx", "pitch_accel", "roll_accel", "yaw_accel") if k in c}})
    return out


def _flexible_slope(ctx: dict, v: dict, q: float, S: float, c_ref: float, span: float, ref) -> float:
    """Flexible (unrestrained, inertia relieved) lift-curve slope [1/rad] of the model on its own area ``S``."""
    from ..trim import StaticAeroelastic, aircraft_coefficient_rows
    case, tab = ctx["case"], ctx["tab"]
    if tab.cp is None:
        raise ValueError("the lift-curve slope needs box pressures; give vn_lift_slope")
    sa = StaticAeroelastic.from_table(case.M, case.K, tab, rigid=rigid_modes(case))
    d = sa.derivatives(q, ["alpha"], {"CL": aircraft_coefficient_rows(case.mesh, tab, S, c_ref, span, ref)["CL"]})
    return float(d.value("unrestrained", "CL", "alpha"))


def vn_mass_area(v: dict, case) -> tuple:
    """(mass of the whole aircraft or None, that of the structural model or None, wing area) of the V-n diagram."""
    half = case.mesh.symmetry != "none"
    S = reference_lengths(case.mesh, v, case)[0]
    mass = None
    if "plunge" in rigid_modes(case):
        i = list(case.names).index("plunge")
        mass = float(np.asarray(case.M)[i, i]) * (2.0 if half else 1.0)
    return (float(v["vn_mass"]) if "vn_mass" in v else mass, mass,
            float(v.get("vn_wing_area", S * (2.0 if half else 1.0))))


def vn_speed_error(v: dict, case):
    """The error of a V-n survey whose V_C is not above the 1-g stall speed of the built model, or None."""
    if "vn_vc" not in v or "vn_cl_max" not in v:
        return None
    m, _, area = vn_mass_area(v, case)
    if m is None or not m > 0 or not area > 0:
        return None
    vc, vs = float(v["vn_vc"]), math.sqrt(2.0 * m * 9.80665 / (RHO0 * area * float(v["vn_cl_max"])))
    if vs < vc:
        return None
    return InputError(f"The design cruising speed {vc:.4g} m/s is not above the 1-g stall speed {vs:.4g} m/s (from the "
                      "mass, the wing area and the largest lift coefficient).", field_name="vn_vc",
                      hint=f"vn_vc {2 * vs:.3g}")


def _vn_cases(out: Output, v: dict, case, context) -> tuple[list, list]:
    """Diagrams of every altitude and their corner points as case records."""
    mesh = case.mesh
    half = mesh.symmetry != "none"
    S, c_ref, span, x_def = reference_lengths(mesh, v, case)
    ref = reference_point(case, {}, x_def)
    rigid = rigid_modes(case)
    m, mass, area = vn_mass_area(v, case)
    if m is None:
        raise ValueError("vn_mass is required: the model has no plunge mode that carries its mass")
    if mass is not None and abs(m / mass - 1.0) > 0.02:
        out.log(f"  WARNING: vn_mass {m:.6g} kg differs from the mass of the structural model {mass:.6g} kg: the V-n "
                "diagram and the trimmed loads belong to different aircraft weights")
        out.summary["mass_warning"] = f"vn_mass {m:.6g} kg, structural model {mass:.6g} kg"
    if half and mesh.symmetry == "antisymmetric":
        raise ValueError("the V-n diagram gives symmetric load cases; use symmetry symmetric or none")
    alts = list(dict.fromkeys(float(h) for h in _list(v.get("vn_altitudes")))) or [float(v.get("altitude", 0.0))]
    chord = float(v.get("vn_chord", area / span))
    gusts = v.get("vn_gusts", True) is not False
    pull = v.get("vn_pull_up_rate", True) is not False and "pitch_rate" not in [str(x) for x in _list(v.get("trim_free"))] \
        + [str(x) for x in _list(v.get("trim_fixed"))[::2]]
    vc = float(v["vn_vc"])
    diags, cases = [], []
    opt = {k: (None if v.get(key) is None else float(v[key])) for k, key in (
        ("cl_min", "vn_cl_min"), ("n_max", "vn_nz_max"), ("n_min", "vn_nz_min"), ("ude_c", "vn_gust_vc"),
        ("ude_d", "vn_gust_vd"))}
    for h in alts:
        at = isa(h)
        tas = lambda ve: ve * math.sqrt(RHO0 / at.density)                                # noqa: E731
        slope, basis = v.get("vn_lift_slope"), "given (vn_lift_slope)"
        if gusts and slope is None:
            M = _mach_of(v, tas(vc), at.speed_of_sound)
            slope = _flexible_slope(context(M), v, 0.5 * RHO0 * vc * vc, S, c_ref, span, ref) \
                * S * (2.0 if half else 1.0) / area
            basis = f"flexible aircraft of this model at V_C, M = {M:g}"
        d = vn_diagram(m, area, chord, float(v["vn_cl_max"]), vc, None if v.get("vn_vd") is None else float(v["vn_vd"]),
                       slope=None if slope is None else float(slope), altitude=h, gusts=gusts, **opt)
        d.gust.update({"slope_basis": basis} if gusts else {})
        diags.append(d)
        tag = f"h{h:g}_" if len(alts) > 1 else ""
        out.log(f"V-n diagram at {h:g} m: n = {d.n_min:g} .. {d.n_max:.4g}, " + ", ".join(
            f"{k[0]}_{k[1:]} = {x:.4g}" for k, x in d.speeds.items()) + " m/s EAS"
            + (f"; gust: a = {d.gust['slope']:.4g} 1/rad ({basis}), K_g = {d.gust['K_g']:.4g}, U_de = "
               f"{d.gust['U_de_VC']:.4g} / {d.gust['U_de_VD']:.4g} m/s" if gusts else ""))
        for n in d.notes:
            out.log(f"  note: {n}")
        for p in d.points:
            V = d.tas(p.v_eas)
            cases.append({"name": tag + p.name, "source": "vn", "kind": p.kind, "velocity": V, "altitude": h,
                          "density": d.density, "nz": p.nz, "mach": _mach_of(v, V, d.speed_of_sound),
                          "fixed": {"pitch_rate": math.degrees((p.nz - 1.0) * 9.80665 / V)}
                          if pull and p.kind == "maneuver" and "pitch" in rigid else {}, "keys": {}})
    out.summary["vn"] = {"mass_kg": _num(m), "wing_area_m2": _num(area), "chord_m": _num(chord), "altitudes_m": alts,
                         "n_max": _num(diags[0].n_max), "n_min": _num(diags[0].n_min),
                         "speeds_eas": {k: _num(x) for k, x in diags[0].speeds.items()}}
    if gusts:
        out.summary["vn"]["lift_slope"] = _num(diags[0].gust["slope"])
        out.summary["vn"]["lift_slope_basis"] = diags[0].gust["slope_basis"]
        out.summary["vn"]["gust_load_factor_VC"] = _num(1.0 + diags[0].gust["delta_n_VC"])
    return diags, cases


def _case_values(v: dict, c: dict) -> dict:
    """Config values of the static trim of one case."""
    w = {k: x for k, x in v.items() if not k.startswith(("vn_", "survey_", "flight_case"))}
    w.update(mode="static", velocity=c["velocity"], density=c["density"], nz=c["nz"], mach=c["mach"], plots=False,
             animation=False, **c["keys"])
    w.pop("altitude", None)
    fx = _list(v.get("trim_fixed"))
    given = {str(fx[i]): fx[i + 1] for i in range(0, len(fx) - 1, 2)}
    given.update(c["fixed"])                                   # the values of the case win
    if given:
        w["trim_fixed"] = [y for n, x in given.items() for y in (n, x)]
    return w


# ------------------------------------------------------------------------------------------------------- envelope
def envelope(cases: list, labels: list, values: np.ndarray) -> list[dict]:
    """Per load the maximum and minimum over the cases (rows of ``values``) with the case that gives it."""
    rec = []
    for j, lab in enumerate(labels):
        i, k = int(np.argmax(values[:, j])), int(np.argmin(values[:, j]))
        rec.append({"load": lab, "max": float(values[i, j]), "max_case": cases[i], "min": float(values[k, j]),
                    "min_case": cases[k]})
    return rec


def critical_cases(env: list) -> dict:
    """``{case: [what it governs, ...]}`` in the order of the envelope; a load that is zero in every case (the hinge
    moment of a fin in a symmetric trim) has no critical case."""
    noise = 1e-9 * max((max(abs(e["max"]), abs(e["min"])) for e in env), default=0.0)
    env = [e for e in env if max(abs(e["max"]), abs(e["min"])) > noise]
    d: dict = {}
    for e in env:
        d.setdefault(e["max_case"], []).append(f"max {e['load']}")
        if e["min_case"] != e["max_case"]:
            d.setdefault(e["min_case"], []).append(f"min {e['load']}")
    return d


def _hull(P: np.ndarray) -> np.ndarray:
    """Indices of the convex hull of 2-D points (all points when they are fewer than three or on a line)."""
    from scipy.spatial import ConvexHull, QhullError
    if len(P) < 3:
        return np.arange(len(P))
    s = np.ptp(P, axis=0)
    if np.any(s <= 0):
        return np.arange(len(P))
    try:
        return ConvexHull(P / s).vertices
    except QhullError:
        return np.arange(len(P))


# -------------------------------------------------------------------------------------------------------- figures
def _figures(out: Output, diags, recs, env, span, sta_labels, L):
    plt = _plt()
    for d in diags:
        fig, ax = plt.subplots(figsize=(7, 4.4))
        for lab, (x, y) in d.curves.items():
            g = lab.startswith("gust")
            ax.plot(x, y, color=RED if g else BLUE, ls="--" if g else "-", lw=1.1 if g else 1.6)
        ax.plot([d.speeds["VD"]] * 2, [min(0.0, 0.0), 0.0], color=BLUE)
        for p in d.points:
            ax.plot(p.v_eas, p.nz, "o", ms=4, color=RED if p.kind == "gust" else BLUE)
            ax.annotate(p.name, (p.v_eas, p.nz), xytext=(3, 4), textcoords="offset points", fontsize=7)
        ax.axhline(0, color=GREY, lw=0.6)
        ax.set_xlabel("equivalent airspeed [m/s]"); ax.set_ylabel("load factor n"); ax.grid(alpha=0.3)
        ax.set_title(f"V-n diagram at {d.altitude:g} m (solid: maneuver, dashed: gust)")
        out.savefig(fig, f"vn_diagram_h{d.altitude:g}.png", f"V-n diagram at {d.altitude:g} m")
    if span is not None:
        from . import response as R
        fig, axs = plt.subplots(1, 3, figsize=(12, 3.8))
        for a, c in zip(axs, R.COMPONENTS):
            Y = span["Y"][c]
            for row in Y:
                a.plot(span["y"], row, color=GREY, lw=0.5)
            a.plot(span["y"], Y.max(0), color=RED, lw=1.8, label="maximum")
            a.plot(span["y"], Y.min(0), color=BLUE, lw=1.8, label="minimum")
            a.axhline(0, color=GREY, lw=0.6)
            a.set_xlabel("y [m]"); a.set_ylabel(f"{c} [{R.UNITS[c]}]"); a.grid(alpha=0.3)
            a.set_title({"Fz": "shear Fz", "Mx": "bending Mx", "My": "torque My (about c/4)"}[c], fontsize=10)
        axs[0].legend(fontsize=8)
        fig.suptitle(f"Span load envelope of {len(recs)} cases", fontsize=10)
        fig.tight_layout()
        out.savefig(fig, "spanload_survey.png", "Span load envelope of the survey")
    names = [r["name"] for r in recs]
    for st in dict.fromkeys(l.rsplit(".", 1)[0] for l in sta_labels):
        a, b = f"{st}.Mx", f"{st}.My"
        if a not in sta_labels or b not in sta_labels or len(recs) < 3:
            continue
        P = L[:, [sta_labels.index(a), sta_labels.index(b)]]
        h = _hull(P)
        fig, ax = plt.subplots(figsize=(5.6, 4.4))
        ax.plot(*P.T, "o", ms=4, color=BLUE)
        ax.plot(*P[np.append(h, h[0])].T, "-", color=GREY, lw=1)
        for i in h:
            ax.annotate(names[i], P[i], xytext=(3, 4), textcoords="offset points", fontsize=7)
        ax.set_xlabel(f"{a} [N m]"); ax.set_ylabel(f"{b} [N m]"); ax.grid(alpha=0.3)
        ax.set_title(f"Bending and torsion of the load cases at {st}")
        out.savefig(fig, f"survey_{st}_Mx_My.png", f"Bending - torsion envelope at {st}")


# ---------------------------------------------------------------------------------------------------------- route
def route_survey(out: Output, v: dict, base):
    src = survey_source(v)
    base_v = dict(v, k_list=[0.0])
    case0 = build_case(base_v, base, with_controls=True)
    if not rigid_modes(case0):
        from ..errors import InputError
        from .specs import free_flying_refusal
        msg, hint, fld = free_flying_refusal(v, "trim", "survey")
        raise InputError(msg, field_name=fld, caused_by="CFG-ROUTE-003", hint=hint)
    write_modes(out, case0)
    write_aero_mesh(out, case0)
    out.stage(S_AERO)
    ctxs: dict = {}

    def context(M: float) -> dict:
        """Aerodynamics at one Mach number, built at its first use."""
        if M not in ctxs:
            from .aero_db import mach_case
            first = not ctxs
            try:
                ctxs[M] = trim_context(out, dict(base_v, mach=M), base, mach_case(out, case0, M))
            except (ValueError, np.linalg.LinAlgError) as exc:
                ctxs[M] = ValueError(f"no aerodynamics at M = {M:g}: {exc}")
            else:
                if first:
                    write_cp(out, ctxs[M]["tab"], f"Steady dCp per variable at M = {M:g}")
        if isinstance(ctxs[M], Exception):
            raise ctxs[M]
        return ctxs[M]

    diags, cases = _vn_cases(out, v, case0, context) if src in ("vn", "both") else ([], [])
    if src in ("cases", "both"):
        cases += _row_cases(v)
    if not cases:
        raise ValueError("the load survey has no flight case: add flight_caseN rows or the V-n keys")
    names = [c["name"] for c in cases]
    twice = sorted({n for n in names if names.count(n) > 1})
    if twice:
        raise ValueError(f"the case name {', '.join(twice)} is used twice; rename the flight case")
    out.stage(S_CASES)
    root = out.dir / "cases"
    _clear_cases(root)
    recs = []
    for i, c in enumerate(cases):
        out.progress(i, len(cases), "load cases")
        c.update(q=0.5 * c["density"] * c["velocity"] ** 2, v_eas=c["velocity"] * math.sqrt(c["density"] / RHO0))
        recs.append(dict(c, **_run_case(out, v, base, c, context, root / c["name"])))
    out.progress(len(cases), len(cases), "load cases")
    from .response import net_mass
    _write(out, v, diags, recs, getattr(case0.modal, "fe", None) is not None or net_mass(case0) is not None)


def _clear_cases(root):
    """Remove the case folders of an earlier survey in the same run folder (only folders that hold a trim result)."""
    import shutil
    if root.is_dir():
        for p in root.iterdir():
            if p.is_dir() and (p / "results.txt").is_file():
                shutil.rmtree(p, ignore_errors=True)


def _run_case(out, v, base, c, context, folder) -> dict:
    """One trimmed case: its record (``status ok`` or the reason why it has no trim)."""
    from . import response as R
    w = _case_values(v, c)
    sub, tr, err, field = Output(folder, verbose=False), None, None, None
    try:
        tr = trim_general(sub, w, base, ctx=context(c["mach"]))
    except (ValueError, np.linalg.LinAlgError) as exc:
        rec = from_exception(exc) or {}
        err, field = rec.get("message") or str(exc).removeprefix("trim/static: "), rec.get("field")
        sub.log(f"ERROR: {err}")
        out.log(f"  {c['name']}: no trim - {err}")
    write_result(folder / "results.txt", "results", {
        "title": f"{v.get('title', 'load survey')}: case {c['name']}", "model": "trim", "mode": "static",
        "status": "ok" if err is None else "error", "error": err, "summary": sub.summary, "artifacts": sub.artifacts},
        f"load case {c['name']}")
    sub.finish("finished" if err is None else "failed")
    sub.close()
    if err is not None:
        return {"status": "failed", "reason": err, "field": field}
    s = sub.summary
    out.log(f"  {c['name']}: V = {c['velocity']:.4g} m/s, M = {c['mach']:g}, q = {c['q']:.5g} Pa, n = {c['nz']:.4g}"
            + "".join(f", {k} = {x:.4g}" for k, x in (("alpha", s.get("alpha_deg")), *(s.get("controls_deg") or {}).items())
                      if x is not None))
    r = {"status": "ok", "reason": "", "alpha_deg": s.get("alpha_deg"), "controls": s.get("controls_deg") or {},
         "trim_kind": tr.kind, "active": dict(tr.active), "CL": s.get("CL_trim"),
         "loads": {k: float(x) for k, x in tr.loads.items()}, "hinge": dict(tr.hinge_moments), "span": tr.span,
         "applied": s.get("applied_forces") or {}, "stress": s.get("element_stress"),
         # loads_output: the station loads of the case's nodal load set (grid loads), and that file
         "net": (s.get("loads_net") or {}).get("stations"), "load_set": (s.get("loads_net") or {}).get("load_set_file")}
    if tr.span is not None:
        st, labs, val = tr.span
        r["root"] = {c_: float(val[labs.index(R.span_labels(st, "")[c_][0])]) for c_ in R.COMPONENTS}
    return r


def _write(out, v, diags, recs, fe):
    from . import response as R
    good = [r for r in recs if r["status"] == "ok"]
    if not good:
        raise InputError("No flight case of the survey could be trimmed. The first reason: " + recs[0]["reason"],
                         field_name=recs[0].get("field"))
    names = [r["name"] for r in good]
    ctrl = list(good[0]["controls"])
    rows = [{"case": r["name"], "source": r["kind"], "altitude_m": r["altitude"], "V_tas": r["velocity"],
             "V_eas": r["v_eas"], "mach": r["mach"], "q_Pa": r["q"], "nz": r["nz"], "alpha_deg": r.get("alpha_deg"),
             **{f"{c}_deg": (r.get("controls") or {}).get(c) for c in ctrl},
             **{f"root_{c}": (r.get("root") or {}).get(c) for c in (R.COMPONENTS if good[0].get("root") else ())},
             **({"max_stress_Pa": (r.get("stress") or {}).get("max_stress")} if good[0].get("stress") else {}),
             **({"load_set": f"cases/{r['name']}/{r['load_set']}" if r.get("load_set") else "-"}
                if any(g.get("load_set") for g in good) else {}),
             "at_limit": " / ".join(f"{k} {x}" for k, x in (r.get("active") or {}).items()) or "-",
             "status": r["status"], "reason": r["reason"] or "-"} for r in recs]
    out.data("survey_cases", {"n_cases": len(recs), "n_trimmed": len(good), "meta": {
        "units": "altitude m, speeds m/s, angles deg, q Pa, root loads N and N m",
        "mach": "Mach number of the aerodynamics used (survey_mach)", "cases_folder": "cases/<case>/"}, "cases": rows},
        "survey_cases", "Flight cases of the load survey")
    if diags:
        out.data("vn_diagram", {
            "diagrams": [{"altitude_m": d.altitude, "density": d.density, "n_max": d.n_max, "n_min": d.n_min,
                          **{k: x for k, x in d.speeds.items()},
                          **{k: x for k, x in d.gust.items() if k != "slope_basis"}} for d in diags],
            "lines": [{"altitude_m": d.altitude, "line": k, "V_eas": float(a), "n": float(b)}
                      for d in diags for k, (x, y) in d.curves.items() for a, b in zip(x, y)],
            "points": [{"altitude_m": d.altitude, "point": p.name, "kind": p.kind, "V_eas": p.v_eas, "n": p.nz}
                       for d in diags for p in d.points],
            "meta": {"notes": [f"h = {d.altitude:g} m: {n}" for d in diags for n in d.notes],
                     "basis": "maneuver 14 CFR 25.333(b) / 25.337, gust lines Pratt formula with U_de of 23.333(c) "
                              "(before amendment 23-64)"}}, "vn_diagram", "V-n diagram")
    # ---- envelope of the station, hinge and span loads
    sta = list(good[0]["loads"])
    hin = [f"{c}.hinge" for c in good[0]["hinge"]]
    L = np.array([[r["loads"][k] for k in sta] + [r["hinge"][k[:-6]] for k in hin] for r in good]) \
        if sta or hin else np.zeros((len(good), 0))
    env = envelope(names, sta + hin, L)
    # loads_output: the same station loads from each case's nodal load set (grid loads, as the load set file and the
    # element stresses of the case); env keeps the trim's own box sums
    net_lab = [k for k in sta if all(k.rsplit(".", 1)[0] in (r.get("net") or {}) for r in good)]
    net_env = envelope(names, net_lab, np.array([[r["net"][k.rsplit(".", 1)[0]][k.rsplit(".", 1)[1]] for k in net_lab]
                                                 for r in good])) if net_lab else []
    span = None
    if good[0]["span"] is not None:
        st, labs, _ = good[0]["span"]
        lab = R.span_labels(st, "")
        Y = np.array([r["span"][2] for r in good])
        span = {"y": np.array([s.point[1] for s in st]),
                "Y": {c: Y[:, [labs.index(x) for x in lab[c]]] for c in R.COMPONENTS}}
        env_span = envelope(names, labs, Y)
        R.write_spanload(out, "survey", st, labs, np.arange(1, len(good) + 1), Y, "Span loads of the survey cases",
                         suffix="", plots=False, method="fsm" if fe else "aero",
                         note="one distribution per load case (column t = case number in survey_cases.txt order of the "
                              "trimmed cases); trimmed loads",
                         meta={"cases": names, "axis": "case"})
    else:
        env_span, labs, Y = [], [], np.zeros((len(good), 0))
    crit = critical_cases(env + env_span[:3])
    if not crit:
        crit = critical_cases(env_span)
    corr = []
    allv = np.hstack([L, Y[:, :3]])
    cols = sta + hin + labs[:3]
    for e in env + env_span[:3]:
        for k in ("max", "min"):
            i = names.index(e[f"{k}_case"])
            corr.append({"load": e["load"], "extreme": k, "case": names[i],
                         **{c.replace(" ", "_"): float(x) for c, x in zip(cols, allv[i])}})
    extra = {}
    if net_env:
        extra = {"net_envelope": net_env}
    out.data("survey_loads", {"n_cases": len(good), "envelope": env, **extra, "span_envelope": env_span, "correlated": corr,
                              "critical": [{"case": c, "governs": "; ".join(w)} for c, w in crit.items()],
                              "meta": {"units": "N, N m", "basis": "trimmed static loads of the flexible aircraft (limit loads; "
                                       "no factor of safety)", "correlated": "all loads of the case that gives the extreme",
                                       "envelope": "station loads of the trim: air load of the boxes beyond the cut plus the "
                                                   "inertia of the grids beyond it, moments about the station point",
                                       **({"net_envelope": "the same stations from the nodal loads of each case (air load "
                                                           "moved onto the grids by the spline transpose plus the grid "
                                                           "inertia): the loads of " + (f"cases/<case>/{good[0]['load_set']}"
                                                           if good[0].get("load_set") else "the nodal loads")
                                                           + " and of the element stresses"} if net_env else {})}},
             "survey_loads", "Load envelope of the survey")
    failed = [r for r in recs if r["status"] != "ok"]
    st_ = [(r["stress"], r["name"]) for r in good if r.get("stress")]
    if st_:
        w, c = max(st_, key=lambda x: x[0]["max_stress"])
        out.summary["max_stress"] = {"stress": w["max_stress"], "case": c, "element": w["critical_element"],
                                     "group": w["critical_group"],
                                     **{k: w[k] for k in ("stress_allowable", "margin_of_safety") if k in w}}
        out.log(f"highest element stress: {w['max_stress'] / 1e6:.5g} MPa, {w['critical_group']} {w['critical_element']}, "
                f"case {c}")
    out.summary.update({"n_cases": len(recs), "n_trimmed": len(good), "mach_numbers": sorted({r["mach"] for r in recs}),
                        "critical_cases": {c: "; ".join(w) for c, w in crit.items()},
                        "envelope": {e["load"]: {"max": _num(e["max"]), "max_case": e["max_case"], "min": _num(e["min"]),
                                                 "min_case": e["min_case"]} for e in env}})
    if net_env:
        out.summary["net_envelope"] = {e["load"]: {"max": _num(e["max"]), "max_case": e["max_case"], "min": _num(e["min"]),
                                                   "min_case": e["min_case"]} for e in net_env}
    if env_span:
        out.summary["root_envelope"] = {c: {"max": _num(e["max"]), "max_case": e["max_case"], "min": _num(e["min"]),
                                            "min_case": e["min_case"]} for c, e in zip(R.COMPONENTS, env_span[:3])}
    if failed:
        out.summary["cases_failed"] = {r["name"]: r["reason"] for r in failed}
        out.log(f"WARNING: {len(failed)} of {len(recs)} cases have no trim and are not in the envelope")
    out.log(f"load survey: {len(good)} trimmed cases; critical cases:")
    for c, w in crit.items():
        out.log(f"  {c:>18s}: {'; '.join(w[:6])}" + (f" (+{len(w) - 6})" if len(w) > 6 else ""))
    if v.get("plots", True):
        _figures(out, diags, good, env, span, sta, L)
