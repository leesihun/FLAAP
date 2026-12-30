"""``model freeplay`` on any builder structure: the plant is the case's modal model + GAF / Roger RFA with one
or several concentrated nonlinear elements (:mod:`flaap.nonlinear_fe`).  Keys and diagnostics:
:mod:`flaap.launcher.nonlinear_spec`.  The two built-in plants (``section``, ``goland_flap``) stay in
:func:`flaap.launcher.ext_routes.route_freeplay`.

Outputs (output contract): ``results.txt`` (summary), ``modes.txt``, ``aero_mesh.txt``, ``gaf``, ``flutter_speed_vs_stiffness``
(``curves_flutter_speed_vs_stiffness.txt``), and per mode ``timehist_lco.txt`` + figures (time),
``curves_lco_df.txt`` / ``curves_lco_tm_vs_df.txt`` (describing_function), ``curves_bifurcation.txt``
(bifurcation).
"""
from __future__ import annotations

import time
from dataclasses import replace

import numpy as np

from .builder import density, velocity_range
from .runner import _keep, _num, _plt, _system, gaf_table, jlist, write_aero_mesh, write_curves, write_modes, \
    write_timehist
from .nonlinear_spec import NL_DEFAULTS_GENERAL, element_specs, law_from_spec, lco_harmonics


def _truthy(x) -> bool:
    return x if isinstance(x, bool) else str(x).strip().lower() in ("1", "true", "yes", "on")


def _as_list(x):
    return list(x) if isinstance(x, (list, tuple)) else [x]


def _is_rotation(d: dict, comp) -> bool:
    return d["control"] is not None or (comp or 0) >= 4


# ======================================================================
# elements
# ======================================================================
def _collect(case, specs, log):
    """Per spec: location data (``b`` over the original structural coordinates, or the FE pattern ``a``)."""
    from ..errors import InputError
    from ..nonlinear_fe import (ResidualUnavailable, check_scales, deck_modes_full, fe_of, fe_spring, fe_vector,
                                modal_rows)
    ns = len(case.names)
    nm = case.modal.nmodes
    fe = case.extra.get("nastran_fe")
    out = []
    for d in specs:
        it = dict(spec=d, a=None, b=None, K_nom=0.0, comp=d["comp"], unit="rad", kind="node", where="")
        try:
            if d["control"] is not None:
                idx = f"{d['control']} hinge"
                if idx not in case.names:
                    raise ValueError(f"{d['key']}: control {d['control']!r} has no hinge DOF in the model "
                                     f"(names: {', '.join(case.names[-3:])}); give hinge_dof {d['control']}")
                i = case.names.index(idx)
                b = np.zeros(ns)
                b[i] = 1.0
                it.update(b=b, kind="control", K_nom=float(case.K[i, i]),
                          where=f"hinge rotation of control {d['control']}")
            else:
                if d["celas"] is not None:
                    fe = fe_of(case)
                    check_scales(case)
                    sp = fe_spring(fe, d["celas"])
                    g1, g2, comp, Kn = sp["g1"], sp["g2"], sp["comp"], sp["K"]
                    where = f"CELAS {d['celas']} (grid {g1}" + (f" - {g2}" if g2 else " - ground") + f", comp {comp})"
                else:
                    g1, g2, comp = d["node"], d["node2"], d["comp"]
                    Kn = float(d["knom"] or 0.0)
                    where = f"grid {g1}" + (f" - {g2}" if g2 else " - ground") + f", comp {comp}"
                it.update(comp=comp, K_nom=Kn, where=where, unit="rad" if comp >= 4 else "m")
                if fe is not None and case.extra.get("nastran_fe") is not None:
                    b = np.zeros(ns)
                    try:
                        check_scales(case)
                        a = fe_vector(fe, g1, g2, comp)
                        b[:nm] = deck_modes_full(case, nm).T @ a
                    except ResidualUnavailable:
                        if d["celas"] is not None or not int(getattr(case.modal, "n_rigid", 0) or 0):
                            raise
                        a = None                              # free-flying coordinates: the grids of the modal model
                        b[:nm] = modal_rows(case, g1, comp, nm) - (0.0 if g2 is None else modal_rows(case, g2, comp, nm))
                        log(f"  {d['key']}: displacement of the grids of the free-flying model (aero axes, comp {comp})")
                    it.update(a=a, b=b)
                else:
                    if d["celas"] is not None:
                        raise ResidualUnavailable("celas= needs a Nastran bulk deck")
                    b = np.zeros(ns)
                    b[:nm] = modal_rows(case, g1, comp, nm)
                    if g2 is not None:
                        b[:nm] -= modal_rows(case, g2, comp, nm)
                    it.update(b=b)
                    log(f"  {d['key']}: displacement of the modal-model grids (aero axes, comp {comp})")
        except ResidualUnavailable as e:
            raise ValueError(f"{d['key']}: {e}") from None
        except InputError as e:                       # a node id the model does not have: name the row
            from . import words_spec as W
            raise e.relabel(field_name=d["key"], who=W.row_label(d["key"])) from None
        if d["knom"] is not None and d["control"] is None and d["celas"] is None:
            it["K_nom"] = float(d["knom"])
        out.append(it)
    return out


def _residual(out, case, items, v):
    """Add the static vectors of the node / celas elements to the modes (Rayleigh-Ritz); returns the exact
    flexibilities ``g`` (list, None where unknown) and the info text."""
    from ..nonlinear_fe import (ResidualUnavailable, fe_of, residual_vectors, respline, ritz_modal_model)
    mode = str(v.get("nonlinear_residual", NL_DEFAULTS_GENERAL["nonlinear_residual"])).lower()
    gex = [None] * len(items)
    idx = [i for i, it in enumerate(items) if it["a"] is not None]
    info = {"mode": mode, "applied": False, "reason": ""}
    if mode in ("false", "no", "0", "off") or not idx:
        info["reason"] = "off" if idx else "no node / celas element on a Nastran deck"
        if idx:                                           # exact g for the report only
            try:
                fe = fe_of(case)
                for i in idx:
                    gex[i] = float(items[i]["a"] @ np.asarray(fe.static(F=items[i]["a"])).reshape(-1))
            except Exception:                              # noqa: BLE001
                pass
        return gex, info
    forced = mode in ("true", "yes", "1", "on")
    try:
        if "hinge_MKC" in case.extra:
            raise ResidualUnavailable("hinge_dof controls in the model (their DOFs are not FE modes of the deck)")
        Psi, share, kept, g = residual_vectors(case, [items[i]["a"] for i in idx])
        for j, i in enumerate(idx):
            gex[i] = float(g[j])
        if not kept:
            info["reason"] = "the element directions are already in the modes"
            out.log("  residual vectors: not needed, the static vectors lie in the span of the modes")
            return gex, info
        modal, full = ritz_modal_model(case, Psi, out.log)
        respline(case, modal, out.log)
        for it in items:
            if it["a"] is not None:
                it["b"] = full.T @ it["a"]
        info.update(applied=True, vectors=len(kept), modes=int(full.shape[1]),
                    shares=[float(s) for s in share], reason="")
        return gex, info
    except ResidualUnavailable as e:
        if forced:
            raise ValueError(f"nonlinear_residual true: {e}") from None
        info["reason"] = str(e)
        out.log(f"  residual vectors skipped: {e}; modal-basis convergence check only")
        return gex, info


def _build_elements(out, case, items, v):
    from ..nonlinear_fe import Element
    els = []
    for it in items:
        d = it["spec"]
        rot = it["unit"] == "rad"
        K = float(d["k"]) if d["k"] is not None else float(it["K_nom"])
        if K <= 0 and d["type"] != "damper":
            raise ValueError(f"{d['key']}: the outer stiffness is zero (no nominal stiffness for {it['where']}); "
                             "give k= [N/m or N m/rad]")
        law = law_from_spec(d, K, rot)
        name = d["name"] or d["control"] or d["key"]
        e = Element(name, np.asarray(it["b"], float), law, float(it["K_nom"]), "rad" if rot else "m",
                    it["kind"], info={"where": it["where"], "spec": d}, friction=float(d["friction"]), kt=d["kstick"],
                    c=float(d["c"]), c2=float(d["c2"]))
        if d["initial"] is not None:
            e.info["initial"] = float(d["initial"]) * (np.radians(1.0) if rot else 1.0)
        els.append(e)
    return els


def _no_flutter(m, rho, Kvec, Vrng) -> str:
    """Why ``flutter_speed`` found nothing: unstable already at the first speed, or stable over the range."""
    s0 = m.stability_vec(Vrng[0], rho, Kvec)[0]
    if s0 >= 0 and m.beyond_table(Vrng[0], rho, Kvec) and m.beyond_table(Vrng[1], rho, Kvec):
        return ("none: the least stable root lies above the largest reduced frequency of the aerodynamic table (it comes "
                "from the rational fit, not from the aircraft); use fewer lag terms or another kmax")
    if s0 >= 0:
        return f"already unstable at {Vrng[0]:.4g} m/s (start of the range)"
    return f"none (stable) in {Vrng[0]:.4g} .. {Vrng[1]:.4g} m/s"


def _force_unit(e) -> str:
    return "N m" if e.unit == "rad" else "N"


def _initial(els, scale=3.0):
    return [e.info.get("initial", scale * float(e.scale)) for e in els]


# ======================================================================
# route
# ======================================================================
def _numo(x):
    """_num that passes None (optional check value) through."""
    return None if x is None else _num(x)


def _k_extrap_check(out, m, tab, label, V, omega):
    """Reduced frequency k = omega b / V of a flutter / LCO point against the largest tabulated k.  Above
    ``kmax`` the point rests on RFA extrapolation of the GAFs: a warning in the log, the results
    (``k_extrapolated`` lists the points, ``kmax``) and as a ``FlaapWarning``.  Returns k (NaN without a point)."""
    from ..notices import warn
    if not (np.isfinite(V) and np.isfinite(omega) and V > 0):
        return float("nan")
    k = float(omega * m.system.bref / V)
    kmax = float(np.max(tab.k))
    out.summary.setdefault("kmax", _num(kmax))
    out.summary[f"k_{label}"] = _num(k)
    if k > kmax * 1.001:
        msg = (f"the {label.replace('_', ' ')} point (V = {V:.5g} m/s, f = {omega / (2 * np.pi):.4g} Hz) has k = omega b / V = {k:.3g} "
               f"> kmax = {kmax:.4g}: it runs on extrapolated GAFs (RFA beyond the table), so the crossing rests on "
               "extrapolated aerodynamics. Raise kmax (or the k list) and rerun")
        out.summary.setdefault("k_extrapolated", []).append(
            {"point": label, "V": _num(V), "k": _num(k), "kmax": _num(kmax)})
        warn(msg)               # run() writes it to the log and summary["warnings"]
    return k


def _elastic(b, Kdiag):
    """``b`` and the stiffnesses without the rigid-body coordinates, when these do not deflect the element."""
    b, k = np.asarray(b, float), np.asarray(Kdiag, float)
    rigid = k <= 1e-9 * np.max(k)
    if np.any(rigid) and np.max(np.abs(b[rigid])) <= 1e-6 * np.max(np.abs(b)):
        return b[~rigid], k[~rigid]
    return b, k


def element_report(out, els, items, b0, Kdiag0, Kdiag1, gex, rinfo, tol):
    """One row per element for the summary (law, stiffnesses, modal-basis check) and the warnings; writes the log.
    ``b0`` / ``Kdiag0``: deflection rows and stiffnesses before the residual vectors of :func:`_residual`."""
    from ..nonlinear_fe import basis_check
    rows, warns = [], []
    for j, (e, it) in enumerate(zip(els, items)):
        row = {"name": e.name, "type": it["spec"]["type"], "where": it["where"], "unit": e.unit_label,
               "K_nom": _num(e.K_nom), "K_outer": _num(e.K_ref), "K_gap": _num(e.K_gap),
               "gap": _numo(it["spec"]["gap"]), "scale": _num(e.scale * e.disp_factor)}
        if e.friction > 0:
            row.update(friction=_num(e.friction), K_stick=_num(e.k_stick), breakaway=_num(e.breakaway * e.disp_factor))
        if e.c > 0:
            row["damping"] = _num(e.c)
        if e.c2 > 0:
            row["damping_quadratic"] = _num(e.c2)
        if e.kind != "control":
            ch0 = basis_check(*_elastic(b0[j], Kdiag0), e.K_nom, gex[j], tol) if b0[j].size == Kdiag0.size else None
            ch1 = basis_check(*_elastic(e.b, Kdiag1), e.K_nom, gex[j], tol)
            row.update(g_modal=_num(ch1["g_modal"]), completeness=_numo(ch1.get("completeness")),
                       g_free_error=_numo(ch1.get("g_free_error")), convergence=_numo(ch1.get("convergence")),
                       basis_status=ch1["status"])
            if ch0 is not None and rinfo["applied"]:
                row.update(completeness_modes_only=_numo(ch0.get("completeness")),
                           g_free_error_modes_only=_numo(ch0.get("g_free_error")))
            if ch1["g_modal"] <= 1e-30:
                raise ValueError(f"{e.name}: the element direction has no flexibility in the model "
                                 "(the two grids / DOF are rigidly connected or constrained)")
            for msg in ch1["messages"]:
                warns.append(f"{e.name}: {msg}")
            txt = f"completeness {100 * ch1['completeness']:.1f} %" if "completeness" in ch1 else (
                f"convergence {100 * ch1.get('convergence', float('nan')):+.1f} %")
            out.log(f"  element {e.name}: {it['spec']['type']} at {it['where']}; K_nom = {e.K_nom:.5g}, outer "
                    f"{e.K_ref:.5g}, gap stiffness {e.K_gap:.5g}; modal basis {txt}: {ch1['status']}")
        else:
            out.log(f"  element {e.name}: {it['spec']['type']} at {it['where']}; K_nom = {e.K_nom:.5g}, outer "
                    f"{e.K_ref:.5g}, gap stiffness {e.K_gap:.5g}")
        if e.friction > 0:
            out.log(f"    friction {e.friction:.5g} {_force_unit(e)}, stuck stiffness {e.k_stick:.5g}: slips beyond "
                    f"{e.breakaway * e.disp_factor:.4g} {e.unit_label}")
        if e.c > 0 or e.c2 > 0:
            r = e.unit
            out.log(f"    damper: viscous {e.c:.5g} {_force_unit(e)} s/{r}, quadratic {e.c2:.5g} {_force_unit(e)} s^2/{r}^2")
        rows.append(row)
    for w in warns:
        out.log(f"  warning: {w}")
    return rows, warns


def route_freeplay_general(out, v: dict, base):
    from ..nonlinear import bifurcation_sweep, describing_function_lco
    from ..nonlinear_fe import MultiNonlinearAeroelastic
    from .builder import build_case

    specs = element_specs(v)
    if not specs:
        raise ValueError("no nonlinear element: define nonlinear1 ... (see --describe freeplay)")
    out.log(f"nonlinear flutter on structure {v['structure']}: {len(specs)} element(s)")
    case = build_case(v, base, with_controls=False, log=out.log)
    items = _collect(case, specs, out.log)
    # highest frequency of the original coordinates (time step), before any residual vector is added
    w_hi = float(np.sqrt(np.max(np.abs(np.linalg.eigvals(np.linalg.solve(case.M, case.K))))))
    Kdiag0 = np.diag(np.asarray(case.K, float)).copy()
    b0 = [np.array(it["b"], float) for it in items]
    gex, rinfo = _residual(out, case, items, v)
    els = _build_elements(out, case, items, v)
    from .response_elements import contain_dampers
    contain_dampers(case, els)

    write_modes(out, case)
    write_aero_mesh(out, case)
    tab = gaf_table(out, case, keep_cp=True)
    sysm = _system(case, tab, 0, out)
    rho = density(v)
    m = MultiNonlinearAeroelastic(sysm, els)
    _keep(out, "freeplay", (m, rho, v))
    ne = m.ne
    a0 = float(v.get("alpha0", NL_DEFAULTS_GENERAL["alpha0"]))        # steady angle of attack [deg]
    probe = None
    if "probe_node" in v:
        from ..nonlinear_fe import modal_rows
        probe = modal_rows(case, int(v["probe_node"]), int(v.get("probe_comp", NL_DEFAULTS_GENERAL["probe_comp"])),
                           sysm.ns)
    out.log(f"plant: modal model + GAF (Roger RFA), {sysm.ns} structural coordinates, rho = {rho:.5g} kg/m^3")

    # ---- element report and modal-basis check
    tol = float(v.get("nonlinear_check_tol", NL_DEFAULTS_GENERAL["nonlinear_check_tol"]))
    Kdiag1 = np.diag(np.asarray(sysm.K, float))
    rows, warns = element_report(out, els, items, b0, Kdiag0, Kdiag1, gex, rinfo, tol)
    out.summary.update({"plant": f"{v['structure']} modal model + GAF", "rho": _num(rho), "elements": rows,
                        "nonlinearity": "; ".join(f"{r['name']}: {r['type']}" for r in rows),
                        "residual_vectors": rinfo, "modal_basis_warnings": warns,
                        "n_structural_coordinates": int(sysm.ns)})

    # ---- defaults
    mode = v["mode"]
    plots = v.get("plots", True)
    used = {}
    if "t_end" in v:
        t_end = float(v["t_end"])
    else:
        t_end = 8.0
        used["t_end"] = t_end
    if "dt" in v:
        dt = float(v["dt"])
    else:
        dt = max(1.0 / (40.0 * w_hi / (2 * np.pi)), 1e-4)
        used["dt"] = float(f"{dt:.4g}")
    if used:
        out.log("defaults: " + ", ".join(f"{k} = {x}" for k, x in used.items()))
        out.summary["defaults"] = used
    simple = ne == 1 and els[0].law.is_odd and els[0].c2 <= 0 and not a0      # what the classical describing function covers
    nh = lco_harmonics(v, simple)
    if mode != "describing_function" or "tm_velocities" in v:
        from .ext_routes import _check_time_grid
        _check_time_grid(t_end, dt)
    allpl = all(e.law.piecewise_linear and e.c2 <= 0 for e in els)
    integ = "RK45" if allpl else "LSODA"
    if mode == "time" and "velocity" in v:
        V0 = float(v["velocity"])
    elif "velocities" in v:
        V0 = float(np.mean(_as_list(v["velocities"])[:2]))
    else:
        V0 = float(v.get("velocity", 100.0))

    # ---- V_f versus stiffness
    out.stage("Limit-cycle analysis")
    scan = v.get("nonlinear_scan", NL_DEFAULTS_GENERAL["nonlinear_scan"])
    if "scan_velocities" in v:
        sr = [float(x) for x in v["scan_velocities"]]
        Vscan = (sr[0], sr[1], int(sr[2]))
    elif "velocities" in v:
        sr = [float(x) for x in v["velocities"]]
        Vscan = (sr[0], sr[1], int(sr[2]))
    else:
        Vscan = (0.2 * V0, 3.0 * V0, 120)
    Vrng, nV = (Vscan[0], Vscan[1]), max(int(Vscan[2]), 40)
    Kref = np.array([e.K_ref for e in els])
    t0 = time.perf_counter()
    cases = [("gap", [e.K_gap for e in els]), ("nominal", [e.K_nom for e in els]), ("outer", list(Kref))]
    if any(e.friction > 0 for e in els):                  # small motions: the friction contacts are stuck
        cases.append(("stuck", [e.K_gap + (e.k_stick if e.friction > 0 else 0.0) for e in els]))
    for lab, Kv in cases:
        Vf, wf = m.flutter_speed(rho, np.array(Kv, float), Vrng, nV)
        out.summary[f"V_f_{lab}"] = _num(Vf)
        if not np.isfinite(Vf):          # none: stable over the range, or already unstable at its first speed (said)
            out.summary[f"V_f_{lab}_note"] = _no_flutter(m, rho, np.array(Kv, float), Vrng)
        out.summary[f"f_f_{lab}_hz"] = _num(wf / (2 * np.pi)) if np.isfinite(wf) else None
        _k_extrap_check(out, m, tab, f"flutter_{lab}", Vf, wf)
        out.log(f"  linear flutter speed with the element stiffness at its {lab} value "
                f"({', '.join(f'{k:.4g}' for k in Kv)}): "
                + (f"V_f = {Vf:.5g} m/s, f = {wf / (2 * np.pi):.4g} Hz" if np.isfinite(Vf)
                   else _no_flutter(m, rho, np.array(Kv, float), Vrng)))
    if np.any(Kref > 0) and not (isinstance(scan, str) and scan.lower() in ("none", "off", "false")):
        sc = [float(x) for x in scan]
        ratios = np.linspace(sc[0], sc[1], int(sc[2]))
        cur = m.stiffness_curve(rho, ratios, Vrng, nV)
        meta = {"K_outer": [_num(k) for k in Kref], "elements": [e.name for e in els],
                "V_f_gap": out.summary.get("V_f_gap"), "V_f_nominal": out.summary.get("V_f_nominal")}
        from . import words_spec as W
        why = (f"no flutter speed was found between {Vrng[0]:.5g} and {Vrng[1]:.5g} m/s for any of the {ratios.size} "
               f"stiffness ratios, so the scan has no value to show; the range is "
               f"{W.label('scan_velocities').lower() if 'scan_velocities' in v else W.label('velocities').lower()}"
               " - widen it to reach the flutter speed of the element stiffnesses")
        wrote = write_curves(out, "flutter_speed_vs_stiffness", ratios,
                             {"V_f [m/s]": cur["V_f"], "f [Hz]": cur["omega_f"] / (2 * np.pi)},
                             "Linear flutter speed vs element stiffness (ratio of the outer stiffness)",
                             "k / k_outer", "V_f [m/s]", meta=meta, empty_reason=why)
        if wrote:
            out.summary["stiffness_scan"] = {"ratio": jlist(ratios, 4), "V_f": jlist(cur["V_f"], 6)}
        else:
            out.summary["stiffness_scan_note"] = why
        out.log(f"  V_f(stiffness) scan: {ratios.size} ratios x {nV} speeds, {time.perf_counter() - t0:.1f} s")

    x0 = m.initial_amplitudes(V0, rho, _initial(els))

    # ==================================================================
    if mode == "time":
        V = float(v["velocity"])
        t0 = time.perf_counter()
        why = ("the response is unbounded at V = {V:g} m/s (it overflows): the linear system with the outer "
               "stiffness of the element(s) is unstable there (V_f_outer = {vf}); choose a speed between "
               "V_f_gap and V_f_outer, or an outer stiffness above the flutter stiffness")
        vf = out.summary.get("V_f_outer", "none")
        try:
            with np.errstate(all="ignore"):
                if a0:
                    r = m.simulate_preloaded(V, rho, np.radians(a0), t_end, dt, amps=_initial(els),
                                             integrator=integ)
                else:
                    r = m.simulate(V, rho, t_end, x0=x0, dt=dt, integrator=integ)
        except (np.linalg.LinAlgError, FloatingPointError, OverflowError) as exc:
            raise ValueError(why.format(V=V, vf=vf)) from exc
        if getattr(r, "diverged", False) or not np.all(np.isfinite(r.deltas)) or np.max(np.abs(r.deltas)) > 1e8 * max(
                e.scale for e in els):
            raise ValueError(why.format(V=V, vf=vf))
        out.log(f"time marching ({r.method}, {r.t.size} steps): {time.perf_counter() - t0:.1f} s")
        infos = [r.element_lco(j) for j in range(ne)]
        lc = []
        for e, li in zip(els, infos):
            f = e.disp_factor
            lc.append({"name": e.name, "kind": li.kind, f"amplitude_{e.unit_label}": _num(f * li.amplitude),
                       f"amplitude_h1_{e.unit_label}": _num(f * li.amplitude_h1),
                       f"mean_{e.unit_label}": _num(f * li.mean), "freq_hz": _num(li.frequency),
                       "growth": _num(li.growth)})
            lc[-1][f"rms_{e.unit_label}"] = _num(f * _tail_rms(r.t, r.deltas[:, len(lc) - 1]))
            out.log(f"V = {V}: {e.name}: {li.kind}, A = {f * li.amplitude:.4g} {e.unit_label}, "
                    f"f = {li.frequency:.4g} Hz")
        out.summary["lco"] = dict(V=V, switches=int(r.nswitch), elements=lc, **{
            k: x for k, x in lc[0].items() if k != "name"})
        if a0:
            out.summary["lco"]["alpha0_deg"] = _num(a0)
            out.summary["lco"]["steady_state_deg"] = [_num(e.disp_factor * d) for e, d in zip(els, r.delta_static)]
            out.log(f"steady angle of attack {a0:g} deg: element deflection of the plant with the nominal element stiffness "
                    "(the reference of the shifted laws; the final mean of the response is mean_deg) "
                    + ", ".join(f"{e.name} {e.disp_factor * d:.4g} {e.unit_label}" for e, d in zip(els, r.delta_static)))
        if ne == 1 and not a0 and els[0].friction > 0 and infos[0].kind == "decay":
            # stuck small motions are damped out although a cycle exists: say so instead of only "decay"
            from ..hinge_friction import describing_function_lco as df_friction
            from .nonlinear_spec import decay_note
            d1, e = df_friction(m, rho, np.array([V])), els[0]
            stable = d1.amplitude(V)
            if stable.size:
                low = [a for a in d1.amplitude(V, False) if a < stable.max() * (1 - 1e-9)]
                note = decay_note(V, e.disp_factor * stable.max(), e.disp_factor * min(low) if low else None,
                                  e.unit_label)
                out.summary["lco"]["decay_note"] = note
                out.log("  " + note)
        if probe is not None:
            out.summary["lco"]["probe"] = _probe_stats(r, probe)
        for e, li in zip(els, infos):
            if li.kind == "lco" and np.isfinite(li.frequency):
                _k_extrap_check(out, m, tab, f"lco_{e.name}", V, 2 * np.pi * li.frequency)
        _history(out, r, els, infos, v, case, V)
        if plots:
            _plot_time(out, r, els, V)

    elif mode == "describing_function" and (nh > 1 or not simple):
        from .harmonic_routes import run as harmonic_run
        harmonic_run(out, m, rho, v, nh, a0, t_end, dt, integ, _initial(els),
                     lambda r, infos, V: _history(out, r, els, infos, v, case, V),
                     V_fK=float(out.summary.get("V_f_outer") or "nan"))

    elif mode == "describing_function":
        e = els[0]
        f = e.disp_factor
        Vs = velocity_range(v)
        t0 = time.perf_counter()
        df0 = None                                        # the same element without its friction, for comparison
        if e.friction > 0:
            from ..hinge_friction import describing_function_lco as df_friction
            df = df_friction(m, rho, Vs)
            if not e.law.piecewise_linear or np.size(getattr(e.law, "breaks", ())):
                df0 = describing_function_lco(MultiNonlinearAeroelastic(sysm, [replace(e, friction=0.0)]), rho, Vs)
        else:
            df = describing_function_lco(m, rho, Vs)
        out.log(f"describing function over {Vs.size} speeds: {time.perf_counter() - t0:.1f} s")
        st = np.nonzero(df.stable)[0]
        V_fold = float(min(df.V[i] for i in st)) if st.size else float("nan")
        V_fK = float(out.summary.get("V_f_outer") or df.V_fK)          # the wider speed range of the scan first
        out.summary.update({"V_f_linear": _num(V_fK), "V_f0": _num(df.V_f0), "V_fold": _num(V_fold)})
        if not np.isfinite(V_fold) and e.friction <= 0:
            from .nonlinear_spec import lco_note
            out.summary["lco_note"] = lco_note(df.V_f0, V_fK, float(Vs[0]), float(Vs[-1]))
            out.log("  " + out.summary["lco_note"])
        out.log(f"V_f(K_outer) = {V_fK:.4g} m/s, V_f(K=0) = {df.V_f0:.4g} m/s, stable LCO from {V_fold:.4g} m/s")
        from .ext_routes import lco_ranges
        rng, rtxt = lco_ranges(df, Vs, f, e.unit_label)
        out.summary["lco_ranges"] = rng
        out.summary["lco_ranges_note"] = rtxt
        out.log("  " + rtxt)
        if e.friction > 0:
            from .nonlinear_spec import friction_note
            rng0 = lco_ranges(df0, Vs, f, e.unit_label)[0] if df0 is not None else []
            out.summary["lco_ranges_no_friction"] = rng0
            note = friction_note(rng, rng0, float(Vs[0]), float(Vs[-1]))
            out.summary["friction_note" if rng else "lco_note"] = note
            out.log("  " + note)
        cur = {}
        nmax = max([df.amplitude(V, False).size for V in Vs] + [1])
        for lab, only in (("stable", True), ("all", False)):
            amps = [df.amplitude(V, only) for V in Vs]
            frq = [df.frequency(V, only) for V in Vs]
            for j in range(nmax if lab == "all" else max([a.size for a in amps] + [1])):
                cur[f"A [{e.unit_label}]:{lab} {j + 1}"] = [f * a[j] if a.size > j else np.nan for a in amps]
                cur[f"f [Hz]:{lab} {j + 1}"] = [w[j] / (2 * np.pi) if w.size > j else np.nan for w in frq]
        if df0 is not None:
            a0s, w0s = [df0.amplitude(V, True) for V in Vs], [df0.frequency(V, True) for V in Vs]
            for j in range(max([a.size for a in a0s] + [0])):
                cur[f"A [{e.unit_label}]:without friction {j + 1}"] = [f * a[j] if a.size > j else np.nan for a in a0s]
                cur[f"f [Hz]:without friction {j + 1}"] = [w[j] / (2 * np.pi) if w.size > j else np.nan for w in w0s]
        out.data("curves_lco_df", {"x": jlist(Vs, 6), "curves": {k: jlist(c, 6) for k, c in cur.items()},
                                   "xlabel": "V [m/s]", "ylabel": f"A [{e.unit_label}]", "logy": False,
                                   "meta": {"V_f_linear": _num(V_fK), "V_f0": _num(df.V_f0),
                                            "V_fold": _num(V_fold), "element": e.name}},
                 "curves", "Describing-function LCO amplitude and frequency")
        tm_V = _as_list(v["tm_velocities"]) if "tm_velocities" in v else (
            list(np.linspace(V_fold, min(V_fK, Vs[-1]), 5)[1:-1]) if np.isfinite(V_fold) and np.isfinite(V_fK)
            else [])
        trows = []
        for V in tm_V:
            t0 = time.perf_counter()
            a_df, w_df = df.amplitude(float(V)), df.frequency(float(V))
            r = m.simulate(float(V), rho, t_end, x0=m.initial_amplitudes(float(V), rho, _initial(els)), dt=dt,
                           integrator=integ)
            li = r.element_lco()
            from_initial = li.kind
            if e.friction > 0 and li.kind == "decay" and a_df.size:
                # the cycle needs a disturbance of the whole wing: start next to it instead
                from ..hinge_friction import cycle_state
                r = m.simulate(float(V), rho, t_end, x0=cycle_state(m, float(V), rho, 1.1 * a_df.max()), dt=dt,
                               integrator=integ)
                li = r.element_lco()
            trows.append({"V": _num(V), f"A_tm_{e.unit_label}": _num(f * li.amplitude),
                          f"A1_tm_{e.unit_label}": _num(f * li.amplitude_h1), "kind": li.kind,
                          "f_tm_hz": _num(li.frequency),
                          f"A_df_{e.unit_label}": _num(f * a_df.max()) if a_df.size else None,
                          "f_df_hz": _num(w_df[np.argmax(a_df)] / (2 * np.pi)) if a_df.size else None,
                          "t_s": round(time.perf_counter() - t0, 2)})
            if e.friction > 0:
                trows[-1]["from_initial_deflection"] = from_initial
                if li.kind != from_initial:
                    out.log(f"  V = {V:7.3f}: the initial deflection of the element alone dies out ({from_initial}); "
                            "started next to the describing-function cycle")
            out.log(f"  V = {V:7.3f}: time marching {li.kind}, A = {trows[-1][f'A_tm_{e.unit_label}']} "
                    f"{e.unit_label}, f = {trows[-1]['f_tm_hz']} Hz | DF A = {trows[-1][f'A_df_{e.unit_label}']} "
                    f"({trows[-1]['t_s']} s)")
            if V == tm_V[len(tm_V) // 2]:
                _history(out, r, els, [li], v, case, float(V))
        out.summary["time_marching"] = trows
        if trows:
            _nan = lambda x_: float("nan") if x_ is None else x_   # no LCO at that speed: a gap in the curve
            write_curves(out, "lco_tm_vs_df", [x["V"] for x in trows],
                         {f"A [{e.unit_label}]:time marching": [_nan(x[f"A_tm_{e.unit_label}"]) for x in trows],
                          f"A [{e.unit_label}]:describing function": [_nan(x[f"A_df_{e.unit_label}"]) for x in trows]},
                         "LCO amplitude: time marching vs describing function", "V [m/s]",
                         f"A [{e.unit_label}]")
        if plots:
            _plot_df(out, df, e, trows, df0)

    elif mode == "bifurcation" and a0:
        _preload_sweep(out, m, els, rho, v, a0, t_end, dt, integ, probe, plots)

    elif mode == "bifurcation":
        e = els[0]
        Vs = velocity_range(v)
        t0 = time.perf_counter()
        x0b = m.initial_amplitudes(float(Vs[len(Vs) // 2]), rho, _initial(els))
        up = bifurcation_sweep(m, Vs, rho, t_end, x0=x0b, dt=dt, perturb=e.scale)
        down = bifurcation_sweep(m, Vs[::-1], rho, t_end, x0=x0b, dt=dt, perturb=e.scale)
        out.log(f"bifurcation sweeps (up + down, {Vs.size} speeds): {time.perf_counter() - t0:.1f} s")
        a_dn = np.asarray(down["amp"])[::-1]
        from .ext_routes import bifurcation_marks, lco_frequency
        f_dn = lco_frequency(down, flip=True)
        f = e.disp_factor
        marks, bsum = bifurcation_marks(Vs, up, down)
        write_curves(out, "bifurcation", Vs,
                     {f"A [{e.unit_label}]:sweep up": f * np.asarray(up["amp"]),
                      f"A [{e.unit_label}]:sweep down": f * a_dn,
                      "f [Hz]:sweep up": lco_frequency(up), "f [Hz]:sweep down": f_dn, **marks},
                     "Bifurcation diagram (time marching, continuation in V)", "V [m/s]",
                     f"A [{e.unit_label}]", meta={"element": e.name}, no_plot=tuple(marks))
        out.summary["bifurcation"] = {"element": e.name, **bsum}
        if ne > 1:
            out.log(f"  amplitude of the first element ({e.name}) is shown")
    else:
        raise ValueError(f"unknown freeplay mode {mode!r}")


# ======================================================================
# steady angle of attack (alpha0): helpers and the speed sweep
# ======================================================================
def _tail_rms(t, y, frac: float = 0.4) -> float:
    """rms about the mean over the last ``frac`` of the record."""
    sel = np.asarray(t) >= t[-1] - frac * (t[-1] - t[0])
    return float(np.std(np.asarray(y)[sel]))


def _probe_stats(r, b) -> dict:
    """rms displacement and velocity of the probe grid (modal row ``b``) over the last 40 % of the record."""
    return {"rms_displacement": _num(_tail_rms(r.t, r.eta @ b)), "rms_velocity": _num(_tail_rms(r.t, r.etad @ b)),
            "mean_displacement": _num(float(np.mean((r.eta @ b)[r.t >= r.t[-1] - 0.4 * (r.t[-1] - r.t[0])])))}


def _preload_sweep(out, m, els, rho, v, a0, t_end, dt, integ, probe, plots):
    """mode bifurcation with alpha0: one time marching per speed from the steady state of the plant plus the
    initial element deflection (no continuation: a response that dies out is a speed without limit cycle)."""
    e = els[0]
    f = e.disp_factor
    Vs = velocity_range(v)
    gap = max(float(e.scale), 1e-12)
    cols = {k: [] for k in ("A", "rms", "mean", "static", "f", "lco", "pv", "pd")}
    rows = []
    t0 = time.perf_counter()
    for V in Vs:
        V = float(V)
        with np.errstate(all="ignore"):
            r = m.simulate_preloaded(V, rho, np.radians(a0), t_end, dt, amps=_initial(els), integrator=integ)
        li = r.element_lco()
        sel = r.t >= r.t[-1] - 0.2 * (r.t[-1] - r.t[0])
        amp_end = 0.5 * float(np.ptp(r.deltas[sel, 0]))
        alive = (li.kind in ("lco", "irregular", "growing") or r.diverged) and amp_end > 0.05 * gap
        cols["A"].append(f * li.amplitude), cols["rms"].append(f * _tail_rms(r.t, r.deltas[:, 0]))
        cols["mean"].append(f * li.mean), cols["static"].append(f * float(r.delta_static[0]))
        cols["f"].append(li.frequency if alive else np.nan), cols["lco"].append(1.0 if alive else 0.0)
        if probe is not None:
            ps = _probe_stats(r, probe)
            cols["pv"].append(ps["rms_velocity"]), cols["pd"].append(ps["rms_displacement"])
        rows.append({"V": _num(V), "kind": li.kind, "lco": bool(alive), f"A_{e.unit_label}": _num(f * li.amplitude),
                     f"A_end_{e.unit_label}": _num(f * amp_end)})
        out.log(f"  V = {V:7.3f}: {li.kind:9s} {'LCO' if alive else 'no LCO'}  A = {f * li.amplitude:.4g} "
                f"{e.unit_label}, steady {f * float(r.delta_static[0]):.4g}")
    out.log(f"preload sweep (alpha0 = {a0:g} deg, {Vs.size} speeds): {time.perf_counter() - t0:.1f} s")
    alive = np.asarray(cols["lco"]) > 0
    below = np.nonzero(~alive)[0]
    # speed above which no limit cycle is found in the swept range: first speed after the last LCO speed
    u_no = float("nan")
    if alive.any():
        last = int(np.nonzero(alive)[0].max())
        if last < Vs.size - 1:
            u_no = float(Vs[last + 1])
    else:
        u_no = float(Vs[0])
    ce = {f"A [{e.unit_label}]:half peak-to-peak": cols["A"], f"rms [{e.unit_label}]:about the mean": cols["rms"],
          f"mean [{e.unit_label}]:LCO mean": cols["mean"], f"steady [{e.unit_label}]:steady state": cols["static"],
          "f [Hz]:LCO frequency": cols["f"]}
    if probe is not None:
        ce["rms velocity [m/s]:probe"] = cols["pv"]
        ce["rms displacement [m]:probe"] = cols["pd"]
    write_curves(out, "bifurcation", Vs, ce, f"LCO versus speed at a steady angle of attack of {a0:g} deg "
                 "(time marching from the steady state)", "V [m/s]", f"[{e.unit_label}]",
                 meta={"element": e.name, "alpha0_deg": _num(a0)})
    out.summary["bifurcation"] = {"element": e.name, "alpha0_deg": _num(a0), "speeds": rows,
                                  "lco_speeds": [_num(x) for x in Vs[alive]],
                                  "no_lco_speeds": [_num(x) for x in Vs[~alive]], "u_no_lco": _num(u_no)}
    out.log("  speed above which no limit cycle was found: "
            + (f"{u_no:.4g} m/s" if np.isfinite(u_no) else "none in the swept range (LCO up to the last speed)"))


# ======================================================================
# output helpers
# ======================================================================
def _history(out, r, els, infos, v, case, V):
    from . import response as R
    series = {}
    for j, e in enumerate(els):
        series[f"delta_{e.name} [{e.unit_label}]"] = e.disp_factor * r.deltas[:, j]
    units = {k: e.unit_label for e, k in zip(els, series)}
    for j, e in enumerate(els):
        if e.friction > 0:
            k = f"friction_{e.name} [{_force_unit(e)}]"
            series[k], units[k] = r.friction[:, j], _force_unit(e)
    for nm in r.names:
        series[f"eta:{nm}"] = r.dof(nm)
    meta = {"V": V, "elements": [e.name for e in els]}
    write_timehist(out, "lco", r.t, series, f"Nonlinear response at V = {V:.4g} m/s", meta=meta,
                   units=units)
    if not R.anim_enabled(v):
        return
    try:
        li = infos[0]
        w = R.last_cycles(r.t, li.frequency)
        e = els[0]
        R.write_animation(out, "lco", case, r.t[w], r.eta[w], f"Nonlinear response at V = {V:.4g} m/s "
                          "(last cycles)", signal=(f"{e.name} [{e.unit_label}]", e.disp_factor * r.deltas[w, 0]))
    except Exception as exc:                                              # noqa: BLE001
        out.log(f"  animation lco failed: {exc}")


def _law_values(e, x):
    return np.array([float(e.law.moment(xx)) for xx in x])


def _plot_time(out, r, els, V):
    plt = _plt()
    ne = len(els)
    fig, ax = plt.subplots(1, ne + 1, figsize=(4.6 * (ne + 1), 4.0), squeeze=False)
    n = r.t.size
    for j, e in enumerate(els):
        f = e.disp_factor
        d = f * r.deltas[n // 2:, j]
        rate = np.gradient(d, r.t[n // 2:])
        ax[0, j].plot(d, rate, lw=0.8)
        gap = e.info["spec"].get("gap")
        if gap and e.info["spec"]["type"] in ("freeplay", "bilinear", "preloaded"):
            off = e.info["spec"].get("preload") if e.info["spec"]["type"] == "preloaded" else \
                e.info["spec"].get("offset", 0.0)
            ax[0, j].axvspan(off - gap, off + gap, color="0.9")
        ax[0, j].set_xlabel(f"{e.name} [{e.unit_label}]")
        ax[0, j].set_ylabel(f"rate [{e.unit_label}/s]")
        ax[0, j].grid(alpha=0.3)
        ax[0, j].set_title(f"Phase plane, V = {V:.4g} m/s", fontsize=9)
    out.savefig(fig, "phase_plane.png", "Element phase plane")
    fig, ax = plt.subplots(figsize=(5.2, 4.0))
    for j, e in enumerate(els):
        xr = np.max(np.abs(r.deltas[:, j])) * 1.2 or 4 * e.law.scale
        x = np.linspace(-xr, xr, 401)
        line, = ax.plot(e.disp_factor * x, _law_values(e, x), label=e.name)
        if e.friction > 0:                                # the loops of the response
            half = n // 2 if np.ptp(r.deltas[n // 2:, j]) > 0.2 * np.ptp(r.deltas[:, j]) else 0      # decayed: all of it
            dl = r.deltas[half:, j]
            ax.plot(e.disp_factor * dl, _law_values(e, dl) + r.friction[half:, j], lw=1.0, ls="--",
                    color=line.get_color(), label=f"{e.name} with friction (response)")
        ax.plot(e.disp_factor * x, e.K_nom * x, ls=":", lw=0.8, color="0.5")
    ax.set_xlabel(f"relative deflection [{els[0].unit_label}]")
    ax.set_ylabel("restoring force / moment")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)
    ax.set_title("Nonlinear restoring law (dotted: nominal linear spring)", fontsize=9)
    out.savefig(fig, "nonlinear_law.png", "Restoring law of the nonlinear elements")


def _plot_df(out, df, e, rows, df0=None):
    plt = _plt()
    f = e.disp_factor
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for idx in df.branches():
        s = df.stable[idx]
        for a, w in ((ax[0], f * df.A[idx]), (ax[1], df.freq[idx])):
            a.plot(df.V[idx][s], w[s], "o", ms=2.5, color="tab:blue")
            a.plot(df.V[idx][~s], w[~s], "o", ms=2.0, mfc="none", color="tab:red")
    if df0 is not None:
        s = df0.stable
        ax[0].plot(df0.V[s], f * df0.A[s], ".", ms=2, color="0.6", label="DF stable, without friction")
        ax[1].plot(df0.V[s], df0.freq[s], ".", ms=2, color="0.6")
    for r in rows:
        k = f"A_tm_{e.unit_label}"
        if r[k] is not None:
            ax[0].plot(r["V"], r[k], "k^", ms=7)
            if r["f_tm_hz"] is not None and r["kind"] != "decay":
                ax[1].plot(r["V"], r["f_tm_hz"], "k^", ms=7)
    for a in ax:
        for Vx, c in ((df.V_f0, "tab:red"), (df.V_fK, "tab:blue")):
            if np.isfinite(Vx):
                a.axvline(Vx, color=c, ls=":", lw=1)
        a.grid(alpha=0.3)
        a.set_xlabel("V [m/s]")
    ax[0].set_ylabel(f"amplitude of {e.name} [{e.unit_label}]")
    ax[1].set_ylabel("LCO frequency [Hz]")
    ax[0].plot([], [], "o", color="tab:blue", label="DF stable")
    ax[0].plot([], [], "o", mfc="none", color="tab:red", label="DF unstable")
    ax[0].plot([], [], "k^", label="time marching")
    ax[0].legend(fontsize=8)
    fig.suptitle("Nonlinear LCO: describing function vs time marching")
    out.savefig(fig, "lco_bifurcation.png", "LCO amplitude / frequency vs speed")
