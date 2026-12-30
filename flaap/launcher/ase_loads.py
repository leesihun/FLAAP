"""Loads with the control law in the loop: route ``ase``, modes ``force`` and ``matched_filter``.

``force`` is the run of the ``transient`` route (applied nodal forces, store ejection; :mod:`flaap.transient`) with
the actuators, sensors and the control law connected, next to the same run with the controls fixed.
``matched_filter`` is the worst gust of each load (:mod:`flaap.launcher.gust_mf`) of the closed loop, with the peak
of the aircraft with fixed controls in turbulence of the same intensity.

Both need a control law: without one the ``transient`` and ``gust`` routes give the same answer directly.
"""
from __future__ import annotations

from types import SimpleNamespace

import numpy as np

from .ase_routes import (_SHOWN, _extra, _labels, _limit_facts, _limits, _sensor_list, _series_units, _signal_units, _turbulence_level,
                         _vf_summary, act_peaks, act_text, law_facts, limited_by, limited_summary, rate_units, turbulence_stability)
from .runner import Output, _num, _plt, write_timehist

NO_LAW = {
    "force": "mode force needs a control law (feedback gains or control elements); without one use the transient route",
    "matched_filter": "mode matched_filter needs a control law (feedback gains or control elements); without one use "
                      "the matched filter of the gust route",
}

WORST_NONLINEAR = ("the worst gust is that of the linear loop; the peak with the nonlinear elements is the response to this same "
                   "gust (or to the opposite one, where that gives more), not the largest of all gusts")
LIMITED = ("the largest deflection and rate act on the actuator command; the results with these limits stand next to the "
           "linear ones, and the behaviour of the actuator itself stays linear")
WORST_LIMITED = ("the worst gust is that of the linear loop; the peak with the limits is the response to this same gust, not "
                 "the largest of all gusts")
NONLINEAR_LAW = ("the nonlinear elements of the control law act on the changes from trimmed flight, in the results with limits; the "
                 "closed loop next to them, the worst gusts and the flutter speeds use their linear gains")

FORCE_ASSUMPTIONS = (
    "the actuators are linear: their deflection and rate limits are not applied; compare the listed peaks with the "
    "limits of the real actuator",
    "the control law acts on the increments from the trimmed state",
    "the static moments and inertias of the control surfaces are those of the control settings",
)


def _limit_assumptions(ctl, lims) -> list:
    """What the results say about the actuators and the nonlinear elements of the control law."""
    if lims is None:
        return [FORCE_ASSUMPTIONS[0]]
    law = [NONLINEAR_LAW] * bool(getattr(ctl, "nonlinear", ()))
    return [LIMITED if np.any(np.isfinite(lims)) else FORCE_ASSUMPTIONS[0]] + law


def _reduction(a, b):
    return _num(1.0 - b / a) if a else None


def m_force(out: Output, v, ase, ctl, Vs, P, base, plots=True, nle=None, **_):
    """Applied forces / store ejection with the control law, compared with fixed controls."""
    from .. import transient as T
    from ..aero.rfa import RogerRFA
    from ..nonlinear_response import FORCE_PREFIX, PREFIX, ResponseDiverged
    from . import response_elements
    from . import transient_routes as R
    from .ase_elements import FLUTTER_NOTE, SURFACE
    from .transient_spec import store_specs
    case, sysm = P.get("case"), P["sysm"]
    if case is None:
        raise ValueError("mode force needs a structure with nodes: the built-in plants have none")
    if ctl is None:
        raise ValueError(NO_LAW["force"])
    if not isinstance(sysm.rfa, RogerRFA):
        raise ValueError("mode force uses the Roger fit of the unsteady aerodynamics: set rfa roger")
    stores = bool(store_specs(v))
    R.check_store_in_model(v, case, stores)
    control = T.ControlLoop(list(P["direct"]), ase.actuators, ase.sensors, ctl, sysm.M_ctrl,
                            hinges=(ase if nle is None else nle.marched).hinges, effectors=ase.effectors,
                            commands=R.pilot_commands(out, v, ase.actuators))
    aero = any(d["kind"] == "load" and d["method"] == "aero" for d in _sensor_list(v))
    an = R.build_analysis(out, v, base, case, P["table"], sysm, stores=stores, control=control, aero_part=aero)
    lin = an                                              # an: with the elements; lin: each at its outer stiffness
    if nle is not None:
        nl = nle.nl
        an.dt_frequency = nl.w_hi
        lin = an.with_stiffness(nl.stiffness(an.K), nle.springs("outer"))
        an = an.with_elements(nl.elements, nl.steady)
    fixed = an.with_controller(None)
    out.log(f"ase/force: {len(an.loads)} load(s), {len(an.stores)} store(s), V = {an.V:g} m/s, "
            f"rho = {an.rho:.5g} kg/m^3, q = {an.q:.6g} Pa")
    R._describe(out, an)
    warnings: list[str] = []
    store_res = R._store_report(out, an) if an.stores else None
    if store_res is not None and not store_res["basis_converged"]:
        warnings.append("the retained modes do not represent the store mass change within "
                        f"{100 * store_res['tolerance']:g} %: keep more modes")
    t_run = float(v["t_end"]) if v.get("t_end") is not None else lin.default_t_end()
    worst0, _, _ = R._stability(SimpleNamespace(log=lambda *_a: None), lin.with_controller(None), t_run)
    worst1, msg, rinfo = R._stability(out, lin, t_run, nle is not None)
    if msg:
        warnings.append("with the control law " + msg)
    tol = 1e-6 * max(an.omega_max(), 1.0)
    if worst0 > tol >= worst1:
        warnings.append(f"without the control law the aircraft is unstable at V = {an.V:g} m/s: its response with "
                        "fixed controls keeps growing, so its peaks depend on the end time")
        out.log("  note: " + warnings[-1])
    comp = R.completeness(out, an, warnings)

    lims, r2, rl = _limits(v, ase, ctl), None, None
    if nle is None:
        r1 = an.run(t_run, v.get("dt"))
        dt = r1.info["dt"]
    else:
        dt = float(v["dt"]) if v.get("dt") is not None else lin.default_dt(t_run)
        rl = lin.run(t_run, dt)
    try:
        if nle is not None:
            r1 = an.run(t_run, dt)
        if lims is not None:
            r2 = an.with_limits(*lims).run(t_run, dt)
    except ResponseDiverged as exc:
        raise response_elements.diverged(exc) from None
    try:
        r0 = fixed.run(t_run, dt)
    except ResponseDiverged:
        r0 = None
        warnings.append("with fixed controls the response grows without limit: no values for that case")
        out.log("  note: " + warnings[-1])
    for w in r1.info["warnings"]:
        out.log("  warning: " + w)
    warnings += r1.info["warnings"]
    out.log(f"integration: {R.INTEGRATOR}; dt = {r1.info['dt']:.6g} s, t_end = {r1.info['t_end']:.6g} s, "
            f"{r1.info['steps']} steps")

    acts = [a.name for a in ase.actuators]
    rates = [f"{a}_dot" for a in acts]
    signals = [s for s in ase.sensor_names if not s.startswith("sig:")]
    phys = [l for l in r1.labels if not l.startswith(("eta:", "etad:", "etadd:", PREFIX, FORCE_PREFIX)) and l not in acts + rates
            and l not in ase.sensor_names]
    station = [l for l in phys if not l.startswith(("acc:", "disp:", "vel:")) and l != "dnz"]
    order = (station + signals + [l for l in phys if l.startswith("acc:")] + [l for l in phys if l.startswith("disp:")]
             + [l for l in phys if l == "dnz"] + [l for l in phys if l.startswith("vel:")])
    series = {f"F:{n}": r1.u[:, j] for j, n in enumerate(an._inputs()[0])}
    series.update(R.command_series(an, r1))
    for l in order:
        if r0 is not None:
            series[f"{l}:open loop"] = r0.series(l)
        series[f"{l}:closed loop"] = r1.series(l)
        if rl is not None:
            series[f"{l}:closed loop, linear"] = rl.series(l)
        if r2 is not None:
            series[f"{l}:closed loop, limited"] = r2.series(l)
    for l in acts + rates:
        if control.commands and r0 is not None and l in acts:
            series[f"{l}:open loop"] = r0.series(l)              # the pilot command alone
        series[f"{l}:closed loop"] = r1.series(l)
        if r2 is not None:
            series[f"{l}:closed loop, limited"] = r2.series(l)
    for n in an.names:                                        # rotation of the surfaces behind a hinge spring
        if n.endswith(" hinge"):
            for r, tail in ((r0, "open loop"), (r1, "closed loop"), (rl, "closed loop, linear"), (r2, "closed loop, limited")):
                if r is not None:
                    series[f"{n[:-len(' hinge')]}{SURFACE}:{tail}"] = r.series(f"eta:{n}")
    fs, su = {}, {}
    if control.commands and an.n_rigid:                       # free flight: bank angle, sideslip, ...
        from ..maneuver import flight_states
        from .response import state_series, state_units
        su = state_units()
        fs = flight_states(r2 or r1, an.V, an)
        for r, tail in ((r0, "open loop"), (r1, "closed loop"), (r2, "closed loop, limited")):
            if r is not None:
                series.update({f"{lab.split(' ')[0]}:{tail}": x for lab, x in state_series(flight_states(r, an.V, an)).items()})
    base_u = {**su, **{l: R._unit(l) for l in order if R._unit(l)}, **_signal_units(v, ase), **rate_units(ase)}
    units = _series_units(base_u, series)
    for k in series:
        if k not in units:                                    # labels with their own ':' (disp:n21.uz:open loop)
            u = base_u.get(k.rsplit(":", 1)[0]) or R._unit(k)
            if u:
                units[k] = u
    if nle is not None:
        r = r2 or r1
        own = nl.series(r.info["deflection"], r.info["force"], np.stack([rl.series(f"eta:{n}") for n in an.names], axis=1),
                        rl.t, {n: rl.series(c) for n, c in nle.at.items() if c})
        series.update(own)
        units.update(nl.units())
        quiet = max([h.t_last for h in an._all_inputs()[1]] + [0.0])
        gap = R._worst_root(lin.with_stiffness(nl.stiffness(an.K, "gap"), nle.springs("gap")))
        warnings += nl.report(out, an.K, r.t, own, r.info["events"], quiet, gap["max_real_root"])
        nl.gap_root(out, gap["max_real_root"], gap["mode"])
    what = "Store ejection" if an.stores else "Applied forces" if an.loads else "Control commands"
    if control.commands and (an.stores or an.loads):
        what += " and control commands"
    write_timehist(out, "force", r1.t, series, f"{what} with and without the control law, V = {an.V:g} m/s",
                   {"mode": "force", "V": an.V, "q": an.q, "dt": r1.info["dt"],
                    "release_times": r1.info["phase_times"][1:],
                    "loads": "incremental from the trimmed steady state"}, units)

    if v.get("element_stress"):
        from ..stress_history import transient as transient_stress
        out.stage("Element stresses")
        transient_stress(out, v, case, an if r2 is None else an.with_limits(*lims), P["table"], t_run, dt,
                         f"{what} with the control law, V = {an.V:g} m/s", name="with the control law",
                         fixed=None if r0 is None else fixed)

    rec = {}
    for l in order:
        (p0, t0), (p1, t1) = (None, None) if r0 is None else r0.peak(l), r1.peak(l)
        a0 = None if p0 is None else abs(p0)
        rec[l] = {"open": None if p0 is None else _num(a0), "closed": _num(abs(p1)), "reduction": _reduction(a0, abs(p1)),
                  "t_open": None if p0 is None else _num(t0), "t_closed": _num(t1)}
        if rl is not None:
            rec[l]["closed_linear"] = _num(abs(rl.peak(l)[0]))
        if r2 is not None:
            p2, t2 = r2.peak(l)
            rec[l].update(limited=_num(abs(p2)), reduction_limited=_reduction(a0, abs(p2)), t_limited=_num(t2))
    use = {a.name: act_peaks(a, r1.peak(a.name)[0], r1.peak(f"{a.name}_dot")[0]) for a in ase.actuators}
    s = out.summary
    s.update({"integrator": R.INTEGRATOR, "dt": _num(r1.info["dt"]), "t_end": _num(r1.info["t_end"]),
              "steps": r1.info["steps"], "velocity": an.V, "density": _num(an.rho), "dynamic_pressure": _num(an.q)})
    R._decay_keys(out, rinfo, t_run)
    s["max_real_root_open"] = _num(worst0)
    s["force"] = {"V": an.V, "outputs": rec}
    s["actuator_use"] = use
    if r2 is not None:
        lu = r2.info["limits"]
        facts = {a.name: {**act_peaks(a, r2.peak(a.name)[0], r2.peak(f"{a.name}_dot")[0], np.max(np.abs(lu["demand"][:, i]))),
                     "limited_time_share": _num(float(lu["time_share"][i])),
                     "limited_time": _num(float(lu["time_share"][i] * (r2.t[-1] - r2.t[0])))} for i, a in enumerate(ase.actuators)}
        limited_summary(out, ase, ctl, an.V, lims, facts, law_facts(ctl, ase, lu), linear=nle is None)
    R.input_summary(s, an, store_res, comp)
    if fs:
        from .response import lateral_peaks
        lateral_peaks(s, fs)
    s["assumptions"] = [*_limit_assumptions(ctl, lims), *FORCE_ASSUMPTIONS[1:]] + [a for a in R.ASSUMPTIONS if an.stores or "store" not in a]
    if nle is not None:
        s["assumptions"].insert(0, response_elements.ASSUMPTION)
        s["max_real_root_note"] += "; for the model with every nonlinear element at its outer stiffness"
        s["element_flutter_note"] = FLUTTER_NOTE
    if warnings:
        s["warnings"] = warnings
    from .response import add_loads_basis
    add_loads_basis(s, "transient")
    rows = [f"{'output':<28s} {'fixed controls':>15s} {'control law':>13s} {'change':>9s}"
            + (f" {'with limits':>13s} {'change':>9s}" if r2 is not None else "")
            + (f" {'linear':>13s}" if rl is not None else "")]
    for l in order:
        d = rec[l]
        ch = lambda x: f"{0.0 - round(100 * x, 1):+8.1f}%" if x is not None else ""   # noqa: E731
        rows.append(f"{l:<28s} " + (f"{'-':>15s}" if r0 is None else f"{d['open']:15.5e}") + f" {d['closed']:13.5e} {ch(d['reduction']):>9s}"
                    + (f" {d['limited']:13.5e} {ch(d['reduction_limited']):>9s}" if r2 is not None else "")
                    + (f" {d['closed_linear']:13.5e}" if rl is not None else ""))
    out.log("\n".join(rows))
    for a, d in use.items():
        out.log(act_text(next(x for x in ase.actuators if x.name == a), d))
    if plots:
        # one curve per station load: the force summation where the run has both methods
        one = [l for l in station if not (l.endswith(".mdm") and l[:-4] + ".fsm" in station)]
        _figure(out, r1, series, (one + signals)[:6], ase.actuators, None if r2 is None else limited_by(ctl, lims))
        if nle is not None:
            nl.figure(out, own)
    if not an.stores:                       # with a store the flutter speed changes at the release: not given here
        _vf_summary(out, ase, Vs, ctl)


def _figure(out, r, series, labels, acts, by=None):
    plt = _plt()
    kinds = list(dict.fromkeys(a.unit for a in acts))                  # one panel per kind of actuator output
    n = len(labels) + len(kinds)
    fig, axs = plt.subplots(n, 1, sharex=True, figsize=(7.5, 1.7 * n + 0.8), squeeze=False)
    for a, l in zip(axs[:, 0], labels):
        if f"{l}:open loop" in series:
            a.plot(r.t, series[f"{l}:open loop"], lw=1.2, label="fixed controls")
        if f"{l}:closed loop, linear" in series:
            a.plot(r.t, series[f"{l}:closed loop, linear"], lw=1.0, color="0.6", label="control law, linear model")
        a.plot(r.t, series[f"{l}:closed loop"], lw=1.2, label="control law")
        if f"{l}:closed loop, limited" in series:
            a.plot(r.t, series[f"{l}:closed loop, limited"], lw=1.2, ls="--", label=f"control law, {by}")
        a.set_ylabel(l, fontsize=8)
    for a, u in zip(axs[len(labels):, 0], kinds):
        word, _, unit, f = _SHOWN[u]
        for c in (x.name for x in acts if x.unit == u):
            a.plot(r.t, f * series[f"{c}:closed loop"], lw=1.2, label=c)
            if f"{c}:closed loop, limited" in series:
                a.plot(r.t, f * series[f"{c}:closed loop, limited"], lw=1.2, ls="--", label=f"{c}, limited")
        a.set_ylabel(f"{word} [{unit}]" if unit else word, fontsize=8)
    axs[-1, 0].set_xlabel("t [s]")
    for a in axs[:, 0]:
        a.grid(alpha=0.3)
        a.legend(fontsize=7, ncol=2)
        for tr in r.info["phase_times"][1:]:
            a.axvline(tr, color="k", ls=":", lw=0.8)
    fig.suptitle("Response with and without the control law"
                 + (" (dotted: store release)" if len(r.info["phase_times"]) > 1 else ""), fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.985))
    out.savefig(fig, "force_response.png", "Response with and without the control law")


def _quiet(t, u, window) -> float:
    """End of the gust ``u`` [s] from the start of ``window`` (velocity below 1 % of its largest value from there on)."""
    w = np.abs(u[window, 0])
    i = np.nonzero(w > 0.01 * w.max())[0]
    return float(t[window][i[-1]] - t[window][0]) if i.size else 0.0


def m_matched_filter(out: Output, v, ase, ctl, Vs, P, nle=None, plots=True, **_):
    """Worst gust of each load of the closed loop; the peaks with fixed controls next to them."""
    from .. import gust as G
    from ..nonlinear_response import ResponseDiverged
    from .gust_mf import matched_outputs
    from .response_elements import diverged
    if P["table"] is None:
        raise ValueError("mode matched_filter needs gust columns: structure section has none")
    if ctl is None:
        raise ValueError(NO_LAW["matched_filter"])
    V = float(v["velocity"])
    L, us, src = _turbulence_level(v)
    loads, outs = _labels(P, ase)
    outs = [l for l in outs if not l.startswith("sig:")]
    acts = [a.name for a in ase.actuators]
    rates = [f"{a}_dot" for a in acts]
    ss0 = ase.closed_loop(V, None, gust=True, extra_outputs=_extra(outs, ase))
    ss1 = ase.closed_loop(V, ctl, gust=True, extra_outputs=_extra(outs, ase))
    ok, slow = turbulence_stability(ss1, V, L)
    if not ok:
        raise ValueError(f"matched_filter: the system with the control law is unstable at V = {V:g} m/s")
    om = G.turbulence_lines(2.5 * np.max(np.abs(ss1.eig().imag)), V, L)
    open_ok, slow0 = turbulence_stability(ss0, V, L)
    A0 = dict(zip(outs, G.turbulence_from_ss(ss0, V, outs, omega=om, L=L)["Abar"])) if open_ok else {}
    note = ("peak_open = U_sigma A_bar with fixed controls, the largest load of any gust with the same design turbulence energy"
            if open_ok else f"without the control law the aircraft is unstable at V = {V:g} m/s: no peak with fixed controls")
    out.log(f"von Karman turbulence, L = {L:g} m, U_sigma = {us:.4g} m/s ({src})")
    if not open_ok:
        out.log("  note: " + note)
    for key, text in (("open", slow0), ("closed", slow)):
        if text:
            out.summary[f"slow_root_{key}"] = text
            out.log(f"  note: {key} loop: {text}")
    use = {}

    def columns(z, peak, y, labels):
        use[z] = {a.name: act_peaks(a, *(np.max(np.abs(y[:, labels.index(l)])) for l in (a.name, f"{a.name}_dot")))
                  for a in ase.actuators}
        p0 = float(A0[z] * us) if z in A0 else None
        return {"peak_open": _num(p0), "reduction": _reduction(p0, peak) if p0 and z not in acts else None}

    lims, facts, law = _limits(v, ase, ctl), {}, {}

    run = ase if nle is None else nle.marched
    signs = (1.0,) if nle is None else nle.signs
    kept = {}

    def keep(z, r, t, u, window):
        """The elements are reported for the worst gust of the first load, with the actuator limits where they are set."""
        C = ase.closed_loop(V, ctl, gust=True, extra_outputs=_extra(outs, ase) + nle.coordinates(ase))
        kept.update(load=z, t=t[window] - t[window][0], events=r["events"], quiet=_quiet(t, u, window))
        ser = nle.series(ase, r, {"t": t, "y": C.simulate(t, u)[0], "outputs": list(C.outputs)})
        kept["series"] = {k: x[window] for k, x in ser.items()}

    def limited(z, t, u, window):
        """The worst gust of ``z`` with the actuator limits; ``window``: the written part of the record."""
        for sg in signs:
            r = run.limited_response(V, t, sg * u, ctl, *lims, outputs=_extra(outs, ase))
            if nle is not None and not kept:
                keep(z, r, t, sg * u, window)
            r["saturated"] = r["saturated"][window]
            for a, f in _limit_facts(ase, r).items():                     # over all worst gusts: the largest values
                old = facts.setdefault(a, dict(f))
                old.update({k: max(old[k] or 0.0, x or 0.0) for k, x in f.items()})
            for e, f in law_facts(ctl, ase, r).items():
                old = law.setdefault(e, dict(f))
                old.update({k: max(old[k], f[k]) for k in ("input_peak", "output_peak", "time_share") if f[k] is not None})
            yield r

    def nonlinear(z, t, u, window):
        """The worst gust of ``z`` with the nonlinear elements."""
        for sg in signs:
            S = run.marcher(run.closed_loop(V, ctl, gust=True, extra_outputs=_extra(outs, ase)))
            y, _ = S.simulate(t, sg * u)
            r = {"y": y, "outputs": list(S.outputs), **{k: S.info[k] for k in ("deflection", "force", "events")}}
            if lims is None and not kept:
                keep(z, r, t, sg * u, window)
            yield r

    def replay(f):
        """Peak over both directions of the gust, histories for the gust as written."""
        def go(z, t, u, window):
            try:
                rs = list(f(z, t, u, window))
            except ResponseDiverged as exc:
                raise diverged(exc) from None
            j = rs[0]["outputs"].index(z)
            return (max(float(np.max(np.abs(r["y"][:, j]))) for r in rs),
                    {l: rs[0]["y"][:, rs[0]["outputs"].index(l)] for l in outs + rates})
        return go

    replays = {}
    if nle is not None:
        replays["nonlinear"] = replay(nonlinear)
    if lims is not None:
        replays["limited"] = replay(limited)

    res = G.turbulence_from_ss(ss1, V, outs + rates, omega=om, L=L)
    recs = matched_outputs(out, dict(v, turbulence_length=L), ss1, V, us, res, None, set(), None,
                           defaults=loads or list(ase.sensor_names), columns=columns,
                           replays=replays,
                           units={**_signal_units(v, ase), **rate_units(ase)})
    for r in recs:
        if r["peak_open"] is not None:
            out.log(f"  {r['load']}: fixed controls {r['peak_open']:.5g}, control law {r['peak']:.5g}"
                    + (f", with the nonlinear elements {r['peak_nonlinear']:.5g}" if nle is not None else "")
                    + (f", with the {limited_by(ctl, lims)}{' as well' if nle is not None else ''} {r['peak_limited']:.5g}"
                       if lims is not None else ""))
    s = out.summary
    if nle is not None:
        nle.report(out, ase, V, ctl, kept["t"], kept["series"], kept["events"], kept["quiet"], figure=plots)
        s["element_case"] = f"worst gust of {kept['load']}" + (f", with the {limited_by(ctl, lims)}" if lims is not None else "")
    if lims is not None:
        limited_summary(out, ase, ctl, V, lims, facts, law, linear=nle is None)
    s["turbulence_level"] = {"V": V, "L": L, "U_sigma": _num(us), "U_sigma_source": src}
    s["matched_note"] = note
    s["actuator_use"] = {z: {f"{a}_{k}": x for a, d in u.items() for k, x in d.items()} for z, u in use.items()}
    s["assumptions"] = _limit_assumptions(ctl, lims) + [WORST_LIMITED] * (lims is not None)
    if nle is not None:
        from .response_elements import ASSUMPTION
        s["assumptions"] = [ASSUMPTION, WORST_NONLINEAR] + s["assumptions"]
    _vf_summary(out, ase, Vs, ctl, slow_L=L)
