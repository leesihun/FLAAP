"""Launcher routes for the nonlinear and aeroservoelastic extensions.

* ``model freeplay``: control-surface freeplay LCO (:mod:`flaap.nonlinear`):
  describing-function branches, time marching and bifurcation sweeps.
* ``model ase``: actuator + sensors + output feedback on the aeroelastic
  state space (:mod:`flaap.ase`): flutter suppression, loop margins and
  gust-load alleviation.

Both routes run on two built-in plants, chosen with ``structure``:

* ``section``: Vasconcellos (2016) / Conner (1997) pitch-plunge-flap
  typical section (exact Theodorsen RFA); for freeplay the spring sits on
  the flap hinge (``freeplay_dof beta``) or on the pitch (``alpha``), and
  ``section_flap false`` gives the 2-DOF plunge-pitch section;
* ``goland_flap``: Goland wing with a 50-83 % span trailing-edge flap
  (DLM GAFs, Roger RFA with gust columns).

Defaults that depend on the plant (speed ranges, gains, gap size) are
chosen here and written to the log and to ``summary["defaults"]``.
"""
from __future__ import annotations

import time

import numpy as np

from .builder import velocity_range
from .words_spec import label as _label
from .runner import Output, _keep, _num, _plt, jlist, write_curves, write_flutter, write_timehist

SECTION_SENSORS = ("pitch", "pitch_rate", "plunge", "plunge_rate")
GOLAND_SENSORS = ("root_bending", "tip_accel")

PLANT_DEFAULTS = {
    "section": {
        "freeplay": dict(freeplay_deg=1.0, velocities=[0.5, 11.0, 85], t_end=60.0, dt=0.005),
        "ase": dict(velocities=[1.0, 25.0, 241], velocity=12.0, actuator_frequency=15.0,
                    sensors=list(SECTION_SENSORS), feedback_gains=[1.6, 0.16, -18.0, -2.3]),
    },
    "goland_flap": {
        "freeplay": dict(freeplay_deg=0.5, velocities=[130.0, 160.0, 61], t_end=8.0, dt=2e-4),
        "ase": dict(velocities=[40.0, 250.0, 106], velocity=100.0, actuator_frequency=20.0,
                    sensors=["root_bending"], feedback_gains=[-2.0e-6]),
    },
}


def _defaults(out: Output, v: dict, route: str) -> dict:
    """Fill plant-dependent defaults (only for keys the user did not give)."""
    v = dict(v)
    used = {}
    for k, d in PLANT_DEFAULTS[v["structure"]][route].items():
        if k not in v:
            v[k] = d
            used[k] = d
    if used:
        out.log("plant defaults: " + ", ".join(f"{k} = {d}" for k, d in used.items()))
        out.summary["defaults"] = used
    return v


def _as_list(x):
    return list(x) if isinstance(x, (list, tuple)) else [x]


# ======================================================================
# plants
# ======================================================================
def _flag(x, default: bool = True) -> bool:
    if x is None:
        return default
    if isinstance(x, bool):
        return x
    return str(x).strip().lower() not in ("false", "no", "0", "off", "none")


def section_has_flap(v: dict) -> bool:
    """``section_flap`` (default true): the section plant has the trailing-edge flap ``beta``; false = the
    2-DOF plunge-pitch section ``[h, alpha]``."""
    return _flag(v.get("section_flap"), True)


def _section_overrides(v: dict) -> dict:
    """Typical-section parameters given as ``section_*`` keys (anything not given keeps the Vasconcellos value)."""
    kw = {}
    for key, att in (("b", "b"), ("a", "a"), ("c", "c"), ("x_alpha", "x_alpha"), ("x_beta", "x_beta"),
                     ("r_alpha2", "r_alpha2"), ("r_beta2", "r_beta2"), ("span", "span")):
        if f"section_{key}" in v:
            kw[att] = float(v[f"section_{key}"])
    for key, att in (("f_h", "omega_h"), ("f_alpha", "omega_alpha"), ("f_beta", "omega_beta")):
        if f"section_{key}" in v:
            kw[att] = 2 * np.pi * float(v[f"section_{key}"])
    span = kw.get("span", 1.0)
    if "section_mass" in v:
        kw["m_W"] = float(v["section_mass"]) / span
        kw["m_T"] = float(v.get("section_total_mass", v["section_mass"])) / span
    elif "section_total_mass" in v:
        kw["m_T"] = float(v["section_total_mass"]) / span
    if "section_zeta" in v:
        z = [float(x) for x in _as_list(v["section_zeta"])]
        if not section_has_flap(v) and len(z) == 2:
            z.append(0.0)                         # 2-DOF section: no flap damping
        if len(z) != 3:
            raise ValueError("section_zeta needs 3 values: plunge, pitch, flap"
                             + ("" if section_has_flap(v) else " (or 2 without the flap: plunge, pitch)"))
        kw["zeta"] = tuple(z)
    return kw


#: freeplay DOF of the section plant (``freeplay_dof``) -> name of the hinge coordinate
SECTION_FREEPLAY_DOFS = {"beta": "flap hinge", "alpha": "pitch"}


def _section_2dof(sec):
    """Linear system of the plunge-pitch section ``[h, alpha]`` without a flap: the ``[h, alpha]`` block of the
    pitch-plunge-flap structure and of its Theodorsen RFA (the block does not depend on the hinge line)."""
    from dataclasses import replace
    from ..models.typical_section import theodorsen_rfa
    from ..timedomain import AeroelasticSystem
    rfa3 = theodorsen_rfa(sec)
    rfa = replace(rfa3, A=rfa3.A[:, :2, :2].copy(), Ag=None if rfa3.Ag is None else rfa3.Ag[:, :2].copy(),
                  names=["h", "alpha"])
    M, C, K = sec.matrices()
    return AeroelasticSystem(M[:2, :2], K[:2, :2], rfa, C=C[:2, :2])


def _plant(v: dict, flap: str):
    """(system, rho, info) for structure section | goland_flap.

    ``flap='structural'``: hinge as an elastic DOF (freeplay);
    ``flap='control'``: flap as a control input (ASE).
    Section freeplay: ``freeplay_dof`` (beta = flap hinge, default | alpha = pitch) names the coordinate that
    carries the nonlinear spring, ``section_flap false`` drops the flap (2-DOF plunge-pitch section)."""
    if v["structure"] == "section":
        from ..models.typical_section import section_system, vasconcellos2016
        sec = vasconcellos2016(**_section_overrides(v))
        dof = str(v.get("freeplay_dof", "beta")) if flap == "structural" else "beta"
        with_flap = section_has_flap(v) or flap != "structural"
        if dof not in SECTION_FREEPLAY_DOFS:
            raise ValueError(f"freeplay_dof {dof!r}: one of {', '.join(SECTION_FREEPLAY_DOFS)}")
        if dof == "beta" and not with_flap:
            raise ValueError("freeplay_dof beta (flap hinge) needs the flap: remove section_flap false, or put the "
                             "freeplay on the pitch (freeplay_dof alpha)")
        sysm = section_system(sec, flap=flap)[0] if with_flap else _section_2dof(sec)
        # the nominal stiffness of the freeplay coordinate as it is in the plant (the matrices carry the span)
        K_h = float(sysm.K[sysm.names.index(dof), sysm.names.index(dof)]) if flap == "structural" else sec.K_beta
        name = "Vasconcellos/Conner typical section" if with_flap else "plunge-pitch typical section (no flap)"
        info = dict(name=name, hinge=dof, K_h=K_h, sec=sec, flap=with_flap,
                    hinge_label=SECTION_FREEPLAY_DOFS[dof])
        return sysm, float(v.get("density", sec.rho)), info
    from ..models.goland_flap import goland_flap
    zeta = float(v.get("damping") or 0.0)
    g = goland_flap(nmodes=int(v.get("nmodes", 4)), zeta=zeta)
    sysm = g["hinge"] if flap == "structural" else g["ctrl"]
    info = dict(name="Goland wing + 50-83 % span flap", hinge="flap", K_h=g["K_h"], g=g)
    return sysm, float(v.get("density", g["rho"])), info


def _nonlinearity(v: dict, K: float):
    from ..nonlinear import Bilinear, Freeplay, preloaded_freeplay
    d0 = np.radians(float(v["freeplay_deg"]))
    kind = v.get("nonlinearity", "freeplay")
    if kind == "bilinear":
        return Bilinear(K, d0, float(v.get("inner_stiffness_ratio", 0.3)) * K), d0
    if kind == "preloaded":
        return preloaded_freeplay(K, d0, np.radians(float(v.get("preload_deg", 0.0)))), d0
    return Freeplay(K, d0), d0


# ======================================================================
# freeplay
# ======================================================================
def _x0(v, info, d0, sysm):
    amp = np.radians(float(v["initial_deflection_deg"])) if "initial_deflection_deg" in v else 3.0 * d0
    x0 = {"delta": amp}
    if info["hinge"] == "flap" and "mode2" in sysm.names:
        x0["mode2"] = 1e-3                    # seed the torsion mode as in the validation case
    return x0


def _flap_case(v: dict, info: dict):
    """A launcher :class:`Case` for the Goland-flap plant (modal model, aero mesh, structural + flap aero
    modes), so the shared mode / mesh writers and the 3-D deformation animation can be used."""
    from .builder import Case
    g = info["g"]
    names = [f"mode{i + 1}" for i in range(g["modal"].nmodes)]          # structural; flap = control mode
    return Case(values=v, modal=g["modal"], mesh=g["mesh"], modes=g["aero"].modes, bref=g["aero"].bref,
                mach=0.0, names=names, controls=["flap"])


def _plant_case(out: Output, v: dict, info: dict):
    """Goland-flap plant: Case + modes.txt / aero_mesh.txt (Studio 3-D view); None for the section."""
    if "g" not in info:
        return None
    from .runner import write_aero_mesh, write_modes
    try:
        case = _flap_case(v, info)
        write_modes(out, case)
        write_aero_mesh(out, case)
        return case
    except Exception as e:                                               # noqa: BLE001
        out.log(f"  3-D plant model not written: {e}")
        return None


def _write_history(out: Output, r, name: str, d0: float, title: str, v=None, info=None, case=None):
    """Time history (``hinge [deg]`` + the structural coordinates; ``eta:<name>`` for the 3-D Goland-flap
    plant so viewers can deform the wing) and, when enabled, an animation of the last cycles."""
    from . import response as R
    series = {"hinge [deg]": np.degrees(r.delta)}
    hinge = info.get("hinge") if info else None
    for nm in r.names:
        if case is not None:
            series[f"eta:{nm}"] = r.dof(nm)
        elif (nm != hinge) if hinge else nm not in ("beta", "flap"):   # the freeplay coordinate is 'hinge [deg]'
            series[f"{nm}"] = r.dof(nm)
    from .signal_units import coordinate_units
    units = {"hinge [deg]": "deg"}
    if case is not None:
        units.update(coordinate_units(case))
    else:                                       # typical section: plunge h in m, pitch alpha / flap beta in rad
        units.update({k: u for k, u in (("h", "m"), ("alpha", "rad"), ("beta", "rad")) if k in series})
    write_timehist(out, name, r.t, series, title, meta={"V": r.V, "delta0_deg": np.degrees(d0)}, units=units)
    if v is None or not R.anim_enabled(v):
        return
    try:
        li = r.lco()
        w = R.last_cycles(r.t, li.frequency)
        sig = ("hinge [deg]", np.degrees(r.delta[w]))
        if case is not None:
            R.write_animation(out, name, case, r.t[w], r.eta[w], f"{title} (last cycles)", signal=sig)
        elif info is not None and "sec" in info:
            R.write_section_animation(out, name, info["sec"], r.t[w], r.dof("h")[w], r.dof("alpha")[w],
                                      r.dof("beta")[w] if "beta" in r.names else None,
                                      f"{title} (last cycles)", signal=sig)
    except Exception as e:                                               # noqa: BLE001
        out.log(f"  animation {name} failed: {e}")


def _check_time_grid(t_end: float, dt: float) -> None:
    """Refuse a time step that leaves fewer than 2 steps in the record (the same sentence as the preflight)."""
    from ..nonlinear import time_grid_problem
    bad = time_grid_problem(t_end, dt)
    if bad:
        raise ValueError(bad[1])


FLAP_RMS_NOTE = ("flap_rel_rms_deg = rms of the flap rotation beta relative to the wing (the hinge angle); "
                 "flap_abs_rms_deg = rms of the flap rotation relative to the free stream, alpha + beta; both with "
                 "the mean removed, over the last 40 % of the record")


def _flap_rms(r, info) -> dict:
    """rms [deg] of the flap rotation relative to the wing (beta) and of its absolute rotation (alpha + beta) over
    the window of the LCO analysis (last 40 % of the record, mean removed); {} when the plant has no flap."""
    if "sec" not in info or "beta" not in r.names or "alpha" not in r.names or r.t.size < 2:
        return {}
    sel = r.t >= r.t[-1] - 0.4 * (r.t[-1] - r.t[0])
    b = r.dof("beta")[sel]
    ab = b + r.dof("alpha")[sel]
    rms = lambda y: float(np.sqrt(np.mean((y - y.mean()) ** 2)))
    return {"flap_rel_rms_deg": _num(np.degrees(rms(b))), "flap_abs_rms_deg": _num(np.degrees(rms(ab)))}


def route_freeplay(out: Output, v: dict, base):
    from ..nonlinear import NonlinearAeroelastic, bifurcation_sweep, describing_function_lco
    if v.get("structure", "section") not in ("section", "goland_flap"):          # any builder structure
        from .nonlinear_routes import route_freeplay_general
        return route_freeplay_general(out, v, base)
    v = _defaults(out, v, "freeplay")
    out.stage("Plant model")
    sysm, rho, info = _plant(v, "structural")
    nl, d0 = _nonlinearity(v, info["K_h"])
    m = NonlinearAeroelastic(sysm, info["hinge"], nl)
    _keep(out, "freeplay", (m, rho, v))                                  # for the export key
    out.log(f"plant: {info['name']}; hinge '{info['hinge']}', K_h = {info['K_h']:.5g} N m/rad, rho = {rho}")
    out.log(f"nonlinearity: {nl!r}")
    out.summary.update({"plant": info["name"], "rho": rho, "nonlinearity": repr(nl),
                        "delta0_deg": float(v["freeplay_deg"]), "K_h": info["K_h"]})
    if info.get("hinge") != "beta" and "sec" in info:          # pitch freeplay of the section (freeplay_dof alpha)
        out.summary["freeplay_dof"] = info["hinge"]
    flap_rms = "sec" in info and info.get("flap", True)
    t_end, dt = float(v["t_end"]), float(v["dt"])
    if v["mode"] != "describing_function" or "tm_velocities" in v:
        _check_time_grid(t_end, dt)
    x0 = _x0(v, info, d0, sysm)
    mode = v["mode"]
    plots = v.get("plots", True)
    case = _plant_case(out, v, info)

    out.stage("Limit-cycle analysis")
    from .nonlinear_spec import lco_harmonics
    nh = lco_harmonics(v, nl.is_odd)
    if mode == "describing_function" and (nh > 1 or not nl.is_odd):
        from dataclasses import replace

        from ..harmonic_balance import as_multi
        from .harmonic_routes import run as harmonic_run
        mm = as_multi(m)
        mm.elements = [replace(e, name=info["hinge"]) for e in mm.elements]
        harmonic_run(out, mm, rho, v, nh, 0.0, t_end, dt, "RK45" if nl.piecewise_linear else "LSODA", [x0["delta"]],
                     lambda r, infos, V: _write_history(out, r, "lco", d0, f"Freeplay LCO at V = {V:.3g} m/s", v, info,
                                                        case),
                     extra_row=(lambda r: _flap_rms(r, info)) if flap_rms else None)
        if flap_rms and out.summary.get("time_marching"):
            out.summary["flap_rms_note"] = FLAP_RMS_NOTE

    elif mode == "describing_function":
        t0 = time.perf_counter()
        Vs = velocity_range(v)
        df = describing_function_lco(m, rho, Vs)
        out.log(f"describing function over {Vs.size} speeds: {time.perf_counter() - t0:.1f} s")
        st = np.nonzero(df.stable)[0]
        V_fold = float(min(df.V[i] for i in st)) if st.size else float("nan")
        out.summary.update({"V_f_linear": _num(df.V_fK), "V_f0": _num(df.V_f0), "V_fold": _num(V_fold)})
        if not np.isfinite(V_fold):
            from .nonlinear_spec import lco_note
            out.summary["lco_note"] = lco_note(df.V_f0, df.V_fK, float(Vs[0]), float(Vs[-1]))
            out.log("  " + out.summary["lco_note"])
        out.log(f"V_f(K_h) = {df.V_fK:.4g} m/s, V_f(K=0) = {df.V_f0:.4g} m/s, stable LCO from {V_fold:.4g} m/s")
        rng, rtxt = lco_ranges(df, Vs, 1.0 / d0, "delta0")
        out.summary["lco_ranges"] = rng
        out.summary["lco_ranges_note"] = rtxt
        out.log("  " + rtxt)
        # amplitude / frequency versus V on the sweep grid (null where no branch)
        nmax = max([df.amplitude(V, False).size for V in Vs] + [1])
        cur = {}
        for lab, only in (("stable", True), ("all", False)):
            amps = [df.amplitude(V, only) for V in Vs]
            frq = [df.frequency(V, only) for V in Vs]
            for j in range(nmax if lab == "all" else max([a.size for a in amps] + [1])):
                cur[f"A/delta0:{lab} {j + 1}"] = [a[j] / d0 if a.size > j else np.nan for a in amps]
                cur[f"f [Hz]:{lab} {j + 1}"] = [w[j] / (2 * np.pi) if w.size > j else np.nan for w in frq]
        out.data("curves_lco_df", {"x": jlist(Vs, 6), "curves": {k: jlist(c, 6) for k, c in cur.items()},
                                        "xlabel": "V [m/s]", "ylabel": "A/delta0", "logy": False,
                                        "meta": {"V_f_linear": _num(df.V_fK), "V_f0": _num(df.V_f0),
                                                 "V_fold": _num(V_fold)}},
                 "curves", "Describing-function LCO amplitude and frequency")
        # time-marching check at a few speeds inside the stable band
        tm_V = _as_list(v["tm_velocities"]) if "tm_velocities" in v else (
            list(np.linspace(V_fold, min(df.V_fK, Vs[-1]), 5)[1:-1]) if np.isfinite(V_fold) else [])
        rows = []
        for V in tm_V:
            t0 = time.perf_counter()
            r = m.simulate(float(V), rho, t_end, x0=x0, dt=dt)
            li = r.lco()
            a_df, w_df = df.amplitude(float(V)), df.frequency(float(V))
            rows.append({"V": _num(V), "A_tm_deg": _num(np.degrees(li.amplitude)),
                         "A1_tm_deg": _num(np.degrees(li.amplitude_h1)), "kind": li.kind,
                         "f_tm_hz": _num(li.frequency),
                         "A_df_deg": _num(np.degrees(a_df.max())) if a_df.size else None,
                         "f_df_hz": _num(w_df[np.argmax(a_df)] / (2 * np.pi)) if a_df.size else None,
                         "t_s": round(time.perf_counter() - t0, 2)})
            if flap_rms:
                rows[-1].update(_flap_rms(r, info))
            out.log(f"  V = {V:7.3f}: time marching {li.kind}, A = {rows[-1]['A_tm_deg']} deg, "
                    f"f = {rows[-1]['f_tm_hz']} Hz | DF A = {rows[-1]['A_df_deg']} deg ({rows[-1]['t_s']} s)")
            if r.diverged:
                out.log(f"    the response diverged: march stopped at t = {r.t_stop:.4g} s")
            if V == tm_V[len(tm_V) // 2]:
                _write_history(out, r, "lco", d0, f"Freeplay LCO at V = {V:.3g} m/s", v, info, case)
        out.summary["time_marching"] = rows
        if rows and flap_rms:
            out.summary["flap_rms_note"] = FLAP_RMS_NOTE
        if rows:
            _nan = lambda x_: float("nan") if x_ is None else x_   # no LCO at that speed: a gap in the curve
            write_curves(out, "lco_tm_vs_df", [r_["V"] for r_ in rows],
                         {"A [deg]:time marching": [_nan(r_["A_tm_deg"]) for r_ in rows],
                          "A [deg]:describing function": [_nan(r_["A_df_deg"]) for r_ in rows]},
                         "LCO amplitude: time marching vs describing function", "V [m/s]", "A [deg]")
        if plots:
            _plot_df(out, df, d0, rows)

    elif mode == "time":
        V = float(v["velocity"])
        r = m.simulate(V, rho, t_end, x0=x0, dt=dt)
        li = r.lco()
        out.summary["lco"] = {"V": V, "kind": li.kind, "amplitude_deg": _num(np.degrees(li.amplitude)),
                              "amplitude_h1_deg": _num(np.degrees(li.amplitude_h1)),
                              "mean_deg": _num(np.degrees(li.mean)), "freq_hz": _num(li.frequency),
                              "growth": _num(li.growth), "switches": int(r.nswitch), "status": r.status}
        if r.diverged:
            out.summary["lco"]["t_stop_s"] = _num(r.t_stop)
            out.summary["lco"]["status_note"] = (
                f"the response diverged: the hinge rotation passed {NonlinearAeroelastic.DIVERGE:.0e} x the "
                f"half-gap at t = {r.t_stop:.4g} s and the march was stopped there")
        if flap_rms:
            out.summary["lco"].update(_flap_rms(r, info))
            out.summary["flap_rms_note"] = FLAP_RMS_NOTE
        out.log(f"V = {V}: {li.kind}, A = {np.degrees(li.amplitude):.4g} deg, f = {li.frequency:.4g} Hz, "
                f"{r.nswitch} gap crossings" + (f"; diverged, stopped at t = {r.t_stop:.4g} s" if r.diverged else ""))
        _write_history(out, r, "lco", d0, f"Freeplay response at V = {V:.4g} m/s", v, info, case)
        if plots:
            plt = _plt()
            fig, ax = plt.subplots(figsize=(5, 4.2))
            n = r.t.size
            ax.plot(np.degrees(r.delta[n // 2:]), np.degrees(r.etad[n // 2:, r.names.index(info["hinge"])]
                                                            if info["hinge"] in r.names else np.gradient(r.delta[n // 2:], r.t[n // 2:])),
                    lw=0.8)
            ax.axvspan(-np.degrees(d0), np.degrees(d0), color="0.9")
            hl = "pitch" if info["hinge"] == "alpha" else "hinge"
            ax.set_xlabel(f"{hl} rotation [deg]"); ax.set_ylabel(f"{hl} rate [deg/s]"); ax.grid(alpha=0.3)
            ax.set_title(f"Phase plane, V = {V:.4g} m/s (second half)")
            out.savefig(fig, "phase_plane.png", "Hinge phase plane")

    elif mode == "bifurcation":
        Vs = velocity_range(v)
        t0 = time.perf_counter()
        up = bifurcation_sweep(m, Vs, rho, t_end, x0=x0, dt=dt)
        down = bifurcation_sweep(m, Vs[::-1], rho, t_end, x0=x0, dt=dt)
        out.log(f"bifurcation sweeps (up + down, {Vs.size} speeds): {time.perf_counter() - t0:.1f} s")
        a_dn = np.asarray(down["amp"])[::-1]
        f_dn = lco_frequency(down, flip=True)
        marks, bsum = bifurcation_marks(Vs, up, down)
        write_curves(out, "bifurcation", Vs,
                     {"A [deg]:sweep up": np.degrees(up["amp"]), "A [deg]:sweep down": np.degrees(a_dn),
                      "f [Hz]:sweep up": lco_frequency(up), "f [Hz]:sweep down": f_dn, **marks},
                     "Bifurcation diagram (time marching, continuation in V)", "V [m/s]", "A [deg]",
                     no_plot=tuple(marks))
        out.summary["bifurcation"] = bsum
    else:
        raise ValueError(f"unknown freeplay mode {mode!r}")


def _plot_df(out: Output, df, d0, rows):
    plt = _plt()
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for idx in df.branches():
        s = df.stable[idx]
        A = df.A[idx] / d0
        for a, w, key in ((ax[0], A, "A"), (ax[1], df.freq[idx], "f")):
            a.plot(df.V[idx][s], w[s], "o", ms=2.5, color="tab:blue")
            a.plot(df.V[idx][~s], w[~s], "o", ms=2.0, mfc="none", color="tab:red")
    for r in rows:
        if r["A_tm_deg"] is not None:
            ax[0].plot(r["V"], np.radians(r["A_tm_deg"]) / d0, "k^", ms=7)
            if r["f_tm_hz"] is not None:
                ax[1].plot(r["V"], r["f_tm_hz"], "k^", ms=7)
    for a in ax:
        for Vx, c in ((df.V_f0, "tab:red"), (df.V_fK, "tab:blue")):
            if np.isfinite(Vx):
                a.axvline(Vx, color=c, ls=":", lw=1)
        a.grid(alpha=0.3); a.set_xlabel("V [m/s]")
    ax[0].set_ylabel("hinge amplitude A / delta0"); ax[1].set_ylabel("LCO frequency [Hz]")
    ax[0].plot([], [], "o", color="tab:blue", label="DF stable"); ax[0].plot([], [], "o", mfc="none", color="tab:red",
                                                                           label="DF unstable")
    ax[0].plot([], [], "k^", label="time marching"); ax[0].legend(fontsize=8)
    fig.suptitle("Freeplay LCO: describing function vs time marching")
    out.savefig(fig, "lco_bifurcation.png", "LCO amplitude / frequency vs speed")


# ======================================================================
# ASE
# ======================================================================
def _ase_model(out: Output, v: dict):
    from ..ase import ASEModel, Actuator, Sensor, gain
    sysm, rho, info = _plant(v, "control")
    sensors = [str(s) for s in _as_list(v["sensors"])]
    K = np.atleast_1d(np.asarray(v["feedback_gains"], float))
    if K.size != len(sensors):
        raise ValueError(f"feedback_gains has {K.size} values for {len(sensors)} sensors ({', '.join(sensors)})")
    wa = 2 * np.pi * float(v["actuator_frequency"])
    za = float(v.get("actuator_damping", 0.7))
    if v["structure"] == "section":
        act = Actuator.second_order("beta", wa, za)
        lib = {"pitch": Sensor("pitch", [0.0, 1.0], "disp"), "pitch_rate": Sensor("pitch_rate", [0.0, 1.0], "rate"),
               "plunge": Sensor("plunge", [1.0, 0.0], "disp"), "plunge_rate": Sensor("plunge_rate", [1.0, 0.0], "rate")}
        cmd = "beta_cmd"
    else:
        from ..ase import beam_sensor
        from ..loads import MonitorStation, modal_load_matrices, station_output_group
        from ..models.goland import SPAN, X_EA
        g = info["g"]
        st = [MonitorStation("root", [0.0, 0.01, 0.0], [0.0, 1.0, 0.0], ("Fz", "Mx", "My"))]
        station_output_group(sysm, g["table"], g["mesh"], g["modal"], st, "fsm")
        Tk = modal_load_matrices(g["modal"], st[0])[1][:, :sysm.ns]
        act = Actuator.second_order("flap", wa, za)
        lib = {"root_bending": Sensor("root_bending", Tk[1], "disp"),
               "tip_accel": beam_sensor(g["modal"], X_EA, 0.95 * SPAN, X_EA, "acc", "tip_accel")}
        cmd = "flap_cmd"
    bad = [s for s in sensors if s not in lib]
    if bad:
        raise ValueError(f"unknown sensor(s) {bad} for structure {v['structure']}; choose from {list(lib)}")
    ase = ASEModel(sysm, [act], [lib[s] for s in sensors], rho)
    Kc = gain(K[None, :], sensors, cmd)
    out.log(f"plant: {info['name']}; actuator {v['actuator_frequency']} Hz / zeta {za}; "
            f"{cmd} = K y, y = [{', '.join(sensors)}], K = {K.tolist()}")
    out.summary.update({"plant": info["name"], "rho": rho, "sensors": sensors, "feedback_gains": K.tolist(),
                        "actuator_hz": float(v["actuator_frequency"])})
    terms = " ".join(f"{'-' if g < 0 else '+'} {abs(g):.6g} x {s}" for g, s in zip(K, sensors) if g != 0.0)
    active = bool(np.any(K != 0.0))
    out.summary["control_law"] = (f"{cmd} = " + (terms[2:] if terms.startswith("+ ") else terms.replace("- ", "-", 1))
                                  if active else f"{cmd} = 0 (every gain of feedback_gains is 0)")
    out.summary["control_law_active"] = active
    if not active:
        out.summary["control_law_note"] = (
            f"every feedback gain is 0: the command {cmd} is zero and the control surface stays at its reference, "
            "so the closed loop is the open loop (closed-loop flutter speed equals the open-loop one, increase 0); "
            "a gain of 0.0 is a value, not a missing one")
    else:
        out.summary["control_law_note"] = (
            f"static output feedback, u = {cmd} acts on the control surface through the actuator "
            f"({float(v['actuator_frequency']):g} Hz second order); gains in command per unit of the sensor signal, "
            f"sensors {', '.join(sensors)}")
    _keep(out, "ase", (ase, Kc, sysm, rho, v))                           # for the export key
    return ase, Kc, sysm, rho, info


def _ase_flutter_mode(out: Output, v: dict, ase, controller, Vf, key: str, title: str, info: dict):
    """Eigenvector of the open / closed-loop state matrix at the flutter speed: summary
    ``flutter_mode_<key>`` (h/b, alpha, beta amplitude and phase relative to the largest) and, for the
    typical section, ``figures/anim_flutter_mode_<key>.gif`` (one cycle of the airfoil motion)."""
    from . import response as R
    if not np.isfinite(Vf):
        out.log(f"  {title}: no flutter in the speed range, no mode to show")
        return
    cl = ase.closed_loop(float(Vf), controller, gust=False, extra_outputs=[])
    lam, vec = np.linalg.eig(cl.A)
    up = np.nonzero(lam.imag >= -1e-9 * np.maximum(np.abs(lam), 1.0))[0]
    i = up[np.argmax(lam[up].real)]                  # the root that crosses at V_f (flutter or divergence)
    p, x = lam[i], vec[:, i]
    st = list(cl.states)
    sec = info.get("sec")
    b = float(sec.b) if sec is not None else float(ase.system.bref)

    def comp(name, scale=1.0):
        return x[st.index(name)] / scale if name in st else 0j

    dofs = {"h/b": comp("eta:h", b), "alpha": comp("eta:alpha"),
            "beta": comp(f"act:{ase.actuators[0].name}.1") if ase.actuators else 0j}
    ref = max(dofs.values(), key=abs)
    if abs(ref) == 0:
        return
    rot = ref / abs(ref)
    dofs = {k: c / rot for k, c in dofs.items()}
    amax = max(abs(c) for c in dofs.values())
    w = abs(p.imag)
    static = w < 1e-3 * max(abs(p), 1.0)
    out.summary[f"flutter_mode_{key}"] = {
        "V": _num(Vf), "freq_hz": _num(w / (2 * np.pi)), "kind": "divergence" if static else "flutter",
        **{k: {"amp": _num(abs(c) / amax), "phase_deg": _num(round(float(np.degrees(np.angle(c))), 1))}
           for k, c in dofs.items()}}
    if sec is None or not R.anim_enabled(v):
        return
    th = np.linspace(0, 2 * np.pi, 49)
    if static:                                       # divergence: show the static shape growing and back
        t, e = th / (2 * np.pi), np.sin(th) + 0j
        what = "divergence mode (static, shown oscillating)"
    else:
        t, e = th / w, np.exp(1j * th)
        what = f"f = {w / (2 * np.pi):.3g} Hz"
    h = np.real(dofs["h/b"] * b * e)
    al = np.real(dofs["alpha"] * e)
    be = np.real(dofs["beta"] * e)
    # display amplitude: largest rotation 10 deg, plunge at most 0.3 b (the eigenvector has no absolute size)
    rot = np.max(np.abs(al)) + np.max(np.abs(be))
    s = min(np.radians(10) / rot if rot > 0 else np.inf, 0.3 * b / np.max(np.abs(h)) if np.any(h) else np.inf)
    s = 1.0 if not np.isfinite(s) else s
    h, al, be = s * h, s * al, s * be
    try:
        R.write_section_animation(out, f"flutter_mode_{key}", sec, t, h, al, be,
                                  f"{title}: V = {Vf:.4g} m/s, {what}",
                                  signal=("alpha [deg] (normalised mode)", np.degrees(al)), nframes=48)
    except Exception as e_:                                              # noqa: BLE001
        out.log(f"  animation flutter_mode_{key} failed: {e_}")


def vf_comparison(vo, vc, kind_open, kind_closed):
    """``(increase, sentence)`` of the open / closed loop instability speeds. A flutter speed and a divergence
    speed are different things, so the increase is given only when both loops lose stability the same way
    (or the kind of one is not known); between unlike kinds the increase is None and the sentence names each."""
    both = bool(np.isfinite(vo) and np.isfinite(vc))
    start = [k == "unstable-at-start" for k in (kind_open, kind_closed)]
    if any(start) and both:                  # an onset below the sweep is not a speed to compare with
        def say(lp, k, x):
            return (f"{lp} loop unstable already at the first speed {x:.4g} m/s" if k == "unstable-at-start"
                    else f"{lp} loop {k or 'instability'} at {x:.4g} m/s")
        return None, f"{say('open', kind_open, vo)}, {say('closed', kind_closed, vc)} (no increase is given)"
    unlike = bool(kind_open and kind_closed and kind_open != kind_closed)
    if unlike and both:
        return None, (f"open loop {kind_open} at {vo:.4g} m/s, closed loop {kind_closed} at {vc:.4g} m/s "
                      f"(different kinds of instability: no increase is given)")
    inc = vc / vo - 1 if both and vo > 0 else None
    kind = kind_open or kind_closed or "flutter"
    def f(x):
        return f"{x:.4g} m/s" if np.isfinite(x) else "none in the sweep"
    txt = f"{kind} speed: open loop {f(vo)}, closed loop {f(vc)}"
    return inc, txt + (f" ({100 * inc:+.1f} %)" if inc is not None else "")


def _vf_increase(out: Output, vo, vc, r_ol, r_cl):
    """Writes ``increase`` (None between unlike kinds, with ``increase_note``) and returns the log sentence."""
    ko = getattr(r_ol.critical(), "kind", None) if r_ol is not None else None
    kc = getattr(r_cl.critical(), "kind", None) if r_cl is not None else None
    inc, txt = vf_comparison(vo, vc, ko, kc)
    out.summary["increase"] = None if inc is None else _num(inc)
    if inc is None and "unstable-at-start" in (ko, kc) and np.isfinite(vo) and np.isfinite(vc):
        out.summary["increase_note"] = ("No increase: " + txt[0].lower() + txt[1:] + ".").replace(
            " (no increase is given).", ": the onset lies below the sweep.")
    elif inc is None and ko and kc and ko != kc and np.isfinite(vo) and np.isfinite(vc):
        out.summary["increase_note"] = (f"No increase: the open loop loses stability by {ko} and the closed loop "
                                        f"by {kc}, and a flutter speed cannot be compared with a divergence speed.")
    return txt


def _vf_criterion(out: Output, r_ol, r_cl) -> None:
    """``V_f_criterion`` and ``V_f_open_kind`` / ``V_f_closed_kind``: V_f_open / V_f_closed is the lowest speed at
    which any root of the (closed-loop) state matrix has a non-negative real part (bisection); the V-g table of
    each loop is the tracked structural branches with that onset added when the tracking misses it."""
    s = out.summary
    s["V_f_criterion"] = ("V_f_open / V_f_closed = lowest speed at which any root of the state matrix (structure, "
                          "actuator, controller and aerodynamic lag states) has a non-negative real part, found by "
                          "bisection; the same speed is the first instability of flutter_open.txt / "
                          "flutter_closed.txt (a point with source state-space when the branch tracking of the "
                          "structural roots does not see it, e.g. a real root of a closed-loop divergence); "
                          "the crossing speeds of the tables are interpolated on the velocity grid, so they agree "
                          "with V_f_* to the grid step")
    for key, r in (("open", r_ol), ("closed", r_cl)):
        c = r.critical()
        if c is not None:
            s[f"V_f_{key}_kind"] = c.kind


def lco_ranges(df, Vs, scale: float = 1.0, unit: str = "") -> tuple[list, str]:
    """Speed ranges of the describing-function result in which a stable limit cycle exists, from the swept speeds:
    a list of ``{V_from, V_to, from_is_sweep_start, to_is_sweep_end, A_from, A_to, f_from_hz, f_to_hz, A_unit}``
    (amplitude and frequency of the largest stable cycle at the two ends; ``from_is_sweep_start`` true means the
    cycle already exists at the first swept speed, so the onset lies below the range, ``to_is_sweep_end`` that it
    still exists at the last one) and one sentence for the result page.  ``([], sentence)`` when there is none."""
    Vs = [float(x) for x in Vs]
    have = []
    for V in Vs:
        a = df.amplitude(V, True)
        have.append((float(a.max()) * scale, float(df.frequency(V, True)[int(np.argmax(a))]) / (2 * np.pi))
                    if a.size else None)
    runs, i = [], 0
    while i < len(Vs):
        if have[i] is None:
            i += 1
            continue
        j = i
        while j + 1 < len(Vs) and have[j + 1] is not None:
            j += 1
        runs.append({"V_from": _num(Vs[i]), "V_to": _num(Vs[j]), "from_is_sweep_start": bool(i == 0),
                     "to_is_sweep_end": bool(j == len(Vs) - 1), "A_from": _num(have[i][0]), "A_to": _num(have[j][0]),
                     "f_from_hz": _num(have[i][1]), "f_to_hz": _num(have[j][1]), "A_unit": unit})
        i = j + 1
    if not runs:
        return [], "no stable limit cycle at any swept speed"
    txt = []
    for r in runs:
        t = f"a stable limit cycle exists from {r['V_from']:g} to {r['V_to']:g} m/s"
        if r["from_is_sweep_start"]:
            t += f" (the lower end is the first swept speed: the onset lies below {r['V_from']:g} m/s - start the sweep lower)"
        if r["to_is_sweep_end"]:
            t += " (and it still exists at the last swept speed)"
        t += (f"; amplitude {r['A_from']:.4g} -> {r['A_to']:.4g} {unit}, frequency {r['f_from_hz']:.4g} -> "
              f"{r['f_to_hz']:.4g} Hz")
        txt.append(t)
    return runs, "; ".join(txt)[0].upper() + "; ".join(txt)[1:] + "."


def lco_frequency(res: dict, flip: bool = False) -> np.ndarray:
    """LCO frequency [Hz] of a :func:`flaap.nonlinear.bifurcation_sweep` result with ``nan`` (written as ``none``)
    at every speed whose response decays: a frequency read from a decayed motion is that of round-off, not of a
    limit cycle.  ``flip`` returns it in the opposite speed order (the downward sweep)."""
    f = np.array(res["freq"], float)
    dec = np.array([k == "decay" for k in res["kind"]]) | ~(np.asarray(res["amp"], float) > 0)
    f[dec] = np.nan
    return f[::-1] if flip else f


def bifurcation_marks(Vs, up, down) -> tuple[dict, dict]:
    """Marker columns and summary entries of a bifurcation sweep: ``diverged:sweep up`` / ``:sweep down`` (1 where the
    response of that speed was still growing at the end of the run, so its amplitude and frequency are not
    an LCO) for the curves table, and the summary keys ``first_lco_up`` (+ ``first_lco_is_first_speed`` and a
    note), ``diverged_up`` / ``diverged_down`` (speeds in m/s) and ``kinds_up`` / ``kinds_down``."""
    Vs = [float(x) for x in Vs]
    ku, kd = list(up["kind"]), list(down["kind"])[::-1]
    ku = ["growing" if (not np.isfinite(a) and k != "growing") else k for k, a in zip(ku, up["amp"])]
    kd = ["growing" if (not np.isfinite(a) and k != "growing") else k
          for k, a in zip(kd, np.asarray(down["amp"])[::-1])]
    cols = {"diverged:sweep up": [1 if k == "growing" else 0 for k in ku],
            "diverged:sweep down": [1 if k == "growing" else 0 for k in kd]}
    lco = [V for V, k in zip(Vs, ku) if k == "lco"]
    s = {"first_lco_up": lco[0] if lco else None,
         "first_lco_is_first_speed": bool(lco and lco[0] == Vs[0]),
         "diverged_up": [V for V, k in zip(Vs, ku) if k == "growing"],
         "diverged_down": [V for V, k in zip(Vs, kd) if k == "growing"],
         "kinds_up": ku, "kinds_down": kd}
    notes = ["first_lco_up = lowest speed of the upward sweep whose response is a limit cycle; "
             "kinds_* = classification of the last 40 % of each run: lco, decay, growing (diverged: amplitude "
             "and frequency of that speed are not an LCO), irregular"]
    if s["first_lco_is_first_speed"]:
        notes.append(f"the LCO already exists at the first swept speed {Vs[0]:g} m/s: first_lco_up is the start of "
                     "the sweep, not an onset - the onset lies below it (start the sweep lower)")
    s["first_lco_up_note"] = "; ".join(notes)
    return cols, s


def route_ase(out: Output, v: dict, base):
    from .ase_spec import NL_PLANTS, is_general
    if str(v.get("structure")) in NL_PLANTS:             # the two built-in plants keep their own defaults;
        given = {k: d for k, d in (("nmodes", 4), ("damping", 0.02)) if k not in v}   # general structures use the
        if given:                                                                      # flutter route's (every mode, 0)
            v = {**v, **given}
    if is_general(v):                       # builder structure, actuatorN/sensorN/elementN or a newer mode
        from .ase_routes import route_ase_general
        return route_ase_general(out, v, base)
    v = _defaults(out, v, "ase")
    if v["structure"] == "section" and v["mode"] == "gla":
        raise ValueError("mode gla needs gust columns: use structure goland_flap")
    out.stage("Plant model")
    ase, Kc, sysm, rho, info = _ase_model(out, v)
    mode = v["mode"]
    Vs = velocity_range(v)
    plots = v.get("plots", True)

    out.stage("Control-loop analysis")
    if mode == "flutter_suppression":
        t0 = time.perf_counter()
        r_ol = ase.flutter(Vs, None)
        r_cl = ase.flutter(Vs, Kc)
        from .ase_routes import _add_onset, _vf_summary
        vf_ol, vf_cl = _vf_summary(out, ase, Vs, Kc, n=97)
        out.log(f"open / closed loop p-method: {time.perf_counter() - t0:.1f} s")
        _add_onset(out, ase, r_ol, vf_ol, None, "open")
        _add_onset(out, ase, r_cl, vf_cl, Kc, "closed")
        write_flutter(out, r_ol, None, "open", "Open loop (actuator locked)")
        write_flutter(out, r_cl, None, "closed", "Closed loop")
        _vf_criterion(out, r_ol, r_cl)
        out.log(_vf_increase(out, vf_ol, vf_cl, r_ol, r_cl))
        if plots:
            _plot_rootlocus(out, r_ol, r_cl)
        for key, Vf, ctl, ttl in (("open", vf_ol, None, "Open-loop flutter mode"),
                                  ("closed", vf_cl, Kc, "Closed-loop flutter mode")):
            _ase_flutter_mode(out, v, ase, ctl, Vf, key, ttl, info)

    elif mode == "margins":
        V = float(v["velocity"])
        w, L, _ = ase.loop(V, Kc)
        from ..ase import bode_data
        bd = bode_data(L, w)
        mg = ase.margins(V, Kc)
        out.log(mg.summary())
        out.summary["margins"] = {"V": V, "P": int(mg.P), "N_ccw": int(mg.N_ccw),
                                  "nyquist_stable": bool(mg.nyquist_stable),
                                  "closed_loop_stable": None if mg.closed_loop_stable is None
                                  else bool(mg.closed_loop_stable),
                                  "gm_upper_db": _num(mg.gm_upper_db), "gm_lower_db": _num(mg.gm_lower_db),
                                  "pm_deg": _num(mg.pm), "w_pm": _num(mg.w_pm)}
        f = np.asarray(w) / (2 * np.pi)
        write_curves(out, "bode", f, {"|L| [dB]:loop": bd["mag_db"], "phase [deg]:loop": bd["phase_deg"]},
                     f"Loop transfer L(i w) at V = {V:.4g} m/s", "f [Hz]", "", meta=out.summary["margins"])
        # margins versus speed
        rows = []
        for Vm in np.linspace(Vs[0], Vs[-1], 9):          # 9 speeds from the first to the last of ``velocities``
            mm = ase.margins(float(Vm), Kc)
            rows.append({"V": _num(Vm), "gm_upper_db": _num(mm.gm_upper_db), "gm_lower_db": _num(mm.gm_lower_db),
                         "pm_deg": _num(mm.pm), "nyquist_stable": bool(mm.nyquist_stable)})
        out.summary["margins_vs_V"] = rows
        out.summary["margins_vs_V_note"] = (f"{len(rows)} equally spaced speeds from {float(Vs[0]):g} to "
                                            f"{float(Vs[-1]):g} m/s (first and last speed of the {_label('velocities').lower()})")
        from .ase_routes import _vf_summary  # open / closed-loop flutter speeds of the sweep
        _vf_summary(out, ase, Vs, Kc, n=85)
        if plots:
            plt = _plt()
            fig, ax = plt.subplots(1, 2, figsize=(11, 4))
            ax[0].plot(L.real, L.imag, lw=1.1); ax[0].plot(L.real, -L.imag, lw=0.8, ls="--", color="0.5")
            ax[0].plot([-1], [0], "r+", ms=12, mew=2)
            ax[0].set_xlim(-3, 3); ax[0].set_ylim(-3, 3); ax[0].set_aspect("equal"); ax[0].grid(alpha=0.3)
            ax[0].set_title(f"Nyquist (P = {mg.P}, N_ccw = {mg.N_ccw})")
            ax[1].semilogx(f, bd["mag_db"], lw=1.2); ax[1].set_ylabel("|L| [dB]"); ax[1].grid(alpha=0.3)
            ax2 = ax[1].twinx(); ax2.semilogx(f, bd["phase_deg"], lw=0.9, color="tab:orange")
            ax2.set_ylabel("phase [deg]"); ax[1].set_xlabel("f [Hz]"); ax[1].set_title("Bode")
            fig.suptitle(f"Loop at V = {V:.4g} m/s")
            out.savefig(fig, "nyquist_bode.png", "Nyquist / Bode of the loop")

    elif mode == "gla":
        V = float(v["velocity"])
        Uds = float(v.get("gust_amplitude", 5.0))
        from . import response as R0
        Hs = velocity_range(v, "gust_gradients") if "gust_gradients" in v else np.array([5., 15., 30.])
        t_end, dt = float(v.get("t_end", 1.0)), float(v.get("dt", 5e-4))
        _cl = ase.closed_loop(V, Kc, gust=True, extra_outputs=[])
        R0.decay_summary(out, _cl.A, _cl.states, where="the closed-loop gust response", t_window=t_end)
        _ol = R0.root_stability(ase.closed_loop(V, None, gust=True, extra_outputs=[]).A)
        _go = R0.growth_class(_ol, t_end)
        out.summary["max_real_root_open"] = float(f"{_ol['max_real_root']:.7g}")
        out.summary["response_decayed_open"] = _go[0] != "growing"
        out.summary["response_growth_open"] = _go[0]
        from . import response as R
        case = _plant_case(out, v, info)
        span = R.setup_span_stations(out, v, case, sysm, info["g"]["table"]) if case is not None else None
        slab = span["labels"] if span else []
        outs = ["root.Mx", "root.Fz"] + [f"eta:{n}" for n in sysm.names[:sysm.ns]] + slab
        rows = []
        env = {"open": None, "closed": None}
        mid = None
        crit = None
        crit_runs = None
        from types import SimpleNamespace
        from .signal_units import coordinate_units
        _cu = coordinate_units(case if case is not None else SimpleNamespace(names=list(sysm.names), controls=["flap"]))
        for i, H in enumerate(Hs):
            r0 = ase.gust_response(V, float(H), Uds, None, t_end=t_end, dt=dt, outputs=outs)
            r1 = ase.gust_response(V, float(H), Uds, Kc, t_end=t_end, dt=dt, outputs=outs)
            for key, rr in (("open", r0), ("closed", r1)):
                if slab:
                    Ys = rr["y"][:, [rr["outputs"].index(l) for l in slab]]
                    mx, mn = Ys.max(0), Ys.min(0)
                    env[key] = (mx, mn) if env[key] is None else (np.maximum(env[key][0], mx),
                                                                  np.minimum(env[key][1], mn))
            if i == len(Hs) // 2 or len(Hs) == 1:
                mid = (float(H), r0, r1)
            p0, p1 = r0["peak"], r1["peak"]
            rows.append({"H": _num(H), "Mx_open": _num(p0["root.Mx"]), "Mx_closed": _num(p1["root.Mx"]),
                         "Mx_reduction": _num(1 - p1["root.Mx"] / p0["root.Mx"]),
                         "Fz_open": _num(p0["root.Fz"]), "Fz_closed": _num(p1["root.Fz"]),
                         "flap_peak_deg": _num(np.degrees(p1["flap"]))})
            if slab:      # the same cut as the envelope root_loads_* (span01, y = root cut): envelope = max of these
                lx = span["labels"][1]
                for key, rr in (("open", r0), ("closed", r1)):
                    col = rr["y"][:, rr["outputs"].index(lx)]
                    rows[-1][f"cut_Mx_{key}_max"] = _num(float(col.max()))
                    rows[-1][f"cut_Mx_{key}_min"] = _num(float(col.min()))
            out.log(f"  H = {H:6.2f} m: root Mx {p0['root.Mx']:.4g} -> {p1['root.Mx']:.4g} N m "
                    f"({100 * rows[-1]['Mx_reduction']:.1f} % less), flap peak {rows[-1]['flap_peak_deg']} deg")
            def _ser(r0=r0, r1=r1):
                y0 = r0["y"][:, r0["outputs"].index("root.Mx")]
                y1 = r1["y"][:, r1["outputs"].index("root.Mx")]
                ser = {"root Mx [N m]:open loop": y0, "root Mx [N m]:closed loop": y1,
                       "flap [deg]:closed loop": np.degrees(r1["y"][:, r1["outputs"].index("flap")]),
                       "w_g [m/s]": r0["wg"]}
                for n in sysm.names[:sysm.ns]:                # closed-loop modal coordinates (3-D viewers)
                    ser[f"eta:{n}"] = r1["y"][:, r1["outputs"].index(f"eta:{n}")]
                ser["eta:flap"] = r1["y"][:, r1["outputs"].index("flap")]
                return ser
            if crit is None or p1["root.Mx"] > crit[0]:       # critical gradient: largest closed-loop peak root Mx
                crit = (p1["root.Mx"], float(H), _ser())
                crit_runs = (float(H), r0, r1)
            if i == len(Hs) // 2 or len(Hs) == 1:
                write_timehist(out, "gla", r0["t"], _ser(),
                               f"1-cos gust H = {H:.3g} m, Uds = {Uds} m/s, V = {V} m/s",
                               meta={"H": H, "V": V, "eta": "closed loop"}, units=_cu)
        out.summary["gla"] = {"V": V, "Uds": Uds, "rows": rows}
        if crit is not None:
            out.summary["gla"]["critical_H"] = _num(crit[1])
            out.summary["gla"]["critical_output"] = "root.Mx"
            out.summary["gla"]["critical_note"] = (
                f"critical gradient H = the gradient with the largest closed-loop peak |root.Mx| (here "
                f"{_num(crit[0])} N m) of the {len(Hs)} gradients; its time history is timehist_gla_critical.txt "
                f"(timehist_gla.txt is the middle gradient H = {float(Hs[len(Hs) // 2]):g} m)")
            write_timehist(out, "gla_critical", r0["t"], crit[2],
                           f"1-cos gust, critical gradient H = {crit[1]:.3g} m, Uds = {Uds} m/s, V = {V} m/s",
                           meta={"H": crit[1], "V": V, "eta": "closed loop", "critical_output": "root.Mx",
                                 "critical": True}, units=_cu)
        out.summary["gla_note"] = (
            "gla.rows Mx_open / Mx_closed / Fz_* = peak |value| over time of the plant output root.Mx / root.Fz "
            "(monitor station 'root': cut y = 0.01 m, force summation, moments about (0, 0.01, 0); the station "
            "that also feeds the root_bending sensor of the control law) for each gust gradient H; "
            "root_loads_open / root_loads_closed (and root_loads = root_loads_closed) = max / min over time and "
            "all gradients H of the span cut span01 at y = root_loads.y m (moments about root_loads_ref): another "
            "cut, so they differ from the rows by the 0.01 m cut position (about 0.3 % in Mx). The columns "
            "cut_Mx_<loop>_max / _min of each row are span01.Mx of that H: root_loads_<loop>.Mx_max / _min is "
            "their maximum / minimum over the rows. gla.root_Mx_envelope_reduction uses the span cut.")
        if case is not None and crit_runs is not None:
            # the animation and the spanwise loads belong to the critical gradient of gla.critical_H
            _gla_response(out, v, case, span, env, crit_runs, Uds, V)
        from .ase_routes import _vf_summary
        _vf_summary(out, ase, Vs, Kc, n=85)
    else:
        raise ValueError(f"unknown ase mode {mode!r}")


def _gla_response(out: Output, v: dict, case, span, env, mid, Uds, V):
    """Closed-loop spanwise loads (envelope over all gust gradients) + deformation animation at the critical
    gradient (``mid`` is its ``(H, open run, closed run)``, the gradient of ``gla.critical_H``), the open-loop spanload for comparison and an open / closed envelope figure."""
    from . import response as R
    H, r0, r1 = mid
    lab1 = r1["outputs"]
    flap = r1["y"][:, lab1.index("flap")]
    sig = ("root Mx [N m] (closed loop)", r1["y"][:, lab1.index("root.Mx")])
    title = f"GLA closed loop: critical gust gradient H = {H:.3g} m (1-cos), Uds = {Uds} m/s, V = {V} m/s"
    notes = R.time_response_outputs(out, v, case, r1["t"], lab1, r1["y"], "gla", title, span,
                                    env=env["closed"], signal=sig, controls={"flap": flap},
                                    meta={"loop": "closed", "H_animated": H, "envelope": "all gust gradients"},
                                    basis="gust-induced increment, envelope over all gradients H")
    if not span:
        return
    sl = span["labels"]
    Y0 = r0["y"][:, [r0["outputs"].index(l) for l in sl]]
    res = R.write_spanload(out, "gla_open", span["stations"], sl, r0["t"], Y0,
                           f"GLA open loop: 1-cos gust H = {H:.3g} m", env["open"][0], env["open"][1],
                           span["method"], meta={"loop": "open", "H_animated": H, "envelope": "all gust gradients"},
                           plots=False)
    ix, y = res["idx"], res["y"]
    # root_loads (written by time_response_outputs) is the CLOSED loop: name both loops explicitly
    out.summary["root_loads_closed"] = dict(out.summary.get("root_loads") or {})
    out.summary["root_loads_alias"] = ("root_loads is identical to root_loads_closed (kept for older readers): "
                                       "show root_loads_open and root_loads_closed, not root_loads")
    out.summary["root_loads_open"] = {f"{c}_{k}": float(f"{arr[ix[c][0]]:.7g}") for c in R.COMPONENTS
                                      for k, arr in (("max", res["env_max"]), ("min", res["env_min"]))}
    out.summary["root_loads_open"]["y"] = float(y[0])
    out.summary["root_loads_note"] = ("root_loads = root_loads_closed (closed loop, gust load alleviation on); "
                                      "root_loads_open is the same cut without the controller; both: max / min over "
                                      "the gust gradients and time of the gust-induced (incremental) section load at "
                                      "the wing-root cut y in m; Fz in N, Mx and My in N m. "
                                      + notes.get("root_loads_def", "").replace("root_loads = ", "cut: ", 1))
    peak = lambda e, c: np.maximum(np.abs(e[0][ix[c]]), np.abs(e[1][ix[c]]))  # noqa: E731
    red = 1 - peak(env["closed"], "Mx")[0] / peak(env["open"], "Mx")[0] if peak(env["open"], "Mx")[0] else None
    out.summary["gla"]["root_Mx_envelope_reduction"] = _num(red)
    if not v.get("plots", True):
        return
    plt = _plt()
    fig, axs = plt.subplots(1, 3, figsize=(12, 3.6))
    for a, c in zip(axs, ("Fz", "Mx", "My")):
        a.plot(y, peak(env["open"], c), "o-", color="0.45", ms=3, label="open loop")
        a.plot(y, peak(env["closed"], c), "o-", color="#b84d48", ms=3, label="closed loop")
        a.set_xlabel("y [m]"); a.set_ylabel(f"max |{c}| [{R.UNITS[c]}]"); a.grid(alpha=0.3)
        a.set_title({"Fz": "shear", "Mx": "bending", "My": "torque (c/4)"}[c], fontsize=10)
    axs[0].legend(fontsize=8)
    fig.suptitle("Gust-load alleviation: spanwise load envelope over all gust gradients", fontsize=10)
    fig.tight_layout()
    out.savefig(fig, "spanload_gla_compare.png", "GLA open / closed loop spanwise load envelope")


def _plot_rootlocus(out: Output, r_ol, r_cl):
    plt = _plt()
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for r, c, lab in ((r_ol, "0.4", "open loop"), (r_cl, "tab:red", "closed loop")):
        V = np.asarray(r.V)
        for b in range(np.asarray(r.g).shape[1]):
            Vb = V[:, b] if V.ndim == 2 else V
            ax[0].plot(Vb, np.asarray(r.g)[:, b], color=c, lw=1.1, label=lab if b == 0 else None)
            w = 2 * np.pi * np.asarray(r.freq)[:, b]
            lam = np.asarray(r.g)[:, b] * 0.5 * w
            ok = w > 0.5                           # drop aperiodic (divergence / lag) roots
            ax[1].plot(np.where(ok, lam, np.nan), np.where(ok, w, np.nan), color=c, lw=1.0)
    ax[0].axhline(0, color="k", lw=0.7); ax[0].set_ylim(-1.0, 0.4)
    ax[0].set_xlabel("V [m/s]"); ax[0].set_ylabel("damping g"); ax[0].legend(fontsize=8); ax[0].grid(alpha=0.3)
    ax[1].axvline(0, color="k", lw=0.7); ax[1].set_xlabel("Re(lambda) ~ g w / 2"); ax[1].set_ylabel("Im(lambda) [rad/s]")
    ax[1].grid(alpha=0.3); ax[1].set_title("root locus with V")
    fig.suptitle("Active flutter suppression: open vs closed loop")
    out.savefig(fig, "ase_vg_rootlocus.png", "Open- vs closed-loop V-g and root locus")
