"""Route ``transient``: response to prescribed nodal forces and store-ejection loads
(physics in :mod:`flaap.transient`, keys in :mod:`flaap.launcher.transient_spec`).

Writes ``timehist_transient.txt`` (applied loads ``F:<name>``, nodal ``acc:`` / ``disp:`` / ``vel:``
histories, ``dnz`` of a free-flying model, monitor-station loads ``<station>.<comp>.fsm`` / ``.mdm`` /
``.aero`` and the generalized coordinates ``eta:<mode>``), the summary keys of ``results.txt`` (peaks
with their times, impulses, store-release diagnostics, steady state) and the figures
``figures/timehist_transient.png``, ``transient_response.png`` and ``transient_station_loads.png``.
Rows ``commandN`` move control surfaces during the loads, through the actuator of the key ``actuator``: series
``<control> command [deg]`` (what the pilot asks for) and ``<control> [deg]`` (the surface).

All outputs are increments to the trimmed steady state at t = 0.

Validation status: no published store-ejection / applied-transient-load case with numbers was
obtainable (see validation/transient_loads); ``tests/test_ase_loads.py``, ``tests/test_nonlinear_response.py`` and
the validation script hold closed-form and consistency checks only.

With ``nonlinearN`` rows the response is that of the model with these elements; a second run with every element at its
outer stiffness stands next to it (series ``<name>:linear``, summary ``peak_linear``).
"""
from __future__ import annotations

import math

import numpy as np

from .. import transient as T
from ..nonlinear_response import FORCE_PREFIX, PREFIX, ResponseDiverged
from . import response_elements
from .builder import _path, build_case, density
from .runner import (Output, _keep, _num, _plt, _station_method, _stations, _system, gaf_table, jlist, plot_modes,
                     write_aero_mesh, write_modes, write_timehist)
from .maneuver_spec import command_specs
from .transient_spec import load_specs, store_specs

INTEGRATOR = "exact first-order hold (matrix exponential of the Roger-RFA state space)"

ASSUMPTIONS = (
    "linear response about the trimmed steady state (all outputs are increments)",
    "unsteady aerodynamics by the Roger rational-function approximation of the GAF table (rfa_fit_error)",
    "store release: the pre-release mode basis is kept (structural modification M -/+ Phi_s^T M_s Phi_s); "
    "displacement, velocity and aerodynamic lag states are continuous across the release",
    "the store has no aerodynamics; the GAFs and the structural damping matrix do not change at the release",
    "gravity along -z; the released store weight is n_z g m_s",
    "on a symmetric half model the loads and stores act on both halves",
)


def _unit(label: str) -> str:
    from .signal_units import signal_unit          # the one table of signal units (timehist units)
    return signal_unit(label) or ""


def _row_error(key: str, exc: ValueError, field: str | None = None) -> ValueError:
    """The error of a load / store / response row: an input error (missing node id) keeps its sentence and names
    the field to change (``field``, default the row key); anything else keeps the old ``key: text`` wording."""
    from .. import errors
    from . import words_spec as W
    new = errors.in_row(field or key, exc, W.row_label(field or key))
    return new if new is not None else ValueError(f"{key}: {exc}")


def check_store_in_model(v: dict, case, stores: bool | None = None) -> None:
    """Store ejection with ``store_in_model`` true (the default) on a modal model that does not hold the store:
    refused at the field before the unsteady aerodynamics are computed, when the generalized mass after the
    release is not positive definite (:func:`flaap.transient.store_not_in_model_sentence`).  Needs the built modal
    model, so it cannot be a preflight diagnostic; rows it cannot place are left to :func:`build_analysis`.
    ``stores``: the run releases stores (default: mode eject)."""
    if not (v.get("mode") == "eject" if stores is None else stores):
        return
    from ..nodal_loads import node_ids
    try:
        rows = [s for s in store_specs(v) if s["in_model"] and math.isfinite(float(s["t_release"]))]
        if not rows:
            return
        modal = case.modal
        an = T.TransientAnalysis(case.M, case.K, case.C(), modal.shapes, modal.nodes, node_ids=node_ids(case),
                                 n_rigid=int(getattr(modal, "n_rigid", 0) or 0))
        for s in rows:
            an.add_store(s["mass"], s["t_release"], node=s.get("node"), at=s.get("at"), cg=s["cg"],
                         inertia=s["inertia"], in_model=True, name=s["name"])
    except (ValueError, TypeError, KeyError, IndexError, AttributeError):
        return                                       # build_analysis words these (rows, missing nodes)
    for t in sorted({s.t_release for s in an.stores}):
        an.phase_mass(t)


def command_history(c: dict, factor: float = 1.0) -> T.LoadHistory:
    """Time history of a ``commandN`` row (:func:`flaap.launcher.maneuver_spec.command_specs`) times ``factor``."""
    tb = np.asarray(c["points"], float).reshape(-1, 2) if "points" in c else None
    if tb is not None and len(tb) == 1:                           # one point: held from there
        return T.LoadHistory("step", factor * c["amp"] * tb[0, 1], c["t0"] + tb[0, 0])
    return T.LoadHistory(c["shape"], factor * c["amp"], c["t0"], c["dur"], tb)


def _check_control(c: dict, names) -> None:
    if c["control"] not in names:
        from ..errors import InputError
        raise InputError(f"{c['key']}: there is no control {c['control']!r}; the case has {', '.join(names) or 'none'}.",
                         field_name=c["key"], hint=f"control={next(iter(names), 'NAME')}")


def pilot_commands(out: Output, v: dict, actuators) -> list:
    """``ControlLoop.commands`` of the ``commandN`` rows: (input name, actuator, history in the unit of the actuator)."""
    unit = {a.name: a.unit for a in actuators}
    cmds = []
    for c in command_specs(v):
        _check_control(c, unit)
        rad = unit[c["control"]] == "rad"
        u = "deg" if rad else unit[c["control"]]
        cmds.append((f"command:{len(cmds)}", c["control"], command_history(c, math.pi / 180.0 if rad else 1.0)))
        out.log(f"{c['key']}: {c['control']} {c['shape']} " + (f"({len(c['points']) // 2} points)" if "points" in c else
                f"{c['amp']:g} {u} from t = {c['t0']:g} s") + (f", {c['dur']:g} s" if c["dur"] else ""))
    return cmds


def _shown(a) -> tuple:
    """(unit in results, factor) of the output of the actuator ``a``."""
    return ("deg", 180.0 / math.pi) if a.unit == "rad" else (a.unit or "-", 1.0)


def command_series(an: T.TransientAnalysis, r, tail: str = "") -> dict:
    """``<control> command [unit]`` of every commanded control: the sum of its rows."""
    ctl, o = an.control, {}
    if ctl is None or not ctl.commands:
        return o
    n0 = len(an._inputs()[0])
    for a in ctl.actuators:
        j = [n0 + i for i, (_, c, _) in enumerate(ctl.commands) if c == a.name]
        if j:
            u, f = _shown(a)
            o[f"{a.name} command [{u}]{tail}"] = f * r.u[:, j].sum(axis=1)
    return o


def pilot_loop(out: Output, v: dict, case, sysm):
    """:class:`flaap.transient.ControlLoop` of the ``commandN`` rows of route transient (None without rows): every
    command goes through the actuator of the key ``actuator``; there is no control law.  ``control_mass`` /
    ``hinge_inertia`` / ``hinge_static_moment`` give the load of the control acceleration on the modes."""
    from ..ase import Actuator
    from .ase_routes import control_inertia
    if not command_specs(v):
        return None
    a0, a1, a2 = (float(x) for x in v["actuator"])
    acts = [Actuator(c, np.array([a0]), np.array([1.0, a2, a1, a0])) for c in case.controls]
    cmds = pilot_commands(out, v, acts)
    out.log(f"actuator a0/(s^3 + a2 s^2 + a1 s + a0): a0 {a0:g}, a1 {a1:g}, a2 {a2:g}")
    sysm.M_ctrl = control_inertia(case, list(case.controls), v, out.log)
    return T.ControlLoop(list(case.controls), acts, M_ctrl=sysm.M_ctrl, commands=cmds)


def bank_weight(out: Output, an: T.TransientAnalysis) -> None:
    """With pilot commands: the weight component along the wing of a banked aircraft enters the side motion."""
    names = [str(n).lower() for n in an.names[:an.n_rigid]]
    if an.control is not None and an.control.commands and {"lateral", "roll"} <= set(names):
        an.bank_gravity = an.g
        out.log("banked aircraft: the weight component along the wing (g x bank angle) is part of the side motion")


def build_analysis(out: Output, v: dict, base, case, tab=None, sysm=None, *, stores: bool | None = None,
                   control: T.ControlLoop | None = None, aero_part: bool = False) -> T.TransientAnalysis:
    """:class:`flaap.transient.TransientAnalysis` of a launcher case with the loads, stores, stations
    and nodal responses of the resolved values ``v``.  ``stores``: read the store keys (default: mode eject);
    ``control`` closes the loop around it (ase / force); ``aero_part`` adds the aerodynamic part of the station
    loads next to FSM / MDM."""
    from ..nodal_loads import node_ids
    vac = sysm is None
    modal = case.modal
    an = T.TransientAnalysis(case.M, case.K, case.C(), modal.shapes, modal.nodes,
                             rfa=None if vac else sysm.rfa, V=0.0 if vac else float(v["velocity"]),
                             rho=0.0 if vac else density(v), names=case.names, node_ids=node_ids(case),
                             fe=getattr(modal, "fe", None), n_rigid=int(getattr(modal, "n_rigid", 0) or 0),
                             nz=float(v.get("nz", 1.0)), control=control)
    from .response import net_mass
    an.nodal_mass = net_mass(case)
    file_tables: dict[int, np.ndarray] = {}
    used: set[str] = set()
    for ld in load_specs(v):
        tb = None
        if ld["shape"] == "table":
            if "points" in ld:
                tb = np.asarray(ld["points"], float).reshape(-1, 2)
            else:
                col = ld["col"]
                if col not in file_tables:
                    file_tables[col] = T.read_load_table(_path(v, "load_file", base), col)
                tb = file_tables[col]
        name = ld["name"] if ld["name"] not in used else ld["key"]
        used.add(name)
        hist = T.LoadHistory(ld["shape"], ld["amp"], ld["t0"], ld["dur"], tb)
        try:
            an.add_load(hist, node=ld.get("node"), at=ld.get("at"), dof=ld.get("dof"), direction=ld.get("dir"),
                        moment=ld.get("mdir"), name=name)
        except ValueError as exc:
            raise _row_error(ld["key"], exc) from None
    if (v["mode"] == "eject") if stores is None else stores:
        for s in store_specs(v):
            name = s["name"] if s["name"] not in used else s["key"]
            used.add(name)
            try:
                an.add_store(s["mass"], s["t_release"], node=s.get("node"), at=s.get("at"), cg=s["cg"],
                             inertia=s["inertia"], in_model=s["in_model"], name=name)
            except ValueError as exc:
                raise _row_error(s["key"], exc, "store_node" if s["key"] == "store_mass" else None) from None
        if not an.stores:
            raise ValueError("transient/eject needs a store (store_node + store_mass, or storeN)")
    if not an.loads and not an.stores and not (control is not None and control.commands):
        raise ValueError("transient needs at least one loadN or commandN")
    bank_weight(out, an)

    # nodal responses: the loaded and store nodes, then response_nodes
    rd = v.get("response_dofs", ["uz"])
    rd = [str(x).lower() for x in (rd if isinstance(rd, list) else [rd])]
    for ld in an.loads:
        own = [T.MOTION_DOFS[i] for i in np.flatnonzero(np.abs(ld.pattern) > 1e-12)]
        an.add_response(index=ld.node, dofs=list(dict.fromkeys(own + rd)))
    for s in an.stores:
        an.add_response(index=s.node, dofs=rd)
    rn = v.get("response_nodes")
    for nid in ([] if rn is None else rn if isinstance(rn, list) else [rn]):
        try:
            an.add_response(node=int(nid), dofs=rd)
        except ValueError as exc:
            raise _row_error("response_nodes", exc) from None

    st = _stations(v)
    if st:
        method, nm = _station_method(case, "both"), None
        if method == "aero" and not any(getattr(s, "is_monitor", False) for s in st):
            from ..loads_net import nodal_mass_model
            nm = nodal_mass_model(case)[0]                    # a Nastran / CalculiX deck: mass and stiffness of its grids
            method = "aero" if nm is None else "both"
        if method == "aero" and (vac or tab is None or getattr(tab, "cp", None) is None):
            out.log("station loads: skipped (no FE mass / stiffness matrices in this modal model and no "
                    "aerodynamic pressures)")
        else:
            if method == "aero":
                out.log("station loads: aerodynamic part only (no FE mass / stiffness matrices in this modal model)")
            an.add_stations(st, tab, case.mesh, method, aero_part=aero_part, mass=nm)
    return an


def completeness(out: Output, an: T.TransientAnalysis, warnings: list) -> list:
    """Share of the static deflection energy under each input that the retained modes carry; a low one is logged
    and added to ``warnings``."""
    comp = an.static_completeness()
    for n, c in zip(an._inputs()[0], comp or []):
        if c is not None and c < 0.9:
            m = (f"{n}: the retained modes carry {100 * c:.1f} % of the static deflection energy under this load "
                 "(mode displacement is not statically complete at the load point: local deflection and MDM "
                 "station loads are underestimated; keep more modes)")
            out.log("  warning: " + m)
            warnings.append(m)
    return comp


def input_summary(s: dict, an: T.TransientAnalysis, store_res, comp) -> None:
    """Summary keys of the applied loads and stores: ``loads``, ``stores``, ``store_release``, ``nz``,
    ``static_completeness``."""
    s["loads"] = {}
    for ld in an.loads:
        h = ld.history
        d = {"node": int(an.node_label(ld.node)[1:]), "shape": h.shape, "amplitude": _num(h.amp), "t0": _num(h.t0),
             "duration": _num(h.dur), "pattern": jlist(ld.pattern, 6)}
        if h.impulse() is not None:
            d["impulse"] = _num(h.impulse())
        s["loads"][ld.name] = d
    if an.control is not None and an.control.commands:
        s["commands"] = {}
        unit = {a.name: _shown(a) for a in an.control.actuators}
        for i, (_, c, h) in enumerate(an.control.commands, 1):
            u, f = unit[c]
            s["commands"][f"{i}"] = {"control": c, "shape": h.shape, "unit": u, "amplitude": _num(f * (h.peak if h.shape == "table" else h.amp)),
                                     "t0": _num(h.t0), "duration": _num(h.dur)}
    if an.stores:
        s["stores"] = {st.name: {"node": int(an.node_label(st.node)[1:]), "mass": _num(st.mass),
                                 "t_release": _num(st.t_release), "in_model": bool(st.in_model),
                                 "released_weight": _num(an.nz * an.g * st.mass)} for st in an.stores}
        s["store_release"] = store_res
        s["nz"] = _num(an.nz)
    if comp:
        s["static_completeness"] = {n: _num(c) for n, c in zip(an._inputs()[0], comp) if c is not None}


def _describe(out: Output, an: T.TransientAnalysis):
    for ld in an.loads:
        h = ld.history
        imp = h.impulse()
        p = ", ".join(f"{x:g}" for x in ld.pattern)
        out.log(f"  {ld.name}: node {an.node_label(ld.node)[1:]} at ({', '.join(f'{x:.4g}' for x in an.nodes[ld.node])}) m, "
                f"pattern [{p}], {h.shape}, peak {h.peak:g}, t0 {h.t0:g} s"
                + (f", duration {h.dur:g} s" if h.dur > 0 else "")
                + (f", impulse {imp:.6g} N s" if imp is not None else ""))
    for s in an.stores:
        out.log(f"  {s.name}: node {an.node_label(s.node)[1:]} at ({', '.join(f'{x:.4g}' for x in an.nodes[s.node])}) m, "
                f"mass {s.mass:g} kg, c.g. offset ({', '.join(f'{x:g}' for x in s.cg)}) m, release at "
                f"{s.t_release:g} s, " + ("part of the modal model (mass removed at the release)" if s.in_model
                                          else "added to the clean modal model until the release")
                + f"; released weight {an.nz * an.g * s.mass:.6g} N")


def _stability(out: Output, an: T.TransientAnalysis, t_run: float, elements: bool = False):
    """Largest real part of the roots of each phase that are not exactly zero (a positive one: the response
    diverges; exactly-zero roots are neutral rigid-body / integrator states).  A root whose growth over the
    run is below 10 % (``exp(sigma t_run) < 1.1``) is only noted.  Returns ``(worst, message, info)``;
    ``worst`` is the real part itself (negative when every mode decays), ``info`` the dict of
    :func:`flaap.launcher.response.root_stability` of the phase that holds it.  ``elements``: ``an`` is the linear
    comparison of a run with nonlinear elements."""
    best = _worst_root(an)
    worst = best["max_real_root"]
    scale = max(an.omega_max(), 1.0)
    if worst > 1e-6 * scale:
        if worst * t_run < np.log(1.1):
            out.log(f"  note: slowly growing root (max real part {worst:.4g} 1/s, time to double "
                    f"{np.log(2) / worst:.4g} s): less than 10 % growth over the {t_run:g} s run")
            return worst, None, best
        msg = (f"the aeroelastic system has an unstable root (max real part {worst:.4g} 1/s) at this flight "
               "point: the transient response diverges (above the flutter / divergence speed, or RFA artefact)")
        kmax = float(getattr(an.rfa, "kmax", np.inf))
        k = float(np.hypot(worst, 2 * np.pi * best["max_real_root_f"])) * an.rfa.bref / an.V if an.V else 0.0
        if not an.vacuum and np.isfinite(kmax) and k > 0.8 * kmax:       # outside the data of the rational fit
            msg += (f"; the root (reduced frequency {k:.3g}) lies at the end of the aerodynamic table or beyond it "
                    f"(kmax {kmax:g}), where the fit is not reliable: raise kmax and compare")
        if elements:
            msg = (f"with every nonlinear element at its outer stiffness the model has an unstable root (max real part "
                   f"{worst:.4g} 1/s): the linear comparison diverges at this flight point")
        out.log("  warning: " + msg)
        return worst, msg, best
    return worst, None, best


def _worst_root(an: T.TransientAnalysis) -> dict:
    """``root_stability`` of the phase with the largest real part."""
    from .response import root_stability
    res = []
    for t in an.phase_times():
        ss = an.state_space(t + 1e-9)
        res.append(root_stability(ss.A, getattr(ss, "states", None)))
    return max(res, key=lambda r: r["max_real_root"])


def _decay_keys(out: Output, rinfo: dict, t_run: float) -> None:
    """``max_real_root`` (largest real part of the non-zero roots, 1/s), ``max_real_root_mode``,
    ``response_growth`` / ``response_growth_factor`` / ``response_decayed`` over the run of ``t_run`` s (same
    classes as :func:`flaap.launcher.response.decay_summary`) and the note that says what the number is (the
    warning of a growing root is already in ``warnings`` from :func:`_stability`)."""
    from .response import growth_class, GROWTH_SLOW  # noqa: F401
    s = out.summary
    g, fac = growth_class(rinfo, t_run)
    s["response_decayed"] = g != "growing"
    s["response_growth"] = g
    s["response_growth_factor"] = float(f"{fac:.6g}")
    s["max_real_root"] = _num(rinfo["max_real_root"])
    s["max_real_root_mode"] = rinfo["mode"]
    s["max_real_root_note"] = ("max_real_root = largest real part [1/s] of the roots of the state matrix that are "
                               "not exactly zero (neutral rigid-body / integrator roots excluded: "
                               f"{rinfo['n_zero']} of {rinfo['n_roots']}); negative = every mode decays, "
                               "positive = a growing root; the largest over the phases of the run; "
                               "response_growth tells whether it matters over this run (growth factor "
                               "exp(max_real_root x run length))")
    if g == "slow":
        sig = rinfo["max_real_root"]
        s["response_growth_note"] = (
            f"slowly growing root (real part {sig:.4g} 1/s, {rinfo['mode']}, time to double "
            f"{np.log(2) / sig:.4g} s): the response grows by {100 * (fac - 1):.2g} % over this {t_run:g} s record; "
            "the peaks of this record are not affected; a longer record would be")


def _store_report(out: Output, an: T.TransientAnalysis) -> dict:
    chk = an.store_check()
    res = {"basis_converged": bool(chk["converged"]), "tolerance": chk["tol"], "release_times": [],
           "frequencies_hz": {}}
    out.log("store release: frequencies of the generalized system per phase (pre-release mode basis)")
    for i, ph in enumerate(chk["phases"]):
        tag = "initial" if i == 0 else f"after_{i}"
        f = np.asarray(ph["freq_hz"])
        res["frequencies_hz"][tag] = jlist(f, 6)
        line = f"  t >= {ph['t']:g} s: " + ", ".join(f"{x:.4g}" for x in f[:8]) + (" ..." if f.size > 8 else "") + " Hz"
        if ph["basis_change"] is not None:
            line += f"; change without the upper quarter of the basis {100 * ph['basis_change']:.2f} %"
        if ph["fe_error"] is not None:
            line += f"; error against the re-solved FE model {100 * ph['fe_error']:.2f} %"
        out.log(line)
        if i:
            res["release_times"].append(_num(ph["t"]))
    fast = {i: f for i, ph in enumerate(chk["phases"]) if (f := an.quasi_static_modes(ph["t"] + 1e-9)) is not None}
    if fast:
        res["quasi_static_modes_hz"] = {("initial" if i == 0 else f"after_{i}"): jlist(f, 6) for i, f in fast.items()}
        kmax = an.rfa.kmax
        res["quasi_static_note"] = (
            f"these modes lie above the largest reduced frequency of the aerodynamic table (k {kmax:g} = "
            f"{kmax * an.V / an.rfa.bref / (2 * np.pi):.4g} Hz); there the rational-function fit has no data and would give "
            "a growing root that the aircraft does not have, so their motion acts on the air without lag, damping or "
            "apparent mass")
        for i, f in fast.items():
            out.log(f"  {'before the first release' if i == 0 else f'after release {i}'}: {len(f)} mode(s) from {f.min():.4g} "
                    "Hz up lie above the aerodynamic table and act on the air quasi-statically")
    bc = [ph["basis_change"] for ph in chk["phases"] if ph["basis_change"] is not None]
    fe = [ph["fe_error"] for ph in chk["phases"] if ph["fe_error"] is not None]
    if bc:
        res["basis_change"] = _num(max(bc))
    if fe:
        res["fe_frequency_error"] = _num(max(fe))
    if not chk["converged"]:
        out.log(f"  warning: the retained modes do not represent the store mass change within {100 * chk['tol']:g} % "
                "(lower half of the elastic frequencies): keep more modes (nmodes), or use post-release modes "
                "(flaap.transient.run_with_post_release)")
    return res


def _figures(out: Output, an, r, series, static):
    plt = _plt()
    t = r.t
    names = [k for k in series if not k.endswith(response_elements.LINEAR)]
    groups = [("applied load [N, N m]", [k for k in names if k.startswith("F:")]),
              ("acceleration [m/s^2, rad/s^2]", [k for k in names if k.startswith("acc:")]),
              ("displacement [m, rad]", [k for k in names if k.startswith("disp:")]),
              ("element [deg, m]", [k for k in names if k.startswith(response_elements.LABEL)])]
    if an.control is not None and an.control.commands:
        tails = lambda u: [k for k in names if k.endswith(f" [{u}]") and ":" not in k]    # noqa: E731
        states = {"phi [deg]", "psi [deg]", "beta [deg]", "alpha [deg]", "theta [deg]"}
        groups[1:1] = [("controls [deg]", [k for k in tails("deg") if k not in states]),
                       ("flight angles [deg]", [k for k in tails("deg") if k in states]),
                       ("rates [deg/s]", tails("deg/s"))]
    if "dnz" in series:
        groups.append(("load factor increment [g]", ["dnz"]))
    groups = [(lab, ks) for lab, ks in groups if ks]
    fig, axs = plt.subplots(len(groups), 1, sharex=True, figsize=(7.5, 2.0 * len(groups) + 0.8), squeeze=False)
    for a, (lab, ks) in zip(axs[:, 0], groups):
        for k in ks[:8]:
            p, = a.plot(t, series[k], lw=1.2, label=k.split(":", 1)[-1].split(" [")[0])
            if k + response_elements.LINEAR in series:
                a.plot(t, series[k + response_elements.LINEAR], "--", lw=0.9, color=p.get_color())
        for tr in r.info["phase_times"][1:]:
            a.axvline(tr, color="k", ls=":", lw=0.8)
        a.set_ylabel(lab, fontsize=8)
        a.grid(alpha=0.3)
        a.legend(fontsize=7, ncol=2)
    axs[-1, 0].set_xlabel("t [s]")
    note = ["dotted: store release"] * (len(r.info["phase_times"]) > 1) + ["dashed: linear"] * bool(an.elements)
    fig.suptitle("Transient response" + (f" ({', '.join(note)})" if note else ""))
    fig.tight_layout()
    out.savefig(fig, "transient_response.png", "Transient response: loads, accelerations, displacements")
    st = an._st
    if st is None:
        return
    lab = st["labels"]
    ncol = 3 if len(lab) > 4 else 1 if len(lab) == 1 else 2
    nrow = (len(lab) + ncol - 1) // ncol
    fig, axs = plt.subplots(nrow, ncol, sharex=True, figsize=(4.2 * ncol, 2.4 * nrow + 0.8), squeeze=False)
    for a, l in zip(axs.ravel(), lab):
        for suf, sty in ((".fsm", "-"), (".mdm", "--"), (".aero", "-"), ("", "-")):
            if l + suf in series:
                a.plot(t, series[l + suf], sty, lw=1.2, label=(suf[1:].upper() or "load"))
                if static and l + suf in static and suf != ".mdm":
                    a.axhline(static[l + suf], color="gray", ls=":", lw=0.9)
        a.set_title(l, fontsize=9)
        a.grid(alpha=0.3)
        a.legend(fontsize=7)
    for a in axs.ravel()[len(lab):]:
        a.set_visible(False)
    for a in axs[-1]:
        a.set_xlabel("t [s]")
    fig.suptitle("Monitor-station loads (increment)" + (": summation of forces vs mode displacement"
                                                        if st["method"] == "both" else ""))
    out.savefig(fig, "transient_station_loads.png", "Monitor-station loads (increment to trim)")


def route_transient(out: Output, v: dict, base):
    if v.get("mode") == "frequency":                      # steady harmonic response (flaap.freqresp)
        from .freq_routes import route_frequency
        return route_frequency(out, v, base)
    vac = bool(v.get("in_vacuo", False))
    cmd = [] if vac else command_specs(v)
    case = build_case(v, base, need_aero=not vac or bool(v.get("hinge_dof")), with_controls=bool(cmd))   # a hinge takes its mass from the boxes
    for c in cmd:
        _check_control(c, case.controls)                  # before the (slow) unsteady aerodynamics
    check_store_in_model(v, case)
    nl = response_elements.setup(out, v, case)
    write_modes(out, case)
    tab = sysm = None
    if vac:
        out.log("in_vacuo true: structural transient without aerodynamics (q = 0)")
    else:
        write_aero_mesh(out, case)
        tab = gaf_table(out, case)
        sysm = _system(case, tab, n_ctrl=len(case.controls) if cmd else 0, out=out)
    out.stage("Transient response")                      # also started by the GAF table (same name: ignored)
    an = build_analysis(out, v, base, case, tab, sysm, control=None if vac else pilot_loop(out, v, case, sysm))
    moved = [] if an.control is None else [a for a in an.control.actuators
                                           if any(c == a.name for _, c, _ in an.control.commands)]
    lin = an
    if nl is not None:                                    # an: with the elements; lin: every element at its outer stiffness
        an.dt_frequency = nl.w_hi
        lin, an = an.with_stiffness(nl.stiffness(an.K)), an.with_elements(nl.elements, nl.steady)
    _keep(out, "transient", an)                                         # for the export key
    from . import initial_trim as IT
    ini = None if an.vacuum else IT.run(out, v, base, case, an.V, an.rho)
    if ini is not None:
        v = dict(v, loads_output=True)
    net = None
    if v.get("loads_output") and an.stations:                           # net station loads of loads_method
        from ..loads_net import _report_source, mam_terms, methods_from, nodal_mass_model
        nm, why = nodal_mass_model(case)
        meths, notes = methods_from(v), []
        if nl is not None and an._st["method"] != "aero":  # the internal load of an element is not that of its spring
            meths = [m for m in meths if m not in ("mdm", "mam")] or ["fsm"]
            notes.append("summation of forces only: the other methods take the nonlinear elements as linear springs")
        if nm is None or an._st["method"] == "aero":
            meths = ["aero"] if an._st["method"] == "aero" else [m for m in meths if m != "mam"]
        elif "mam" in meths:
            try:
                terms = mam_terms(case, nm, an.stations, tab)
                an.add_stations_mam(terms, None if tab is None else tab.k)
                notes.append("mam operator: " + terms["note"])
            except ValueError as e:
                meths.remove("mam")
                notes.append(f"mam not available: {e}")
        if nm is not None:
            _report_source(out, nm, why)
        net = {"nm": nm, "why": why, "methods": meths, "notes": notes}
    out.log(f"transient/{v['mode']}: {len(an.loads)} load(s), {len(an.stores)} store(s), "
            + (f"{len(an.control.commands)} control command(s), " if moved else "")
            + ("in vacuo" if an.vacuum else f"V = {an.V:g} m/s, rho = {an.rho:.5g} kg/m^3, q = {an.q:.6g} Pa"))
    _describe(out, an)
    warnings: list[str] = []
    store_res = _store_report(out, an) if an.stores else None
    if store_res is not None and not store_res["basis_converged"]:
        warnings.append("the retained modes do not represent the store mass change within "
                        f"{100 * store_res['tolerance']:g} %: keep more modes")
    t_run = float(v["t_end"]) if v.get("t_end") is not None else lin.default_t_end()
    worst, msg, rinfo = _stability(out, lin, t_run, nl is not None)
    if msg:
        warnings.append(msg)
    comp = completeness(out, lin if nl is None else an, warnings)

    r1 = None
    if nl is None:
        r = an.run(v.get("t_end"), v.get("dt"))
    else:
        dt = float(v["dt"]) if v.get("dt") is not None else lin.default_dt(t_run)
        r1 = lin.run(t_run, dt)
        try:
            r = an.run(t_run, dt)
        except ResponseDiverged as exc:
            raise response_elements.diverged(exc) from None
    for w in r.info["warnings"]:
        out.log("  warning: " + w)
    warnings += r.info["warnings"]
    out.log(f"integration: {INTEGRATOR}; dt = {r.info['dt']:.6g} s, t_end = {r.info['t_end']:.6g} s, "
            f"{r.info['steps']} steps" + (f", phases start at {', '.join(f'{x:g}' for x in r.info['phase_times'])} s"
                                          if len(r.info["phase_times"]) > 1 else ""))

    # series: loads, accelerations, displacements, load factor, station loads, velocities, modal coordinates
    series = {f"F:{n}": r.u[:, j] for j, n in enumerate(an._inputs()[0])}
    series.update(command_series(an, r))
    for a in moved:
        series[f"{a.name} [deg]"] = np.degrees(r.series(a.name))
    fs = {}
    if moved and an.n_rigid:                              # free flight: bank angle, sideslip, ...
        from ..maneuver import flight_states
        from .response import lateral_peaks, signed_peak, state_series
        fs = flight_states(r, an.V, an)
        series.update(state_series(fs))
    signals = set() if an.control is None else set(an.control.signals())
    phys = [l for l in r.labels if l not in signals and not l.startswith(("eta:", "etad:", "etadd:", PREFIX, FORCE_PREFIX))]
    order = ([l for l in phys if l.startswith("acc:")] + [l for l in phys if l.startswith("disp:")]
             + [l for l in phys if l == "dnz"]
             + [l for l in phys if not l.startswith(("acc:", "disp:", "vel:")) and l != "dnz"]
             + [l for l in phys if l.startswith("vel:")])
    own = {}
    if nl is not None:
        own = nl.series(r.info["deflection"], r.info["force"], np.stack([r1.series(f"eta:{n}") for n in an.names], axis=1), r1.t)
        series.update(own)
    for l in order:
        series[l] = r.series(l)
        if nl is not None and not l.startswith("vel:"):
            series[l + response_elements.LINEAR] = r1.series(l)
    for n in an.names:
        series[f"eta:{n}"] = r.series(f"eta:{n}")
    for a in moved:                                                     # control rotation [rad] for the 3-D view
        series[f"eta:{a.name}"] = r.series(a.name)
    title = ("Store ejection" if v["mode"] == "eject" else "Response to applied nodal loads" if an.loads
             else "Response to control commands") + (" with control commands" if moved and (an.loads or an.stores) else "") + \
            (" (in vacuo)" if an.vacuum else f", V = {an.V:g} m/s")
    meta = {"mode": v["mode"], "in_vacuo": an.vacuum, "V": an.V if not an.vacuum else 0.0, "q": an.q,
            "dt": r.info["dt"], "release_times": r.info["phase_times"][1:],
            "loads": "incremental from the trimmed steady state"}
    units = {k: _unit(k) for k in series if _unit(k)}
    if nl is not None:
        units.update(nl.units())
        title += ", nonlinear elements"
        quiet = max([h.t_last for h in an._all_inputs()[1]] + [0.0])
        gap = _worst_root(lin.with_stiffness(nl.stiffness(an.K, "gap")))
        warnings += nl.report(out, an.K, r.t, own, r.info["events"], quiet, gap["max_real_root"])
        nl.gap_root(out, gap["max_real_root"], gap["mode"])
    write_timehist(out, "transient", r.t, series, title, meta, units)
    if net is not None:                               # peaks + correlated loads of every method (flaap.loads_net)
        from ..loads_net import net_peaks
        sm = an._st["method"]
        net_peaks(out, v, "transient", r.t, r.labels, r.series, an.stations, net["methods"], case, net["nm"],
                  net["why"], net["notes"],
                  note=("fsm / mam include the applied nodal forces outboard of the station and the inertia of "
                        "stores outside the FE mass" if sm != "aero" else ""), initial=ini,
                  nz=r.series("dnz") if "dnz" in r.labels else None)
    if v.get("element_stress"):
        from ..stress_history import transient as transient_stress
        out.stage("Element stresses")
        transient_stress(out, v, case, an, tab, float(r.info["t_end"]), float(r.info["dt"]), title, initial=ini)

    # steady state under the loads that stay on (restrained models)
    static = None
    hist = an._all_inputs()[1]
    if nl is None and any(h.final != 0.0 for h in hist) and not an.n_rigid and an.omega_min() > 0 and worst <= 1e-6 * max(
            an.omega_max(), 1.0) and float(np.min(an.modal_frequencies(an.phase_times()[-1] + 1.0))) > 1e-6:
        try:
            full = an.static_solution()
            static = {l: full[l] for l in order if l in full and not l.startswith(("acc:", "vel:"))}
        except (ValueError, np.linalg.LinAlgError):
            static = None

    pk = {l: r.peak(l) for l in order}
    ex = {l: r.extremes(l) for l in order}
    s = out.summary
    s.update({"in_vacuo": an.vacuum, "integrator": INTEGRATOR, "dt": _num(r.info["dt"]), "t_end": _num(r.info["t_end"]),
              "steps": r.info["steps"]})
    decayed = s.get("response_decayed")                   # of the nonlinear run (its own histories)
    _decay_keys(out, rinfo, t_run)
    if decayed is not None:
        s["response_decayed"] = decayed
    if not an.vacuum:
        s.update({"velocity": an.V, "density": _num(an.rho), "dynamic_pressure": _num(an.q)})
    input_summary(s, an, store_res, comp)
    s["peak"] = {l: _num(abs(pk[l][0])) for l in order}
    s["peak_time"] = {l: _num(pk[l][1]) for l in order}
    if nl is not None:
        s["peak_linear"] = {l: _num(abs(r1.peak(l)[0])) for l in order}
    s["max"] = {l: _num(ex[l][0]) for l in order}
    s["min"] = {l: _num(ex[l][1]) for l in order}
    s["final"] = {l: _num(r.series(l)[-1]) for l in order if not l.startswith(("acc:", "vel:"))}
    if static:
        s["static"] = {l: _num(x) for l, x in static.items()}
    if fs:
        lateral_peaks(s, fs)
        if "alpha" in fs:
            s["peak_alpha_deg"], s["peak_q_deg_s"] = (_num(signed_peak(np.degrees(fs[k]))) for k in ("alpha", "q"))
    if moved:                                             # signed, at the largest magnitude
        s["peak_controls_deg"] = {a.name: _num(float(np.degrees(r.peak(a.name)[0]))) for a in moved}
    if warnings:
        s["warnings"] = warnings
    s["assumptions"] = list(ASSUMPTIONS)
    if moved:
        s["assumptions"].append("the control commands act on the increments through a linear actuator, without a control law")
        if not np.any(an.control.M_ctrl):
            s["assumptions"].append("the moving controls have no mass of their own (control_mass, hinge_inertia, "
                                    "hinge_static_moment are not given)")
    if nl is not None:
        s["assumptions"][0] = response_elements.ASSUMPTION
        s["max_real_root_note"] += "; for the model with every nonlinear element at its outer stiffness"
    from .response import add_loads_basis
    add_loads_basis(s, "transient")

    rows = [f"{'output':<28s} {'peak':>13s} {'t_peak [s]':>11s} {'max':>13s} {'min':>13s}"
            + (f" {'steady state':>13s}" if static else "") + (f" {'linear peak':>13s}" if r1 else "")]
    for l in order:
        rows.append(f"{l:<28s} {pk[l][0]:13.5e} {pk[l][1]:11.5f} {ex[l][0]:13.5e} {ex[l][1]:13.5e}"
                    + (f" {static[l]:13.5e}" if static and l in static else "")
                    + (f" {r1.peak(l)[0]:13.5e}" if r1 else ""))
    out.log("\n".join(rows))
    if v.get("plots", True):
        _figures(out, an, r, series, static)
        if nl is not None:
            nl.figure(out, own)
        plot_modes(out, case)
