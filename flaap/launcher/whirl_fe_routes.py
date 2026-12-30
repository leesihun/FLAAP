"""Route ``whirl`` mode ``airframe``: rotors (``rotorN``) on the elastic airframe (physics in
:mod:`flaap.whirl_fe`, keys in :mod:`flaap.launcher.whirl_spec`).

Outputs (output contract of :func:`flaap.launcher.runner.write_flutter`):

* ``flutter_whirl_<coupling>.txt`` (``coupled``, ``rotor``, ``wing``; all three with ``whirl_coupling
  compare``): V-g / V-f of the structural modes + mount DOFs, identified points with the per-rotor whirl
  index (+1 forward, -1 backward) and ``point_modes`` (system vector, names = modes and mount DOFs);
* ``results.txt``: ``flutter_whirl_<coupling>`` (critical speed, frequency, mode, ``whirl_direction``),
  ``whirl_derivatives_<coupling>`` (per rotor, at the critical point, rotor axes pitch / yaw / axial),
  ``whirl_airframe`` (rotors, nodes, mounts, uncoupled mount frequencies), ``whirl_rpm`` and ``whirl_map``;
* ``curves_whirl_trim.txt`` (per rotor over the speed sweep: collective, thrust, v_i, shaft torque, through-flow
  V_n + v_i and the momentum residual; not with ``whirl_coupling wing_aero_only``);
* ``curves_whirl_rpm.txt`` / ``curves_whirl_rpm_freq.txt`` (damping / frequency over the rotor speed at
  ``velocity``), ``curves_whirl_map.txt`` (critical speed over the mount stiffness scales) and
  ``figures/whirl_map.png``.

Validation status: reference levels 1 (experiment) and 2 (other code) are missing for the coupled case
(see validation/propeller_whirl); the rigid-pylon limit reproduces modes forward / upward
(``tests/test_whirl_fe.py``).
"""
from __future__ import annotations

import math

import numpy as np

from .. import whirl as W
from .. import whirl_fe as WF
from .builder import build_case, density, velocity_range
from .runner import Output, _num, _plt, gaf_table, jlist, write_aero_mesh, write_curves, write_flutter, write_modes
from .whirl_spec import AIRFRAME_DEFAULTS, rotor_specs

ASSUMPTIONS = (
    "rigid blades (no flap / lag / torsion): blade-mode coupled whirl, air / ground resonance out of scope",
    "quasi-steady blade-element rotor aerodynamics (revolution-averaged, linear c_l clipped at cl_max, constant "
    "c_d0, no lift deficiency, no dynamic inflow, incompressible sections)",
    "rotor hub loads linearised about the trimmed state at each speed / rpm (central differences); static thrust "
    "and tilt preload stiffness not included",
    "wing unsteady aerodynamics from the GAF table Q(k, Mach) of the structural modes; no aerodynamic interference "
    "between the slipstream and the wing, the mount DOFs have no wing GAFs",
    "constant rotor speed; rotor mass / inertia from the structural model (in_model=true) or added at the hub",
)

KEY_OF = {"full": "whirl_coupled", "rotor_aero_only": "whirl_rotor", "wing_aero_only": "whirl_wing"}


def _defaults(v: dict) -> tuple[dict, dict]:
    """Route values with the structure / aero defaults (BASE_DEFAULTS) and AIRFRAME_DEFAULTS for missing keys."""
    from .specs import BASE_DEFAULTS
    v = dict(v)
    used = {}
    for k, d in {**BASE_DEFAULTS, **AIRFRAME_DEFAULTS}.items():
        if k not in v:
            v[k] = d
            used[k] = d
    return v, used


def build_rotors(specs: list[dict], modal, ids=None, log=None) -> list[WF.AttachedRotor]:
    """AttachedRotors on the modal model (node lookup, hub-rotation checks: CFG-WHIRL-018 / 019)."""
    from ..transient import find_node
    nodes = np.asarray(modal.nodes, float)
    shapes = np.asarray(modal.shapes, float)
    out = []
    for s in specs:
        try:
            idx = find_node(nodes, ids, node=s.get("node"), at=s.get("at"))
        except ValueError as exc:
            from ..errors import in_row
            from .words_spec import row_label
            new = in_row(s["key"], exc, f"CFG-WHIRL-018 {row_label(s['key'])}")
            raise (new if new is not None else ValueError(f"CFG-WHIRL-018 {s['key']}: {exc}")) from None
        rot = W.Rotor(blades=int(s["blades"]), radius=float(s["radius"]), chord=float(s["chord"]),
                      root_cutout=float(s["root_cutout"]), lift_slope=float(s["lift_slope"]), cd0=float(s["cd0"]),
                      twist_deg=float(s["twist"]), rpm=float(s["rpm"]), polar_inertia=float(s["polar_inertia"]),
                      mass=float(s["mass"]) if not s["in_model"] else 0.0, cl_max=float(s["cl_max"]),
                      n_radial=int(s["n_radial"]), n_azimuth=int(s["n_azimuth"]),
                      lift_slope_correction=s["lift_slope_correction"], compressibility=s["compressibility"],
                      sound_speed=float(s["sound_speed"]), unsteady=s["unsteady"])
        ar = WF.AttachedRotor(s["name"], rot, idx, np.asarray(s["axis"], float), np.asarray(s["hub"], float),
                              pivot=np.asarray(s["pivot"], float), in_model=bool(s["in_model"]),
                              diametral_inertia=s["diametral_inertia"],
                              mount=None if s["mount"] is None else tuple(s["mount"]),
                              mount_inertia=tuple(s["mount_inertia"]), mount_damping=float(s["mount_damping"]),
                              nacelle_mass=float(s["nacelle_mass"]), nacelle_cg=np.asarray(s["nacelle_cg"], float),
                              thrust=s["thrust"], collective_deg=s["collective_deg"], inflow=s["inflow"],
                              node_id=None if ids is None else int(np.asarray(ids)[idx]), torque=s.get("torque"))
        if ar.mount is None:
            # the tilt of the hub comes from the node rotations only: they must be in the mode shapes
            rot_part = shapes[idx, 3:6, :]
            amp = [float(np.abs(a @ rot_part).max()) for a in ar.axes]
            ref = max(float(np.abs(shapes[:, 3:6, :]).max()), 1e-300)
            miss = [WF.LOCAL_NAMES[j] for j in range(2) if amp[j] <= 1e-9 * ref]
            if len(miss) == 2:
                raise ValueError(f"CFG-WHIRL-019 {s['key']}: node {ar.node_id or idx + 1} has no rotation about "
                                 "the rotor tilt axes in the mode shapes (e.g. a beam or plate model without these "
                                 "DOFs): add a nacelle mount (mount=k_pitch,k_yaw, in_model=false, mass=...)")
            if miss and log:
                log(f"WARNING CFG-WHIRL-019 {s['key']}: node {ar.node_id or idx + 1} has no {' / '.join(miss)} "
                    "rotation in the mode shapes: that tilt of the hub is rigid (no gyroscopic coupling through "
                    "it); use a mount (mount=k_pitch,k_yaw) to give the nacelle that freedom")
        out.append(ar)
    return out


def _title(v: dict) -> str:
    t = v.get("title") or "Whirl flutter on the elastic airframe"
    return ", ".join(str(x) for x in t) if isinstance(t, (list, tuple)) else str(t)


def _rotor_lines(out: Output, aw: WF.AirframeWhirl):
    info = []
    for i, ar in enumerate(aw.rotors):
        rot = ar.rotor
        d = {"name": ar.name, "node": ar.node_id if ar.node_id is not None else ar.node + 1,
             "position": jlist(aw.nodes[ar.node], 5), "axis": jlist(ar.axis, 5), "hub": jlist(ar.hub, 5),
             "radius": rot.radius, "blades": rot.blades, "rpm": rot.rpm, "tip_speed": _num(rot.tip_speed),
             "polar_inertia": rot.polar_inertia, "in_model": ar.in_model, "inflow": ar.inflow,
             "trim": (f"thrust {ar.thrust:g} N" if ar.thrust is not None else
                      f"torque {ar.torque:g} N m" + (" (windmilling)" if ar.torque == 0 else "")
                      if ar.torque is not None else f"collective {ar.collective_deg:g} deg")}
        if rot.aero_label():
            d["section_aero"] = rot.aero_label()
        if not ar.in_model:
            d.update({"mass": rot.mass, "diametral_inertia": _num(ar.I_d)})
        if ar.mount is not None:
            It = ar.tilt_inertia()
            f = [math.sqrt(k / I) / (2 * math.pi) if I > 0 else float("nan") for k, I in zip(ar.mount, It)]
            d.update({"mount": jlist(ar.mount), "pivot": jlist(ar.pivot, 5), "tilt_inertia": jlist(It, 5),
                      "mount_hz": jlist(f, 5), "mount_damping": ar.mount_damping})
            if abs(It[0] - It[1]) < 1e-9 * max(It[0], 1e-300) and abs(ar.mount[0] - ar.mount[1]) < 1e-9 * ar.mount[0]:
                fb, ff = W.gyroscopic_frequencies(It[0], ar.mount[0], rot.polar_inertia, rot.omega)
                d["gyro_split_hz"] = {"backward": _num(fb), "forward": _num(ff)}
        info.append(d)
        out.log(f"{ar.name}: node {d['node']} at {d['position']}, axis {d['axis']}, hub offset {d['hub']} m; "
                f"R = {rot.radius:g} m, {rot.blades} blades, rpm {rot.rpm:g} (Omega R {rot.tip_speed:.4g} m/s), "
                f"I_p = {rot.polar_inertia:g} kg m^2, " + ("in the structural model" if ar.in_model else
                                                          f"added: m = {rot.mass:g} kg, I_d = {ar.I_d:g} kg m^2")
                + f"; {d['trim']}, inflow {ar.inflow}")
        if rot.aero_label():
            out.log(f"  section aerodynamics: {rot.aero_label()}")
        if ar.mount is not None:
            out.log(f"  mount: k = {ar.mount[0]:.4g} / {ar.mount[1]:.4g} N m/rad (pitch / yaw), tilt inertia "
                    f"{d['tilt_inertia'][0]:.4g} / {d['tilt_inertia'][1]:.4g} kg m^2 -> uncoupled "
                    f"{d['mount_hz'][0]:.4g} / {d['mount_hz'][1]:.4g} Hz, zeta {ar.mount_damping:g}")
    return info


def _whirl_points(aw, r, rpm_scale=1.0):
    """extra point columns (per-rotor whirl index of the identified roots) and the point_modes hook."""
    cols, vecs = [], []
    for p in r.points:
        z = WF.critical_vector(r, p) if np.isfinite(p.velocity) else None
        idx = [aw.whirl_index(i, z, rpm_scale) for i in range(len(aw.rotors))] if z is not None else []
        cols.append({"whirl": _num(idx[0], 4) if idx else None,
                     "whirl_rotors": [_num(x, 4) for x in idx]})
        vecs.append((z, idx))

    def hook(modes, pts):
        for i, (p, (z, idx)) in enumerate(zip(r.points, vecs)):
            if z is None or i >= 12:
                continue
            modes.append({"point": i, "re": jlist(z.real, 6), "im": jlist(z.imag, 6), "names": list(aw.names),
                          "kind": p.kind, "velocity": _num(p.velocity), "freq_hz": _num(p.freq_hz),
                          "whirl": [W.direction_name(x) for x in idx]})
    return cols, hook


def _derivs(aw, i, V, rpm_scale=1.0) -> dict:
    d = WF.derivative_summary(aw, i, V, rpm_scale)
    from .whirl_routes import _clean
    rot = aw.rotors[i].rotor
    om = abs(rot.omega * rpm_scale)
    d["thrust"] = _clean(d["thrust"], aw.rho * rot.disk_area * (om * rot.radius) ** 2)
    d["induced"] = _clean(d["induced"], om * rot.radius)
    return {"velocity": _num(d["velocity"]), "rpm": _num(d["rpm"]), "collective_deg": _num(d["collective_deg"]),
            "thrust": _num(d["thrust"]), "torque": _num(d["torque"]), "induced_velocity": _num(d["induced"]),
            "through_flow": _num(d["through_flow"]), "momentum_residual": _num(d["momentum_residual"]),
            "inflow_status": d["inflow_status"],
            "axes": "pitch a1, yaw a2 (rotor axes, about the pivot)",
            "K_moment_angle": jlist(d["K_moment_angle"], 6), "C_moment_rate": jlist(d["C_moment_rate"], 6),
            "K_force_angle": jlist(d["K_force_angle"], 6), "C_force_rate": jlist(d["C_force_rate"], 6),
            "C_force_velocity": jlist(d["C_force_velocity"], 6),
            "C_moment_velocity": jlist(d["C_moment_velocity"], 6),
            "C_thrust_axial_velocity": _num(d["C_thrust_axial_velocity"]),
            "pivot_loads_local": jlist(d["f0_local"], 6)}


def _speed_sweep(out, aw, V, tab, coupling, title, wg):
    key = KEY_OF[coupling]
    r = aw.speed_sweep(V, tab, coupling, method=f"{title} - {WF.COUPLING_TITLES[coupling]}")
    if wg is not None:
        from ..flutter import identify
        identify(r, weak_g=float(wg))
        fmax = float(np.nanmax(r.freq)) if np.any(np.isfinite(r.freq)) else 0.0
        for p in r.points:
            if p.freq_hz < 1e-3 * max(fmax, 1e-9) and p.kind == "flutter":
                p.kind = "divergence"
    cols, hook = _whirl_points(aw, r)
    c = r.critical()
    extra_sum = {"coupling": coupling}
    if c is not None:
        idx = aw.critical_whirl(r, c)
        extra_sum["whirl_direction"] = W.direction_name(idx[0]) if idx else None
        extra_sum["whirl_index"] = [_num(x, 4) for x in idx]
        extra_sum["whirl_direction_rotors"] = {ar.name: W.direction_name(x) for ar, x in zip(aw.rotors, idx)}
    write_flutter(out, r, None, key, f"{title}: {WF.COUPLING_TITLES[coupling]}",
                  extra={"points": cols, "modes_hook": hook, "summary": extra_sum,
                         "data": {"coupling": coupling, "rotors": [ar.name for ar in aw.rotors]}})
    from ..flutter import tracking_warnings
    from .whirl_routes import add_summary_warnings
    add_summary_warnings(out, tracking_warnings(r))
    if c is not None:
        out.log(f"  => {coupling}: {c.kind} V = {c.velocity:.5g} m/s, f = {c.freq_hz:.5g} Hz, branch "
                f"{c.branch + 1} ({r.names[c.branch]}), whirl " + ", ".join(
                    f"{n}: {d}" for n, d in extra_sum["whirl_direction_rotors"].items()))
        if np.isfinite(c.velocity) and c.velocity > 0 and coupling != "wing_aero_only":
            out.summary[f"whirl_derivatives_{key[6:]}"] = {ar.name: _derivs(aw, i, c.velocity)
                                                          for i, ar in enumerate(aw.rotors)}
    else:
        out.log(f"  => {coupling}: no instability over {V[0]:g} .. {V[-1]:g} m/s")
    return r, c


def _trim_output(out: Output, aw, V, title):
    """``curves_whirl_trim.txt``: trimmed state of every rotor over the speed sweep (collective, thrust, v_i, shaft
    torque, through-flow V_n + v_i, momentum residual; columns prefixed with the rotor name), and a warning when the
    momentum inflow of an operating point was clamped or did not converge."""
    from .whirl_routes import TRIM_NO_PLOT, add_summary_warnings, trim_curves
    cols, no_plot, msgs = {}, [], []
    for i, ar in enumerate(aw.rotors):
        ops = aw.trim_ops(i, V)
        rot = ar.rotor
        pre = f"{ar.name} " if len(aw.rotors) > 1 else ""
        cols.update(trim_curves(ops, aw.rho * rot.disk_area * rot.tip_speed ** 2, rot.tip_speed, rot.radius, pre))
        no_plot += [pre + k for k in TRIM_NO_PLOT]
        msgs.append(W.inflow_warning(ops, ar.name))
    write_curves(out, "whirl_trim", V, cols, f"{title}: rotor trim over the sweep", xlabel="V [m/s]",
                 ylabel="collective, thrust, v_i", no_plot=tuple(no_plot))
    msgs = [m for m in msgs if m]
    if msgs:
        add_summary_warnings(out, msgs)
        for m in msgs:
            out.log("WARNING: " + m)


def route_whirl_airframe(out: Output, v: dict, base) -> None:
    from ..nodal_loads import node_ids
    v, _ = _defaults(v)
    title = _title(v)
    coupling = str(v["whirl_coupling"]).lower()
    mirror_same = str(v["rotor_mirror_sense"]).lower() == "same"
    sym = str(v.get("symmetry", "none")).lower()
    out.log("whirl flutter of rotors on the elastic airframe (mode airframe)")
    out.log("model assumptions:")
    for a in ASSUMPTIONS:
        out.log("  - " + a)
    specs = rotor_specs(v)
    if not specs:
        raise ValueError("CFG-WHIRL-009: whirl/airframe needs at least one rotorN line")
    need_aero = coupling != "rotor_aero_only"
    case = build_case(v, base, need_aero=need_aero, log=out.log)
    write_modes(out, case)
    if need_aero:
        write_aero_mesh(out, case)
    modal = case.modal
    M, K, C = np.asarray(case.M, float), np.asarray(case.K, float), np.asarray(case.C(), float)
    nm = M.shape[0]
    shapes = np.asarray(modal.shapes, float)
    if shapes.ndim != 3 or shapes.shape[1] != 6 or shapes.shape[2] < nm:
        raise ValueError("whirl/airframe needs nodal mode shapes (nodes x 6 x modes) for every generalized "
                         f"coordinate; got {shapes.shape} for {nm} coordinates (controls / hinges not supported)")
    try:
        ids = node_ids(case)
    except Exception:                                                     # noqa: BLE001
        ids = getattr(modal, "node_ids", None)
    rotors = build_rotors(specs, modal, ids, log=out.log)
    rho = density(v)
    aw = WF.AirframeWhirl(M, K, C, modal.nodes, shapes[:, :, :nm], rotors, rho,
                          names=list(case.names)[:nm], mirror_same=mirror_same and sym != "none")
    mm = v.get("map_modes")
    if mm is not None and not aw.beta:
        aw.map_modes = tuple(int(x) - 1 for x in mm)
    out.summary["density"] = rho
    info = _rotor_lines(out, aw)
    out.summary["whirl_airframe"] = {"coupling": coupling, "symmetry": sym, "nmodes": nm,
                                     "mount_dofs": int(aw.nz - nm), "names": list(aw.names),
                                     "mirror_sense": "same (averaged)" if aw.mirror_same else
                                     ("opposite" if sym != "none" else "full span"),
                                     "rotors": info}
    if sym != "none":
        out.log(f"half model ({sym}): the mirrored rotor turns in the "
                + ("same sense: rotor terms averaged over both senses (gyroscopic couples cancel)" if aw.mirror_same
                   else "opposite sense (exact mirror image)"))
    tab = None
    if need_aero:
        tab = gaf_table(out, case)
        out.log(f"wing GAF table: Mach {case.mach:g}, {tab.k.size} reduced frequencies up to k = {tab.k.max():.3g}, "
                f"b_ref = {tab.bref:g} m")
    out.stage("Whirl flutter solution")
    V = velocity_range(v)
    wg = v.get("weak_crossing_g")
    runs = ("rotor_aero_only", "wing_aero_only", "full") if coupling == "compare" else (coupling,)
    crit = {}
    for cp in runs:
        r, c = _speed_sweep(out, aw, V, tab if cp != "rotor_aero_only" else None, cp, title, wg)
        crit[cp] = (r, c)
    if coupling == "compare":
        out.summary["whirl_compare"] = {
            KEY_OF[cp][6:]: (None if c is None else {"velocity": _num(c.velocity), "freq_hz": _num(c.freq_hz),
                                                     "mode": int(c.branch) + 1, "name": r.names[c.branch],
                                                     "kind": c.kind}) for cp, (r, c) in crit.items()}
    main = "full" if coupling == "compare" else coupling
    if any(cp != "wing_aero_only" for cp in runs):
        _trim_output(out, aw, V, title)

    # ------------------------------------------------------------ rpm sweep at `velocity`
    rr = v.get("rpm_range")
    if rr is not None:
        Vr = float(v["velocity"])
        ref = abs(aw.rotors[0].rotor.rpm)
        rpm_abs = np.linspace(float(rr[0]), float(rr[1]), int(rr[2]))
        sc = rpm_abs / ref
        rs = aw.rpm_sweep(Vr, sc, tab if main != "rotor_aero_only" else None, main)
        c = rs.critical()
        names = list(rs.names)
        write_curves(out, "whirl_rpm", rpm_abs, {names[b]: rs.g[:, b] for b in range(rs.g.shape[1])},
                     f"{title}: damping over the rotor speed at V = {Vr:g} m/s ({WF.COUPLING_TITLES[main]})",
                     xlabel=f"|rpm| of {aw.rotors[0].name}", ylabel="g",
                     meta={"velocity": Vr, "coupling": main, "rpm_scale": jlist(sc, 6)})
        write_curves(out, "whirl_rpm_freq", rpm_abs, {names[b]: rs.freq[:, b] for b in range(rs.freq.shape[1])},
                     f"{title}: frequency over the rotor speed at V = {Vr:g} m/s", xlabel=f"|rpm| of "
                     f"{aw.rotors[0].name}", ylabel="f [Hz]", meta={"velocity": Vr, "coupling": main})
        s = {"velocity": Vr, "coupling": main, "rpm_range": [float(rr[0]), float(rr[1]), int(rr[2])]}
        if c is not None and np.isfinite(c.velocity):
            idx = aw.critical_whirl(rs, c, c.velocity)
            s.update({"kind": c.kind, "rpm": _num(c.velocity * ref), "freq_hz": _num(c.freq_hz),
                      "mode": int(c.branch) + 1, "name": names[c.branch],
                      "whirl_direction": W.direction_name(idx[0]) if idx else None})
            out.log(f"rpm sweep at V = {Vr:g} m/s: {c.kind} at |rpm| = {c.velocity * ref:.5g}, f = {c.freq_hz:.5g} Hz "
                    f"({names[c.branch]}), {s['whirl_direction']} whirl")
        else:
            s["kind"] = "stable"
            out.log(f"rpm sweep at V = {Vr:g} m/s: no instability for |rpm| {rr[0]:g} .. {rr[1]:g}")
        out.summary["whirl_rpm"] = s

    # ------------------------------------------------------------ stability map
    ms = v.get("map_scales")
    if ms is not None:
        s_ = np.geomspace(float(ms[0]), float(ms[1]), int(ms[2]))
        out.log(f"stability map: {s_.size} x {s_.size} stiffness scales ({WF.COUPLING_TITLES[main]})")
        Vc, Fc, Wc = aw.stability_map(V, s_, s_, tab if main != "rotor_aero_only" else None, main, log=out.log)
        if aw.beta:
            i0 = min(aw.beta)
            ar = aw.rotors[i0]
            It = ar.tilt_inertia()
            f1 = np.sqrt(ar.mount[0] * s_ / It[0]) / (2 * np.pi)
            f2 = np.sqrt(ar.mount[1] * s_ / It[1]) / (2 * np.pi)
            lab = (f"{ar.name} pitch mount frequency [Hz]", f"{ar.name} yaw mount frequency [Hz]")
        else:
            m1, m2 = aw.map_modes
            w = np.sqrt(np.maximum(np.diag(K) / np.diag(M), 0.0)) / (2 * np.pi)
            f1, f2 = w[m1] * np.sqrt(s_), w[m2] * np.sqrt(s_)
            lab = (f"mode {m1 + 1} frequency [Hz] (stiffness scaled)", f"mode {m2 + 1} frequency [Hz]")
        write_curves(out, "whirl_map", f1, {f"{lab[1].split(' [')[0]} {y:.4g} Hz": Vc[:, j] for j, y in enumerate(f2)},
                     f"{title}: critical speed over the mount stiffness", xlabel=lab[0], ylabel="V_crit [m/s]",
                     meta={"scales": jlist(s_, 6), "f_pitch": jlist(f1, 6), "f_yaw": jlist(f2, 6),
                           "freq_hz": jlist(Fc, 5), "whirl_index": jlist(Wc, 4), "coupling": main,
                           "velocities": [float(V[0]), float(V[-1]), int(V.size)]})
        ok = np.isfinite(Vc)
        out.summary["whirl_map"] = {"coupling": main, "scales": [float(ms[0]), float(ms[1]), int(ms[2])],
                                    "stable_cells": int((~ok).sum()), "cells": int(ok.size),
                                    "min_velocity": _num(float(np.nanmin(Vc))) if ok.any() else None}
        if ok.any():
            a, b = np.unravel_index(np.nanargmin(Vc), Vc.shape)
            out.summary["whirl_map"].update({"at_scale": [_num(s_[a]), _num(s_[b])],
                                             "at_freq_hz": [_num(f1[a]), _num(f2[b])],
                                             "freq_hz": _num(Fc[a, b]),
                                             "whirl_direction": W.direction_name(Wc[a, b])
                                             if np.isfinite(Wc[a, b]) else None})
        if v.get("plots", True):
            plt = _plt()
            fig, ax = plt.subplots(figsize=(6.2, 5))
            Z = np.ma.masked_invalid(Vc.T)
            pc = ax.pcolormesh(f1, f2, Z, shading="nearest", cmap="viridis")
            fig.colorbar(pc, ax=ax, label="critical speed [m/s]")
            st = np.argwhere(~ok)
            if st.size:
                ax.plot(f1[st[:, 0]], f2[st[:, 1]], "s", mfc="none", mec="0.5", ms=7,
                        label=f"stable up to {V[-1]:g} m/s")
            fw = np.argwhere(ok & (Wc > 0.05))
            bw = np.argwhere(ok & (Wc < -0.05))
            if fw.size:
                ax.plot(f1[fw[:, 0]], f2[fw[:, 1]], "^", color="w", ms=4, label="forward whirl")
            if bw.size:
                ax.plot(f1[bw[:, 0]], f2[bw[:, 1]], "v", color="k", ms=4, label="backward whirl")
            from matplotlib.ticker import FormatStrFormatter, NullFormatter
            ax.set_xscale("log"); ax.set_yscale("log")
            ax.set_xticks(f1[::max(1, f1.size // 5)]); ax.set_yticks(f2[::max(1, f2.size // 5)])
            for a in (ax.xaxis, ax.yaxis):
                a.set_major_formatter(FormatStrFormatter("%.3g"))
                a.set_minor_formatter(NullFormatter())
            ax.set_xlabel(lab[0]); ax.set_ylabel(lab[1]); ax.set_title(f"{title}\ncritical speed over the mount frequencies",
                                                                           fontsize=9)
            ax.legend(fontsize=7, loc="upper right", framealpha=0.9)
            out.savefig(fig, "whirl_map.png", f"{title}: stability map (critical speed)")
