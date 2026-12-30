"""Route ``whirl``: propeller / rotor whirl flutter (see :mod:`flaap.whirl`).

Writes the flutter output contract (``flutter_whirl.txt``, same layout as
:func:`flaap.launcher.runner.write_flutter`, with an extra ``whirl`` column in the
identified points: +1 forward, -1 backward whirl), ``curves_whirl_trim.txt``
(collective, thrust, inflow, shaft torque, through-flow V_n + v_i and momentum residual
over the sweep), ``curves_whirl_index.txt`` and
``figures/flutter_whirl.png``.

Validation: NASA TN D-1807 propeller whirl test, 55 measured points
(validation/80_whirl_forward_prop_tnd1807, run_tnd1807.py).
"""
from __future__ import annotations

import numpy as np

from .. import whirl as W
from .builder import density, velocity_range
from .runner import Output, _num, _plt, jlist, write_curves
from .whirl_spec import (WHIRL_DEFAULTS, WHIRL_MODE_DEFAULTS, rotor_aero_from_values, uses_coupled_model,
                         wing_mode_specs)

ASSUMPTIONS = (
    "rigid blades by default (rotor_flap rigid); rotor_flap hinged / gimballed adds the flap DOFs (collective + two "
    "cyclic multiblade coordinates, pitch-flap coupling delta_3); no lag / torsion: air / ground resonance and "
    "lead-lag coupled whirl are out of scope",
    "quasi-steady blade-element aerodynamics: linear c_l (clipped at cl_max), constant c_d0, no dynamic inflow; "
    "by default no lift deficiency and incompressible (rotor_aero / rotor_unsteady / rotor_compressibility: opt-in "
    "finite-blade factor, Prandtl-Glauert, Theodorsen lag of the 1/rev harmonics)",
    "hub loads averaged over one revolution (constant-coefficient model; exact for >= 3 blades in axial flow)",
    "aerodynamic stiffness / damping by central finite differences of the pivot moments",
    "linearised about the undeflected shaft (static tilt reported, its preload stiffness not included)",
    "rigid pivot support (no wing / airframe modes), constant rotor speed (rotor_lag, rotor_speed_dof and support "
    "wing_modes switch to the coupled model, flaap.whirl_coupled)",
    "compared with NASA TN D-1807 (55 propeller whirl test points, validation/80_whirl_forward_prop_tnd1807): with "
    "c_l_alpha 2 pi the strip theory is conservative (flutter speed -29 % mean, -42 .. -20 %; it over-predicts the "
    "cross-stiffness about 2x); rotor_aero theodorsen_lag + rotor_lift_slope_correction aspect_ratio gives -3.7 % mean "
    "(-22 .. +10 %), partly by compensation (both direct and cross stiffness then below the measured values)",
)


COUPLED_ASSUMPTIONS = (
    "coupled model (flaap.whirl_coupled): the inertia of the rotating parts from one numeric Lagrangian of point "
    "masses (hub ring, blade masses matching M_b, S_beta, I_beta about the flap hinge and S_zeta, I_zeta about the "
    "lag hinge), exact kinematics linearised and averaged over the azimuth (blades >= 3); rigid blades on hinges "
    "(an elastic blade by an equivalent hinge)",
    "blade-element generalised forces by virtual work on the same kinematics (the sections see the lag rate, the "
    "rotor-speed perturbation and the hub translation of the wing modes); trim of the undeflected rotor (no steady "
    "coning / lag in the linearisation base); the follower shaft torque enters through the rotation-vector "
    "parametrisation of the support (differs from the rigid-pylon model by +-torque/2 in the tilt cross terms when "
    "the torque is not zero)",
    "wing modes: generalised mass / stiffness / damping as given, rigid pylon, linear kinematics of the reference "
    "point; quasi-steady wing strip theory (no lift deficiency, no rotor-wing interference)",
)


def _pairs(x):
    x = [float(t) for t in (x if isinstance(x, (list, tuple)) else [x])]
    return tuple((x[i], x[i + 1]) for i in range(0, len(x) - 1, 2))


def build_coupled(v: dict, model):
    """CoupledWhirlModel of the resolved values (rotor_lag / rotor_speed_dof / support wing_modes) on the rotor and
    pylon of ``model`` (the WhirlModel of :func:`build_model`)."""
    from .. import whirl_coupled as WC
    rot = model.rotor
    lag = None
    if str(_get(v, "rotor_lag")).lower() == "hinged":
        off = v.get("rotor_lag_offset")
        S, I = v.get("rotor_lag_static_moment"), v.get("rotor_lag_inertia")
        nu = v.get("rotor_lag_frequency")
        lag = WC.LagBlade(mode="hinged", offset=rot.hinge_offset / rot.radius if off is None else float(off),
                          static_moment=None if S is None else float(S), inertia=None if I is None else float(I),
                          spring=float(v.get("rotor_lag_spring") or 0.0), frequency=None if nu is None else float(nu),
                          damping=float(_get(v, "rotor_lag_damping")),
                          damping_basis=str(_get(v, "rotor_lag_damping_basis")).lower(),
                          frequency_table=_pairs(v["rotor_lag_frequency_table"])
                          if v.get("rotor_lag_frequency_table") is not None else ())
    speed = WC.RotorSpeed(mode=str(_get(v, "rotor_speed_dof")).lower(),
                          stiffness=float(_get(v, "rotor_drive_stiffness")),
                          damping=float(_get(v, "rotor_drive_damping")))
    wing = None
    if str(_get(v, "support")).lower() == "wing_modes":
        modes = [WC.WingMode(name=m["name"], mass=m["mass"], stiffness=m["stiffness"], damping=m["damping"],
                             translation=tuple(m["translation"]), rotation=tuple(m["rotation"]))
                 for m in wing_mode_specs(v)]
        cg, ii = v.get("wing_pylon_cg"), v.get("wing_pylon_inertia")
        wing = WC.WingMount(modes=modes, pylon_mass=float(_get(v, "wing_pylon_mass")),
                            pylon_cg=(0.0, 0.0, 0.0) if cg is None else tuple(float(t) for t in cg),
                            pylon_inertia=(0.0, 0.0, 0.0) if ii is None else tuple(float(t) for t in ii),
                            span=float(_get(v, "wing_span")), chord=float(v.get("wing_chord") or 0.0),
                            lift_slope=float(_get(v, "wing_lift_slope")), cl0=float(_get(v, "wing_cl0")),
                            cd0=float(_get(v, "wing_cd0")), ac_offset=float(_get(v, "wing_ac_offset")),
                            bending_exponent=float(_get(v, "wing_bending_exponent")),
                            torsion_exponent=float(_get(v, "wing_torsion_exponent")))
    return WC.CoupledWhirlModel(rot, model.pylon, model.rho, inflow=model.inflow, lag=lag, speed=speed, wing=wing)


def _clean(x, scale):
    """``x`` with round-off removed: a value below 1e-9 of its natural scale is an exact zero (thrust and induced
    velocity of a rotor at zero collective are zero, the solver returns 1e-9 of round-off)."""
    x = float(x)
    return 0.0 if abs(x) < 1e-9 * scale else x


def add_summary_warnings(out, msgs):
    """Adds each message once to ``summary['warnings']`` (the list every route writes), so that the warnings
    of ``flutter_*.txt`` are in ``results.txt`` as well."""
    msgs = [str(m) for m in msgs if m]
    if not msgs:
        return
    lst = out.summary.get("warnings")
    lst = [] if lst in (None, "", []) else (lst if isinstance(lst, list) else [lst])
    out.summary["warnings"] = lst + [m for m in dict.fromkeys(msgs) if m not in lst]


def _scales(model):
    """Natural scales (thrust [N], velocity [m/s]) of the rotor: rho A (Omega R)^2 and Omega R."""
    rot = model.rotor
    return model.rho * rot.disk_area * rot.tip_speed ** 2, rot.tip_speed


TRIM_NO_PLOT = ("torque [N m]", "through-flow V_n + v_i [m/s]", "momentum residual [N]")


def trim_curves(ops, sT, sV, radius, prefix: str = "") -> dict:
    """Columns of ``curves_whirl_trim.txt`` for the operating points ``ops``: collective, thrust, induced velocity
    (plotted) and shaft torque, through-flow V_n + v_i (axial flow through the disk; V + v_i for a forward rotor)
    and the momentum residual 2 rho A v_i |V_rel - v_i e_s| - T (written, not plotted; a residual that is not ~0
    or a through-flow near 0 flags a rotor state outside momentum theory)."""
    p = prefix
    return {f"{p}collective [deg]": [o.collective_deg for o in ops],
            f"{p}thrust [kN]": [_clean(o.thrust, sT) / 1e3 for o in ops],
            f"{p}induced velocity [m/s]": [_clean(o.induced, sV) for o in ops],
            f"{p}torque [N m]": [_clean(o.torque, sT * radius) for o in ops],
            f"{p}through-flow V_n + v_i [m/s]": [o.through_flow for o in ops],
            f"{p}momentum residual [N]": [o.momentum_residual for o in ops]}


def _get(v: dict, k: str):
    return v.get(k, WHIRL_DEFAULTS.get(k))


def _root_cutout(v: dict) -> float:
    """rotor_root_cutout; in vacuo (no lifting blade) not below the flap hinge offset, which Rotor requires."""
    cut = float(_get(v, "rotor_root_cutout"))
    if bool(v.get("in_vacuo", False)) and str(_get(v, "rotor_flap")).lower() == "hinged":
        cut = max(cut, float(_get(v, "rotor_flap_offset")))
    return cut


def build_model(v: dict):
    """(WhirlModel, thrust, collective_deg, defaults_used) from resolved route values."""
    mode = str(v.get("mode", "forward")).lower()
    second = "yaw" if mode == "forward" else "roll"
    rotor = W.Rotor(blades=int(_get(v, "rotor_blades")), radius=float(_get(v, "rotor_radius")),
                    chord=float(_get(v, "rotor_chord")), root_cutout=_root_cutout(v),
                    lift_slope=float(_get(v, "rotor_lift_slope")), cd0=float(_get(v, "rotor_cd0")),
                    twist_deg=float(_get(v, "rotor_twist_deg")), rpm=float(_get(v, "rotor_rpm")),
                    polar_inertia=float(_get(v, "rotor_polar_inertia")), mass=float(_get(v, "rotor_mass")),
                    cl_max=float(_get(v, "rotor_cl_max")), n_radial=int(_get(v, "rotor_n_radial")),
                    n_azimuth=int(_get(v, "rotor_n_azimuth")), tip_end=float(_get(v, "rotor_tip_end")),
                    flap=str(_get(v, "rotor_flap")).lower(), flap_offset=float(_get(v, "rotor_flap_offset")),
                    blade_mass=float(_get(v, "rotor_blade_mass")),
                    blade_static_moment=float(_get(v, "rotor_blade_static_moment")),
                    blade_inertia=float(_get(v, "rotor_blade_inertia")), flap_spring=float(_get(v, "rotor_flap_spring")),
                    flap_damping=float(_get(v, "rotor_flap_damping")), delta3_deg=float(_get(v, "rotor_delta3_deg")),
                    **({"twist_table": _pairs(v["rotor_twist_table"])} if v.get("rotor_twist_table") is not None
                       else {}),
                    **rotor_aero_from_values(v))
    piv2, damp2 = v.get(f"pivot_distance_{second}"), v.get(f"pylon_{second}_damping")
    pylon = W.Pylon(orientation=mode, pivot_distance=float(_get(v, "pivot_distance")),
                    stiffness=(float(_get(v, "pylon_pitch_stiffness")), float(_get(v, f"pylon_{second}_stiffness"))),
                    inertia=(float(_get(v, "pylon_pitch_inertia")), float(_get(v, f"pylon_{second}_inertia"))),
                    damping=float(_get(v, "pylon_damping")),
                    pivot_distance_2=None if piv2 is None else float(piv2),
                    damping_2=None if damp2 is None else float(damp2))
    model = W.WhirlModel(rotor, pylon, density(v), inflow=str(_get(v, "rotor_inflow")).lower())
    if uses_coupled_model(v):
        model = build_coupled(v, model)
    used = {}
    thrust, coll = v.get("rotor_thrust"), v.get("collective_deg")
    if trim_torque(v) is not None:                       # torque trim (rotor_torque): read by the route
        if thrust is not None:
            raise ValueError("CFG-WHIRL-021: give rotor_thrust or rotor_torque, not both")
        return model, None, None, used
    if thrust is None and coll is None and not bool(v.get("in_vacuo", False)):     # in vacuo: no trim at all
        used = dict(WHIRL_MODE_DEFAULTS[mode])
        thrust = used.get("rotor_thrust")
        coll = used.get("collective_deg")
    return model, (None if thrust is None else float(thrust)), (None if coll is None else float(coll)), used


def trim_torque(v: dict):
    """Shaft-torque trim target [N m] of the resolved values (rotor_torque), or None."""
    t = v.get("rotor_torque")
    return None if t is None else float(t)


def _log_coupled(out, model, v):
    """Log lines and summary['coupled'] of the coupled model (lag, rotor speed, DOFs)."""
    rot = model.rotor
    info = {"dof": list(model.dof_labels), "rotor_speed_dof": model.speed.mode,
            "support": "pylon" if model.wing is None else "wing_modes"}
    if model.lag.on:
        e, S, I = model.lag_section()
        V = velocity_range(v, default=WHIRL_DEFAULTS["velocities"])
        nu0, nu1 = model.rotating_lag_frequency(float(V[0])), model.rotating_lag_frequency(float(V[-1]))
        out.log(f"lag hinges: e_zeta = {e:.4g} m (e/R {e / rot.radius:.4g}), S_zeta = {S:.4g} kg m, I_zeta = {I:.4g} "
                f"kg m^2, spring {model.lag_spring(float(V[0])):.4g} N m/rad, damping ratio {model.lag.damping:g}; "
                f"rotating lag frequency {nu0:.4g} /rev" + (f" .. {nu1:.4g} /rev over the sweep" if abs(nu1 - nu0)
                                                              > 1e-9 else "")
                + f"; fixed-frame vacuum (1 +- nu) Omega = {(1 - nu0) * abs(rot.omega) / (2 * np.pi):.4g} / "
                f"{(1 + nu0) * abs(rot.omega) / (2 * np.pi):.4g} Hz")
        info.update(lag_offset_m=_num(e), lag_static_moment=_num(S), lag_inertia=_num(I),
                    lag_frequency_per_rev=[_num(nu0), _num(nu1)])
    if model.speed.on:
        out.log(f"rotor speed DOF: {model.speed.mode}" + (
            f" (drive train K {model.speed.stiffness:g} N m/rad, C {model.speed.damping:g} N m s/rad)"
            if model.speed.mode == "drivetrain" else " (free-wheeling hub: windmilling rotor)"))
    out.log(f"coupled model: {model.ndof} DOF: {', '.join(model.dof_labels)}")
    out.summary["coupled"] = info


def _coupled_curves(out, model, res, V, title):
    """curves_whirl_damping.txt: damping ratio zeta = -Re / |lambda| and frequency per rev of every branch."""
    from ..whirl_coupled import damping_ratio
    names = list(res.flutter.names)
    z = damping_ratio(res.roots)
    om = abs(model.rotor.omega)
    cols = {f"zeta {names[b]}": z[:, b] for b in range(len(names))}
    cols.update({f"freq/rev {names[b]}": np.abs(res.roots[:, b].imag) / om for b in range(len(names))})
    write_curves(out, "whirl_damping", V, cols, f"{title}: damping ratio and frequency per rev",
                 xlabel="V [m/s]", ylabel="zeta = -Re / |lambda|",
                 no_plot=tuple(k for k in cols if k.startswith("freq/rev")))


def _root_at(model, V, thrust, coll, freq_hz, guess=None, torque=None, aero=True):
    """Eigenvalue / eigenvector of the 4x4 system at speed V nearest i 2 pi f (point modes)."""
    op = model.operating_point(V, coll, thrust, guess=guess, torque=torque) if aero else None
    M, C, K, _ = model.matrices(op, aero)
    if hasattr(model, "shaft_tilt"):                     # coupled model: full eigenvector -> shaft tilt
        lam, vec = model.eigen(M, C, K)
        i = int(np.argmin(np.abs(lam - 2j * np.pi * freq_hz)))
        return lam[i], W._sorted_q(model.shaft_tilt(vec[:, i]))
    Mi = np.linalg.inv(M)
    nd = M.shape[0]
    A = np.block([[np.zeros((nd, nd)), np.eye(nd)], [-Mi @ K, -Mi @ C]])
    lam, X = np.linalg.eig(A)
    i = int(np.argmin(np.abs(lam - 2j * np.pi * freq_hz)))
    return lam[i], W._sorted_q(X[:, i])


def _orbit_animation(out: Output, model, q, title):
    """figures/anim_whirl.gif: shaft-tip orbit (tilt components in the disk plane) of the critical mode."""
    plt = _plt()
    from matplotlib.animation import FuncAnimation, PillowWriter
    names = model.pylon.names
    th = np.linspace(0, 2 * np.pi, 37)[:-1]
    path = np.array([(q * np.exp(1j * t)).real for t in th])
    fig, ax = plt.subplots(figsize=(4.2, 4.2))
    ax.plot(path[:, 0], path[:, 1], color="0.7", lw=1)
    dot, = ax.plot([], [], "o", color="C3", ms=9)
    line, = ax.plot([], [], color="C3", lw=1.5)
    lim = 1.15 * max(np.abs(path).max(), 1e-9)
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_aspect("equal"); ax.grid(alpha=0.3)
    ax.set_xlabel(f"{names[0]} (normalised)"); ax.set_ylabel(f"{names[1]} (normalised)")
    ax.set_title(title, fontsize=9)

    def frame(n):
        dot.set_data([path[n, 0]], [path[n, 1]])
        line.set_data([0, path[n, 0]], [0, path[n, 1]])
        return dot, line
    anim = FuncAnimation(fig, frame, frames=len(th), blit=True)
    anim.save(out.fig / "anim_whirl.gif", writer=PillowWriter(fps=12))
    plt.close(fig)
    out.file("figures/anim_whirl.gif", "figure", title)


def _rpm_sense(v: dict) -> float:
    """+1 / -1: the sense of rotation of rotor_rpm (a negative rotor_rpm turns the other way about the shaft axis)."""
    return -1.0 if float(_get(v, "rotor_rpm")) < 0 else 1.0


def _rpm_sweep_base(v: dict) -> dict:
    """Resolved values for a rotor speed sweep (rpm_range): rotor_rpm becomes the first rpm of the range (its sign,
    the sense of rotation, is kept) and a rotor_lag_frequency (per rev at rotor_rpm) is turned into the lag spring
    it means at rotor_rpm, which is then held over the sweep (a hinge spring does not change with the speed)."""
    w = dict(v)
    sign = _rpm_sense(v)
    if w.get("rotor_lag_frequency") is not None and w.get("rotor_lag_frequency_table") is None \
            and str(_get(w, "rotor_lag")).lower() == "hinged":
        w["rotor_lag_spring"] = float(build_model(w)[0].lag_spring(0.0))
        del w["rotor_lag_frequency"]
    w["rotor_rpm"] = sign * float(w["rpm_range"][0])
    return w


def _rpm_figure(out: Output, r, res, rpm, title, vel, c):
    """figures/flutter_whirl_rpm.png: decay rate Re(lambda) and fixed-system frequency of every branch over |rpm|."""
    plt = _plt()
    fig, ax = plt.subplots(2, 1, sharex=True, figsize=(7.2, 7.2))
    for b, nm in enumerate(r.names):
        ax[0].plot(rpm, res.roots[:, b].real, lw=1.4, label=nm)
        ax[1].plot(rpm, r.freq[:, b], lw=1.4)
    ax[0].axhline(0.0, color="k", lw=0.8, ls="--")
    if c is not None and np.isfinite(c.velocity):
        for a in ax:
            a.axvline(c.velocity, color="0.5", lw=0.8, ls=":")
        ax[0].plot(c.velocity, 0.0, "ro")
        ax[0].annotate(f"{c.velocity:.5g} rpm", (c.velocity, 0.0), textcoords="offset points", xytext=(8, 10),
                       fontsize=8)
    ax[0].set_ylabel("decay rate Re(lambda) [1/s]  (> 0 unstable)")
    ax[1].set_ylabel("fixed-system frequency [Hz]")
    ax[1].set_xlabel("rotor speed |rpm|")
    ax[0].legend(fontsize=7, ncol=2)
    for a in ax:
        a.grid(alpha=0.3)
    ax[0].set_title(f"{title}  (V = {vel:g} m/s)", fontsize=10)
    out.savefig(fig, "flutter_whirl_rpm.png", f"{title}: decay rate and frequency over the rotor speed")


def _refine_onset(v, sign, rpm, res, c, vel, coll, thrust, torque, vac):
    """(|rpm|, f [Hz]) where Re(lambda) of the critical branch crosses 0 inside the grid interval of ``c``, by
    bisection on a model built at each trial rpm (the root nearest the interpolated one is followed); None when
    the crossing is not a plain upward crossing between two grid points."""
    n = int(np.clip(np.searchsorted(rpm, c.velocity) - 1, 0, rpm.size - 2))
    b = c.branch
    l0, l1 = complex(res.roots[n, b]), complex(res.roots[n + 1, b])
    if not (l0.real < 0.0 <= l1.real):
        return None
    lo, hi = float(rpm[n]), float(rpm[n + 1])
    root = l0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        m = build_model(dict(v, rotor_rpm=sign * mid))[0]
        op = None if vac else m.operating_point(vel, coll, thrust, guess=res.ops[n], torque=torque)
        lam, _ = m.eigen(*m.matrices(op, not vac)[:3])
        guess = l0 + (l1 - l0) * (mid - rpm[n]) / (rpm[n + 1] - rpm[n])
        root = complex(lam[int(np.argmin(np.abs(lam - guess)))])
        if root.real > 0.0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi), abs(root.imag) / (2.0 * np.pi)


def _route_rpm_sweep(out: Output, v: dict, mode, title, coupled, vac, coll, thrust, torque):
    """Mode forward / upward with ``rpm_range``: the rotor speed |rpm| start, stop, count at the speed ``velocity``
    (default 0, hover) replaces the speed sweep.  One model per rpm (:func:`build_model` with rotor_rpm set), the same
    tracking and identification as the speed sweep with |rpm| in place of V; writes ``curves_whirl_rpm.txt`` (decay rate
    Re(lambda) [1/s]), ``curves_whirl_rpm_freq.txt`` (fixed-system frequency [Hz]), ``curves_whirl_rpm_g.txt`` (g), ``figures/flutter_whirl_rpm.png`` and ``summary['whirl_rpm']`` (no ``flutter_whirl.txt``: its V column is a
    speed in m/s)."""
    from ..flutter import tracking_warnings
    rr = v["rpm_range"]
    rpm = np.linspace(float(rr[0]), float(rr[1]), int(rr[2]))
    vel = float(v["velocity"]) if v.get("velocity") is not None else 0.0
    sign = _rpm_sense(v)
    models = [build_model(dict(v, rotor_rpm=sign * x))[0] for x in rpm]
    speeds = np.full(rpm.size, vel)
    meth = f"whirl rotor speed sweep ({mode}, " + ("in vacuo)" if vac else "quasi-steady blade element)")
    if coupled:
        from ..whirl_coupled import coupled_sweep
        res = coupled_sweep(models[0], rpm, collective_deg=coll, thrust=thrust, torque=torque, aero=not vac,
                            method=meth, models=models, speeds=speeds, mac_weight="unit")
    else:
        res = W.whirl_sweep(models[0], rpm, collective_deg=coll, thrust=thrust, torque=torque, aero=not vac,
                            method=meth, models=models, speeds=speeds)
    r = res.flutter
    names = list(r.names)
    c = r.critical()
    out.log(f"rotor speed sweep: |rpm| {rpm[0]:g} .. {rpm[-1]:g} ({rpm.size} points, "
            f"{'+' if sign > 0 else '-'} sense of rotation) at V = {vel:g} m/s; branches: {', '.join(names)}")
    s = {"velocity": vel, "rpm_range": [float(rr[0]), float(rr[1]), int(rr[2])], "in_vacuo": vac, "names": names,
         "rotor_sense": int(sign)}
    if c is not None and np.isfinite(c.velocity):
        s.update({"kind": c.kind, "rpm": _num(c.velocity), "freq_hz": _num(c.freq_hz), "mode": int(c.branch) + 1,
                  "name": names[c.branch], "whirl_direction": res.direction(c.branch, c.velocity)})
        if c.kind == "unstable-at-start":
            s["note"] = "unstable at the lowest rotor speed of the range; the onset is below it"
        if coupled and c.kind == "flutter":
            ref = _refine_onset(v, sign, rpm, res, c, vel, coll, thrust, torque, vac)
            if ref is not None:
                s["rpm_grid"], s["rpm"], s["freq_hz"] = s["rpm"], _num(ref[0]), _num(ref[1])
                s["note"] = "rpm and freq_hz refined by bisection of Re(lambda) = 0 inside the grid interval"
        if coupled:                      # the mode at the onset, named by its DOF shares there (the branch keeps the
            n = int(np.argmin(np.abs(rpm - c.velocity)))          # name of the point where the groups couple least)
            s["branch"] = names[c.branch]
            s["name"] = models[n].mode_name(models[n].matrices(res.ops[n], not vac)[0], res.modes[n][:, c.branch],
                                            res.roots[n, c.branch])
        out.log(f"rotor speed sweep: {c.kind} at |rpm| = {s['rpm']:.6g}, f = {s['freq_hz']:.5g} Hz "
                f"({s.get('name', names[c.branch])}), {s['whirl_direction']} whirl")
    else:
        s["kind"] = "stable"
        out.log(f"rotor speed sweep: no instability for |rpm| {rr[0]:g} .. {rr[1]:g}")
    s["crossings"] = [{"kind": p.kind, "rpm": _num(p.velocity), "freq_hz": _num(p.freq_hz), "mode": int(p.branch) + 1,
                       "name": names[p.branch]} for p in r.points if p.kind != "weak-crossing"][:24]
    for row in s["crossings"]:                           # the critical crossing with its refined rpm
        if "rpm_grid" in s and row["kind"] == s["kind"] and row["mode"] == s["mode"] and row["rpm"] == s["rpm_grid"]:
            row["rpm"], row["freq_hz"] = s["rpm"], s["freq_hz"]
    out.summary["whirl_rpm"] = s
    add_summary_warnings(out, [m.replace("V = ", "|rpm| = ").replace(" m/s", " rpm").replace("velocity step", "rpm step")
                               for m in tracking_warnings(r) if "frequency jumps" not in m])   # a root passing f = 0
    meta = {"velocity": vel, "rpm_sense": int(sign), "in_vacuo": vac}
    xl = "rotor speed |rpm|"
    cols_sigma = {names[b]: res.roots[:, b].real for b in range(len(names))}
    cols_g = {names[b]: np.where(r.freq[:, b] > 0, r.g[:, b], np.nan) for b in range(len(names))}
    cols_f = {names[b]: r.freq[:, b] for b in range(len(names))}
    out.summary["whirl_rpm"]["max_decay_rate"] = _num(max(float(np.max(x)) for x in cols_sigma.values()))
    write_curves(out, "whirl_rpm", rpm, cols_sigma,
                 f"{title}: decay rate Re(lambda) over the rotor speed at V = {vel:g} m/s", xlabel=xl,
                 ylabel="decay rate Re(lambda) [1/s]", meta=meta)
    write_curves(out, "whirl_rpm_g", rpm, cols_g, f"{title}: damping g over the rotor speed at V = {vel:g} m/s",
                 xlabel=xl, ylabel="g", meta=meta)
    write_curves(out, "whirl_rpm_freq", rpm, cols_f,
                 f"{title}: fixed-system frequency over the rotor speed at V = {vel:g} m/s", xlabel=xl,
                 ylabel="f [Hz]", meta=meta)
    if v.get("plots", True):
        _rpm_figure(out, r, res, rpm, title, vel, c)


def route_whirl(out: Output, v: dict, base) -> None:
    """Whirl flutter speed sweep of a rigid rotor on a two-DOF pylon (modes forward / upward)."""
    mode = str(v.get("mode", "forward")).lower()
    if mode == "airframe":                               # rotors on the elastic airframe (whirl_fe_routes)
        from .whirl_fe_routes import route_whirl_airframe
        return route_whirl_airframe(out, v, base)
    title = v.get("title") or f"Whirl flutter ({mode})"
    if isinstance(title, (list, tuple)):                 # a comma in the config line splits it into a list
        title = ", ".join(str(t) for t in title)
    out.stage("Rotor and pylon model")
    vac = bool(v.get("in_vacuo", False))                 # no air loads (rotor, wing strips)
    if v.get("rpm_range") is not None:
        v = _rpm_sweep_base(v)
    model, thrust, coll, used = build_model(v)
    torque = trim_torque(v)
    rot, py = model.rotor, model.pylon
    coupled = hasattr(model, "shaft_tilt")              # flaap.whirl_coupled.CoupledWhirlModel
    wing = getattr(model, "wing", None)
    if used:
        out.log("mode defaults: " + ", ".join(f"{k} = {d}" for k, d in used.items()))
        out.summary["defaults"] = used
    out.log(f"whirl flutter: {W.ORIENTATIONS[mode]['title']}")
    out.log("model assumptions:")
    vacuo = bool(v.get("in_vacuo"))
    if coupled:
        # the rigid-pylon items 0 (no lag), 5 (rigid pivot, constant speed) and 6 (TN D-1807) do not describe it
        base = ("blades rigid on hinges: rotor_flap / rotor_lag add the flap and lead-lag DOFs (collective + two cyclic "
                "multiblade coordinates each), rotor_speed_dof the rotor-speed DOF; no blade torsion",) + ASSUMPTIONS[1:5]
    else:
        base = ASSUMPTIONS
    for a in base + (COUPLED_ASSUMPTIONS if coupled else ()):
        if vacuo and a.startswith(("quasi-steady blade-element", "aerodynamic stiffness", "blade-element generalised")):
            continue
        if wing is None and a.startswith("wing modes:"):
            continue
        out.log("  - " + a)
    if vacuo:
        out.log("  - in vacuo (in_vacuo true): no rotor or wing aerodynamics, no thrust or trim")
    Itot = py.total_inertia(rot)
    f_unc = py.uncoupled_hz(rot)
    unc_names = py.names
    if wing is not None:
        M0, _, K0 = model.structural()               # mode mass + pylon + rotor on the mode, its own stiffness
        f_unc = np.array([np.sqrt(K0[j, j] / M0[j, j]) / (2 * np.pi) for j in range(len(wing.modes))])
        unc_names = tuple(m.name for m in wing.modes)
    out.log(f"rotor: {rot.blades} blades, R = {rot.radius:g} m, c = {rot.chord:g} m, sigma = {rot.solidity:.4f}, "
            f"rpm = {rot.rpm:g} (Omega R = {rot.tip_speed:.4g} m/s), I_p = {rot.spin_inertia:g} kg m^2, "
            f"inflow {model.inflow}")
    if rot.flapping:
        out.log(f"flapping blades ({rot.flap}): e/R = {rot.flap_offset if rot.flap == 'hinged' else 0:g}, blade mass "
                f"{rot.blade_mass:g} kg, S_b = {rot.blade_static_moment:g} kg m, I_b = {rot.blade_inertia:g} kg m^2, "
                f"spring {rot.flap_spring:g} N m/rad, delta_3 = {rot.delta3_deg:g} deg, rotating flap frequency "
                f"{rot.rotating_flap_frequency / abs(rot.omega):.4g} /rev ({model.ndof} DOF: "
                f"{', '.join(model.dof_labels)})")
        out.summary["flap"] = {"mode": rot.flap, "rotating_flap_frequency_per_rev": _num(
            rot.rotating_flap_frequency / abs(rot.omega)), "dof": list(model.dof_labels)}
    if rot.aero_label():
        out.log(f"section aerodynamics: {rot.aero_label()}")
    if coupled:
        _log_coupled(out, model, v)
    if wing is not None:
        out.log(f"wing modes carry the hub (reference point {py.pivot_distance:g} m behind the hub): "
                + "; ".join(f"{m.name}: M {m.mass:.4g}, K {m.stiffness:.4g}, C {m.damping:.4g}, u {tuple(m.translation)},"
                            f" theta {tuple(m.rotation)} (uncoupled {f:.4g} Hz)" for m, f in zip(wing.modes, f_unc)))
        out.log(f"pylon mass {wing.pylon_mass:g} kg, c.g. {tuple(wing.pylon_cg)} m, inertias {tuple(wing.pylon_inertia)}"
                f" kg m^2; wing strips: " + (f"span {wing.span:g} m, chord {wing.chord:g} m, C_L_alpha "
                f"{wing.lift_slope:g}, C_L0 {wing.cl0:g}, C_D0 {wing.cd0:g}, a.c. {wing.ac_offset:g} c aft of the "
                f"e.a." if wing.aero else "none"))
    else:
        out.log(f"pylon: L = {py.pivot_distance:g}" + ("" if py.pivot_distance_2 is None
                                                       else f" / {py.pivot_distance_2:g}")
                + f" m, K = {py.stiffness[0]:.4g} / {py.stiffness[1]:.4g} N m/rad, "
                f"I = {Itot[0]:.4g} / {Itot[1]:.4g} kg m^2 ({py.names[0]} / {py.names[1]}), zeta = {py.damping:g}; "
                f"uncoupled {f_unc[0]:.4g} / {f_unc[1]:.4g} Hz")
    if vac:
        trim_txt = "in vacuo: no aerodynamic loads (in_vacuo true), no thrust trim"
    elif thrust is not None:
        trim_txt = f"collective trimmed to thrust {thrust:g} N" + (
            " (zero-thrust propeller, not windmilling: rotor_torque 0 trims to zero shaft torque)" if thrust == 0 else "")
    elif torque is not None:
        trim_txt = f"collective trimmed to shaft torque {torque:g} N m" + (" (windmilling)" if torque == 0 else "")
    else:
        trim_txt = f"fixed collective {coll:g} deg"
    out.log((f"density {model.rho:.5g} kg/m^3; " if not vac else "") + trim_txt)
    if abs(Itot[0] - Itot[1]) < 1e-9 * Itot[0] and abs(py.stiffness[0] - py.stiffness[1]) < 1e-9 * py.stiffness[0] \
            and not rot.flapping and wing is None:
        fb, ff = W.gyroscopic_frequencies(Itot[0], py.stiffness[0], rot.polar_inertia, rot.omega)
        out.log(f"no-aero gyroscopic split (isotropic pylon): backward {fb:.4g} Hz, forward {ff:.4g} Hz")

    V = velocity_range(v, default=WHIRL_DEFAULTS["velocities"])
    out.stage("Whirl flutter solution")
    if v.get("rpm_range") is not None:                   # rotor speed sweep: curves over |rpm| (no V-g file)
        return _route_rpm_sweep(out, v, mode, title, coupled, vac, coll, thrust, torque)
    if coupled:
        from ..whirl_coupled import coupled_sweep
        res = coupled_sweep(model, V, collective_deg=coll, thrust=thrust, torque=torque, aero=not vac,
                            method=f"whirl p-method ({mode}, coupled rotor, "
                                   + ("in vacuo)" if vac else "quasi-steady blade element)"))
    else:
        res = W.whirl_sweep(model, V, collective_deg=coll, thrust=thrust, torque=torque, aero=not vac,
                            method=f"whirl p-method ({mode}, " + ("in vacuo)" if vac else "quasi-steady blade element)"))
    r = res.flutter
    wg = v.get("weak_crossing_g")
    if wg is not None and float(wg) != r.weak_g:
        from ..flutter import identify
        identify(r, weak_g=float(wg))

    # ---------------------------------------------------------- flutter contract
    from ..flutter import tracking_warnings
    pts, pmodes = [], []
    for i, p in enumerate(r.points):
        widx = float(np.interp(p.velocity, res.velocities, res.whirl[:, p.branch])) if np.isfinite(p.velocity) \
            else float("nan")
        pts.append({"kind": p.kind, "branch": int(p.branch), "velocity": _num(p.velocity), "freq_hz": _num(p.freq_hz),
                    "k": _num(p.k), "density": _num(p.density), "g_slope": _num(p.g_slope), "whirl": _num(widx, 4)})
        if i < 12 and np.isfinite(p.velocity) and p.velocity >= 0:
            try:
                n0 = int(np.argmin(np.abs(res.velocities - p.velocity)))
                root, q = _root_at(model, p.velocity, thrust, coll, p.freq_hz, guess=res.ops[n0], torque=torque,
                                   aero=not vac)
            except Exception:                                            # noqa: BLE001
                continue
            pmodes.append({"point": i, "re": jlist(q.real, 6), "im": jlist(q.imag, 6), "names": list(py.names),
                           "kind": p.kind, "velocity": _num(p.velocity), "freq_hz": _num(p.freq_hz),
                           "root": [_num(root.real), _num(root.imag)],
                           "whirl": W.direction_name(model.whirl_index(q)), "_q": q})
    data = {"method": "whirl", "method_title": title, "V": jlist(r.V), "freq": jlist(r.freq), "g": jlist(r.g),
            "k": jlist(r.k), "names": list(r.names), "density": 0.0 if vac else r.density, "bref": r.bref,
            "g_struct": r.g_struct, "points": pts, "warnings": tracking_warnings(r),
            "weak_crossing_g": _num(r.weak_g) if r.weak_g is not None else None,
            "whirl_index": jlist(res.whirl, 4)}
    if pmodes:
        data["point_modes"] = [{k: val for k, val in m.items() if k != "_q"} for m in pmodes]
    out.data("flutter_whirl", data, "flutter", f"{title}: V-g / V-f")
    add_summary_warnings(out, data["warnings"])

    c = r.critical()
    out.summary["flutter_whirl"] = None if c is None else {
        "kind": c.kind, "velocity": _num(c.velocity), "freq_hz": _num(c.freq_hz), "mode": int(c.branch) + 1}
    if c is not None and c.kind == "unstable-at-start":
        out.summary["flutter_whirl"]["note"] = "unstable at the lowest analysed speed; onset is below it"
    if c is not None and c.kind == "weak-crossing":
        out.summary["flutter_whirl"]["note"] = "weak instability candidate; small growth does not establish stability"
    if not vac and c is not None and np.isfinite(c.velocity) and c.velocity / rot.tip_speed > 0.5:
        msg = (f"advance ratio mu = {c.velocity / rot.tip_speed:.3g} at the critical point is above 0.5, where the "
               "revolution-averaged quasi-steady hub loads lose accuracy; treat this flutter speed as indicative only")
        out.summary["flutter_whirl"]["validity"] = msg
        add_summary_warnings(out, [msg])
        out.log("WARNING: " + msg)
    out.summary["whirl_direction"] = None if c is None else res.direction(c.branch, c.velocity)
    weak = [p for p in r.points if p.kind == "weak-crossing"]
    if weak:
        out.summary["flutter_whirl_weak_crossings"] = [
            {"velocity": _num(p.velocity), "freq_hz": _num(p.freq_hz), "mode": int(p.branch) + 1} for p in weak[:12]]
    out.log(r.summary())
    if c is not None:
        out.log(f"  => whirl sense at the critical point: {out.summary['whirl_direction']} "
                f"(branch {c.branch + 1}: {r.names[c.branch]})")

    # ---------------------------------------------------------- rotor numbers at the report speed
    if not vac:                                      # in vacuo there is no rotor state (no air, no trim)
        if v.get("velocity") is not None:
            Vr = float(v["velocity"])
        elif c is not None and np.isfinite(c.velocity):
            Vr = float(c.velocity)
        else:
            Vr = float(V[-1])
        n0 = int(np.argmin(np.abs(V - Vr)))
        op = model.operating_point(Vr, coll, thrust, guess=res.ops[n0], torque=torque)
        Ka, Ca, Q0 = model.derivatives(op)
        if coupled:                                   # static deflection of all DOFs -> shaft tilt
            Ks = model.structural(Vr)[2]
            keep = [i for i in range(model.ndof) if i not in model.cyclic_dofs]
            try:
                xs = np.zeros(model.ndof)
                xs[keep] = np.linalg.solve((Ks + Ka)[np.ix_(keep, keep)], Q0[keep])
                tilt = np.degrees(np.real(model.shaft_tilt(xs)))
            except np.linalg.LinAlgError:
                tilt = np.full(2, np.nan)
        else:
            M, Cs, G, Ks = py.structural(rot)
            try:                                      # static tilt under the steady pivot moment (tilt block)
                tilt = np.degrees(np.linalg.solve(Ks + Ka[:2, :2], Q0[:2]))
            except np.linalg.LinAlgError:
                tilt = np.full(2, np.nan)
        rotor = {"velocity": _num(Vr), "tip_speed": _num(rot.tip_speed), "solidity": _num(rot.solidity),
                 "advance_ratio": _num(Vr / rot.tip_speed), "thrust": _num(_clean(op.thrust, _scales(model)[0])),
                 "collective_deg": _num(op.collective_deg), "induced_velocity": _num(_clean(op.induced, _scales(model)[1])),
                 "shaft_power_kw": _num(-op.torque * rot.omega / 1e3),
                 "static_tilt_deg": {py.names[0]: _num(tilt[0], 5), py.names[1]: _num(tilt[1], 5)},
                 "uncoupled_hz": {nm: _num(f) for nm, f in zip(unc_names, f_unc)},
                 "torque": _num(_clean(op.torque, _scales(model)[0] * rot.radius)),
                 "through_flow": _num(op.through_flow), "momentum_residual": _num(op.momentum_residual),
                 "inflow_status": op.inflow_status}
        out.summary["rotor"] = rotor                         # (inflow problems over the sweep: warning of whirl_sweep)
        out.summary["whirl_derivatives"] = {"velocity": _num(Vr), "names": list(model.dof_labels),
                                            "K_aero": jlist(Ka), "C_aero": jlist(Ca), "Q0": jlist(Q0)}
        out.log(f"at V = {Vr:.4g} m/s: mu = {Vr / rot.tip_speed:.4g}, thrust {rotor['thrust']:.5g} N, collective "
                f"{op.collective_deg:.4g} deg, v_i {rotor['induced_velocity']:.4g} m/s, shaft power {rotor['shaft_power_kw']} kW"
                f", through-flow {op.through_flow:.4g} m/s, momentum residual {op.momentum_residual:.3g} N "
                f"(inflow {op.inflow_status})")
        out.log(f"  K_aero [N m/rad] = {np.array2string(Ka, precision=4)}")
        out.log(f"  C_aero [N m s/rad] = {np.array2string(Ca, precision=4)}")
        out.log(f"  steady pivot moment Q0 = {np.array2string(Q0, precision=4)} N m -> static tilt "
                f"{np.array2string(tilt, precision=3)} deg (not included in the linearisation)")

    # ---------------------------------------------------------- figures and curves
    if v.get("plots", True):
        _plt()
        ax = r.plot(title=title)
        if c is not None:
            ax[0].annotate(f"{out.summary['whirl_direction']} whirl\nV = {c.velocity:.4g} m/s", (c.velocity, 0.0),
                           textcoords="offset points", xytext=(8, 12), fontsize=8)
        out.savefig(ax[0].figure, "flutter_whirl.png", f"{title}: V-g / V-f")
        ok = [o for o in res.ops if o is not None]
        if len(ok) == len(V):
            sT, sV = _scales(model)
            write_curves(out, "whirl_trim", V, trim_curves(ok, sT, sV, rot.radius),
                         f"{title}: rotor trim over the sweep", xlabel="V [m/s]", ylabel="collective, thrust, v_i",
                         no_plot=TRIM_NO_PLOT)
        write_curves(out, "whirl_index", V, {r.names[b]: res.whirl[:, b] for b in range(model.ndof)},
                     f"{title}: whirl sense (+1 forward, -1 backward)", xlabel="V [m/s]", ylabel="whirl index")
        if coupled:
            _coupled_curves(out, model, res, V, title)
        if bool(v.get("animation", False)):
            crit = next((m for m in pmodes if c is not None and m["velocity"] == _num(c.velocity)), None)
            if crit is None:
                out.log("  animation: no critical point, skipped")
            else:
                try:
                    _orbit_animation(out, model, crit["_q"], f"{title}: {out.summary['whirl_direction']} whirl at "
                                     f"V = {c.velocity:.4g} m/s, f = {c.freq_hz:.4g} Hz")
                except Exception as e:                                   # noqa: BLE001
                    out.log(f"  animation anim_whirl failed: {e}")
    d = out.dir / "flutter_whirl"
    d.mkdir(exist_ok=True)
    r.write_legacy(str(d))
