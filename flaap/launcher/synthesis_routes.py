"""``model ase``, ``mode synthesis``: LQR / LQG / H-infinity controller design on the RFA state space.

The plant is the one every other ase mode uses (:meth:`flaap.ase.ASEModel.plant`, structure + actuators + RFA
aerodynamic lag states + sensors) built at the design speed ``velocity``; the design is made by
:mod:`flaap.control_synthesis`:

* ``lqr``   full-state ``u = -K x`` minimising ``int (y' Qy y + u' R u) dt`` with ``y`` the sensor signals (``synthesis_q``
  weights each sensor, ``synthesis_r`` each actuator command).
* ``lqg``   the LQR above plus a Kalman filter on the sensors (``synthesis_process_noise`` at the actuator commands,
  ``synthesis_measurement_noise`` per sensor): a dynamic output-feedback law that is closed with
  :meth:`flaap.ase.ASEModel.closed_loop` like any other control law.
* ``hinf``  full-state H-infinity ``u = -K x``: ``z = [Qy^1/2 y; R^1/2 u]``, the disturbance ``w`` enters at the actuator
  commands; ``gamma`` = ``synthesis_gamma`` (default 1.05 x the optimum).

The comparison over ``velocities`` closes the loop on the plant of every speed with the designed (fixed) law:
``A(V) - B(V) K`` for the state-feedback laws, the full closed loop for LQG.  The Roger lag states are defined
independently of V, so the fixed ``K`` is meaningful at every speed.  The flutter speed of both loops is the first
speed with a root of non-negative real part (the criterion of :meth:`ASEModel.flutter_speed`); a closed loop that
is already unstable at the first speed is reported as such (``V_f_closed`` = that speed, with a note).
"""
from __future__ import annotations

import time

import numpy as np

from .ase_routes import _lst, _plt, _vtxt
from .runner import Output, _num, jlist, write_curves

DEFAULT_GAMMA_FACTOR = 1.05


def _weights(v, key, n, default, what, names=None):
    """Scalar -> n copies, list -> n values (checked)."""
    from ..errors import InputError
    from .words_spec import label
    raw = _lst(v.get(key))
    x = [float(t) for t in raw] if raw else [default]
    if len(x) == 1:
        x = x * n
    if len(x) != n:
        who = f" ({', '.join(names)})" if names else ""
        raise InputError(f"{label(key)} has {len(x)} values for {n} {what}{who}.", field_name=key,
                         hint=f"Give one value, or one per {what.rstrip('s')}")
    return np.asarray(x, float)


NEUTRAL_RTOL = 1e-9


def max_real(lam, rtol: float = NEUTRAL_RTOL) -> float:
    """Largest real part of the roots ``lam`` for a stability test.  A root with ``|Re| <= rtol |lambda|`` is a
    neutral (marginal) root, e.g. the actuator-free pole pair of a loop without damping, whose real part is rounding
    noise of either sign (-1e-13 at |lambda| = 300): it counts as ``-rtol |lambda|`` (stable, not an instability)
    instead of the noise value, so a frozen marginal pair does not turn the sweep into "unstable"."""
    lam = np.asarray(lam, complex)
    if not lam.size:
        return -np.inf
    tol = rtol * np.maximum(np.abs(lam), 1.0)
    return float(np.max(np.where(np.abs(lam.real) <= tol, -tol, lam.real)))


def _first_unstable(f, Vs):
    """(V, note): first speed where f(V) >= 0 (bisected between grid speeds), nan if none."""
    from scipy.optimize import brentq
    s = np.array([f(V) for V in Vs])
    if s[0] >= 0:
        return float(Vs[0]), "unstable already at the first speed of the sweep", s
    j = np.nonzero((s[:-1] < 0) & (s[1:] >= 0))[0]
    if not j.size:
        return np.nan, "", s
    return float(brentq(f, Vs[j[0]], Vs[j[0] + 1], xtol=1e-6 * Vs[j[0] + 1])), "", s


def _poles_table(lam, V):
    lam = np.asarray(lam, complex)
    lam = lam[np.argsort(-lam.real)]
    rows = []
    for x in lam:
        w = abs(x)
        rows.append({"re": _num(x.real), "im": _num(x.imag), "freq_hz": _num(abs(x.imag) / (2 * np.pi)),
                     "damping": _num(-x.real / w) if w > 1e-12 else None})
    return rows


def _m_synthesis(out: Output, v, ase, ctl, Vs, plots, cmds, sensors, **_):
    from .. import control_synthesis as cs
    from ..errors import InputError
    method = str(v.get("synthesis_method", "lqr")).lower()
    Vd = float(v["velocity"])
    t0 = time.perf_counter()
    plant = ase.plant(Vd, gust=False, extra_outputs=[])
    n = plant.n
    ns, nc = len(sensors), len(cmds)
    out.log(f"synthesis {method} at V = {Vd:g} m/s: {n} plant states, {nc} command(s) {cmds}, sensors {sensors}")
    qw = _weights(v, "synthesis_q", ns, 1.0, "sensors", sensors)
    rw = _weights(v, "synthesis_r", nc, 1.0, "actuators", cmds)
    Q = cs.output_weight(plant, qw, sensors)
    R = np.diag(rw)
    out.summary.update({"synthesis_method": method, "design_velocity": _num(Vd), "plant_states": int(n),
                        "synthesis_q": [float(x) for x in qw], "synthesis_r": [float(x) for x in rw]})

    K = None
    controller = None
    extra: dict = {}
    if method == "lqr":
        res = cs.lqr(plant, Q, R, control_inputs=cmds)
        K, poles_d = res.K, res.poles
        out.log(f"LQR: max |K| = {np.abs(K).max():.4g}")
    elif method == "hinf":
        Cs = np.vstack([plant.C[plant.outputs.index(s)] for s in sensors])
        Cz = np.vstack([np.sqrt(qw)[:, None] * Cs, np.zeros((nc, n))])
        Dzu = np.vstack([np.zeros((ns, nc)), np.diag(np.sqrt(rw))])
        Bw = plant.B[:, [plant.inputs.index(c) for c in cmds]]
        graw = v.get("synthesis_gamma")
        graw = graw[0] if isinstance(graw, list) and len(graw) == 1 else graw
        if graw in (None, "", []) or str(graw).strip().lower() == "auto":
            h0 = cs.hinf_state_feedback(plant, Bw, Cz, Dzu, control_inputs=cmds)
            gamma = DEFAULT_GAMMA_FACTOR * h0.gamma
            extra["gamma_opt"] = _num(h0.gamma)
            out.log(f"H-inf: optimal gamma {h0.gamma:.5g}; design level {DEFAULT_GAMMA_FACTOR:g} x = {gamma:.5g}")
        else:
            gamma = float(graw)
        res = cs.hinf_state_feedback(plant, Bw, Cz, Dzu, gamma=gamma, control_inputs=cmds)
        K, poles_d = res.K, res.poles
        extra.update({"gamma": _num(res.gamma), "hinf_norm": _num(res.norm), "hinf_norm_peak_rad_s": _num(res.w_peak)})
        out.log(f"H-inf: gamma {res.gamma:.5g}, achieved ||T_zw||_inf {res.norm:.5g} at {res.w_peak:.4g} rad/s")
    else:
        Wn = np.diag(_weights(v, "synthesis_process_noise", nc, 1.0, "actuators", cmds))
        Vn = np.diag(_weights(v, "synthesis_measurement_noise", ns, 1e-4, "sensors", sensors))
        dsg = cs.lqg_design(plant, Q, R, Wn, Vn, control_inputs=cmds, noise_inputs=cmds, outputs=sensors)
        controller, K, poles_d = dsg.controller, dsg.K, dsg.lqr_poles
        extra.update({"lqg_estimator_gain_max": _num(np.abs(dsg.L).max()),
                      "kalman_max_re": _num(np.max(dsg.kalman_poles.real)),
                      "controller_states": int(controller.n)})
        out.log(f"LQG: LQR max |K| {np.abs(K).max():.4g}, Kalman gain max |L| {np.abs(dsg.L).max():.4g}, "
                f"controller order {controller.n}")
    out.summary.update(extra)
    out.summary["gain_max_abs"] = _num(np.abs(K).max())

    # closed-loop poles at the design speed
    if controller is None:
        lam_cl = np.linalg.eigvals(plant.A - plant.B[:, [plant.inputs.index(c) for c in cmds]] @ K)
    else:
        lam_cl = cs.closed_loop_poles(plant, controller)
    lam_ol = np.linalg.eigvals(plant.A)
    out.summary["open_max_re"] = _num(lam_ol.real.max())
    out.summary["closed_max_re"] = _num(lam_cl.real.max())
    out.summary["closed_stable_at_design"] = bool(max_real(lam_cl) < 0)
    pc = [p for p in _poles_table(lam_cl, Vd) if p["damping"] is not None and p["im"] not in (None, 0.0)
          and abs(p["im"]) > 1e-6]
    if pc:
        out.summary["closed_min_damping"] = min(p["damping"] for p in pc)
    out.log(f"design speed: open-loop max Re(lambda) {lam_ol.real.max():+.4g} 1/s, closed loop "
            f"{lam_cl.real.max():+.4g} 1/s")

    # closed vs open stability over the sweep
    cols = [plant.inputs.index(c) for c in cmds]

    def f_open(V):
        return max_real(np.linalg.eigvals(ase.plant(V, gust=False, extra_outputs=[]).A))

    if controller is None:
        def f_closed(V):
            p = ase.plant(V, gust=False, extra_outputs=[])
            return max_real(np.linalg.eigvals(p.A - p.B[:, cols] @ K))
    else:
        def f_closed(V):
            return max_real(np.linalg.eigvals(ase.closed_loop(V, controller, gust=False, extra_outputs=[]).A))
    Vg = np.asarray(Vs, float)
    vo, note_o, so = _first_unstable(f_open, Vg)
    vc, note_c, sc = _first_unstable(f_closed, Vg)
    Vmax = float(Vg[-1])
    out.summary.update({"V_f_open": _num(vo), "V_f_closed": _num(vc)})
    if note_o:
        out.summary["V_f_open_note"] = note_o
        out.summary["V_f_open_at_start"] = True
    elif not np.isfinite(vo):
        out.summary["V_f_open_note"] = f"none up to {Vmax:g} m/s"
    if note_c:
        out.summary["V_f_closed_note"] = note_c
        out.summary["V_f_closed_at_start"] = True
    elif not np.isfinite(vc):
        out.summary["V_f_closed_note"] = f"none up to {Vmax:g} m/s"
    if np.isfinite(vo) and np.isfinite(vc):
        out.summary["V_f_increase_pct"] = _num(100.0 * (vc / vo - 1.0))
    unst = Vg[sc >= 0]
    out.summary["closed_unstable_speeds"] = int(unst.size)
    j0 = int(np.argmin(np.abs(Vg - Vd)))
    if sc[j0] < 0:                       # the contiguous stable band of the sweep around the design speed
        lo = hi = j0
        while lo > 0 and sc[lo - 1] < 0:
            lo -= 1
        while hi < len(Vg) - 1 and sc[hi + 1] < 0:
            hi += 1
        out.summary["closed_stable_band"] = [_num(Vg[lo]), _num(Vg[hi])]
    out.summary["closed_stable_over_sweep"] = bool(unst.size == 0)
    out.log(f"flutter speed open loop {_vtxt(vo, Vmax)}, closed loop {_vtxt(vc, Vmax)}"
            + (f" ({note_c})" if note_c else "") + f"; {time.perf_counter() - t0:.1f} s")

    # files
    xnames = list(plant.states)
    data = {"method": method, "design_velocity": Vd, "density": float(ase.rho),
            "weights": {"sensors": list(sensors), "q": [float(x) for x in qw], "commands": list(cmds),
                        "r": [float(x) for x in rw]},
            "gain": [{"command": c, "state": s, "K": _num(K[i, j])} for i, c in enumerate(cmds)
                     for j, s in enumerate(xnames)],
            "poles_open": _poles_table(lam_ol, Vd), "poles_closed": _poles_table(lam_cl, Vd)}
    data.update({k: x for k, x in extra.items()})
    out.data("ase_synthesis", data, "ase_synthesis",
             f"{method.upper()} design at V = {Vd:g} m/s: gains u = -K x, open / closed-loop poles")
    write_curves(out, "synthesis_stability", Vg, {"max Re(lambda) [1/s]:open loop": so,
                                                  "max Re(lambda) [1/s]:closed loop": sc},
                 f"Largest real part of the open / closed-loop roots ({method})", "V [m/s]", "max Re(lambda) [1/s]",
                 meta={"design_velocity": Vd, "method": method})
    if plots:
        plt = _plt()
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
        ax[0].plot(Vg, so, lw=1.3, label="open loop")
        ax[0].plot(Vg, sc, lw=1.3, label=f"closed loop ({method})")
        ax[0].axhline(0.0, color="k", lw=0.6)
        ax[0].axvline(Vd, color="0.6", ls=":", lw=1.0, label="design speed")
        ax[0].set_xlabel("V [m/s]"); ax[0].set_ylabel("max Re(lambda) [1/s]"); ax[0].grid(alpha=0.3)
        ax[0].legend(fontsize=8); ax[0].set_title("Stability margin versus speed")
        ax[1].plot(lam_ol.real, lam_ol.imag, "x", ms=6, label="open loop")
        ax[1].plot(lam_cl.real, lam_cl.imag, "o", ms=4, mfc="none", label="closed loop")
        ax[1].axvline(0.0, color="k", lw=0.6)
        ax[1].set_xlabel("Re [1/s]"); ax[1].set_ylabel("Im [rad/s]"); ax[1].grid(alpha=0.3)
        ax[1].legend(fontsize=8); ax[1].set_title(f"Roots at V = {Vd:g} m/s")
        r = max(float(np.abs(lam_cl.real).max()), float(np.abs(lam_ol.real).max()), 1.0)
        ax[1].set_xlim(-min(r, 5.0 * float(np.percentile(np.abs(lam_cl.imag) + 1.0, 90))), r * 0.2)
        out.savefig(fig, "synthesis.png", "Controller synthesis: stability over speed and roots at the design speed")
