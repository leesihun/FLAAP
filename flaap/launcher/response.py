"""Response presentation shared by the routes.

* automatic spanwise load stations on the main wing (shear Fz, bending Mx, torque My along the span),
* the spanwise load file ``spanload_<name>.txt`` (envelope + time-resolved distribution),
* physical deformation of the aero surface from modal coordinates, and its animation
  ``figures/anim_<name>.gif`` (deformed wing + spanwise bending + a time signal) or a still image.
"""
from __future__ import annotations

import numpy as np

COMPONENTS = ("Fz", "Mx", "My")
UNITS = {"Fz": "N", "Mx": "N m", "My": "N m"}


# ----------------------------------------------------------------- decay of a time response
def root_stability(A, states=None, zero_tol=1e-9):
    """Largest real part of the roots of the state matrix ``A`` that are not exactly zero.

    Roots with ``|lambda| <= zero_tol * max(|lambda|, 1)`` are neutral (rigid-body / integrator states of a
    free or integrated model); they do not decide whether a response decays.  Returns a dict ``max_real_root``
    (1/s), ``max_real_root_f`` (Hz), ``max_real_root_zeta`` (damping ratio, negative = growing), ``mode``
    (text: frequency, the state with the largest share of the eigenvector), ``n_zero`` (neutral roots) and
    ``decayed`` (every non-zero root has a negative real part)."""
    A = np.asarray(A, float)
    ev, vec = np.linalg.eig(A)
    scale = max(float(np.abs(ev).max()) if ev.size else 0.0, 1.0)
    nz = np.abs(ev) > zero_tol * scale
    res = {"n_zero": int((~nz).sum()), "n_roots": int(ev.size)}
    if not nz.any():
        res.update({"max_real_root": 0.0, "max_real_root_f": 0.0, "max_real_root_zeta": None,
                    "mode": "no non-zero root", "decayed": True})
        return res
    i = int(np.flatnonzero(nz)[np.argmax(ev.real[nz])])
    lam = ev[i]
    w = abs(lam)
    d = int(np.argmax(np.abs(vec[:, i])))
    st = states[d] if states and d < len(states) else f"state {d}"
    f = abs(lam.imag) / (2.0 * np.pi)
    share = _lag_participation(A, vec, i, states)
    res.update({"max_real_root_lag_share": share})
    res.update({"max_real_root": float(lam.real), "max_real_root_f": float(f),
                "max_real_root_zeta": float(-lam.real / w) if w > 0 else None,
                "mode": (f"oscillatory root at {f:.4g} Hz" if abs(lam.imag) > 1e-9 * w else "real root")
                        + f", dominant state {st}",
                "decayed": bool(lam.real < 0.0)})
    return res


def _lag_participation(A, vec, i, states):
    """Share (0..1) of the participation of the aerodynamic lag states (``lag*``, ``glag*``) in root ``i``:
    |left x right eigenvector| per state, normalised, so that it does not depend on the state scaling.  None when
    the state names are not known."""
    if not states or len(states) != A.shape[0]:
        return None
    n = A.shape[0]
    try:
        e = np.zeros(n)
        e[i] = 1.0
        left = np.linalg.solve(vec.T, e)               # row i of inv(vec): the left eigenvector
        p = np.abs(left * vec[:, i])
    except np.linalg.LinAlgError:
        p = np.abs(vec[:, i]) ** 2
    tot = float(p.sum())
    if not np.isfinite(tot) or tot <= 0:
        return None
    lag = np.array([str(x).startswith(("lag", "glag")) for x in states])
    return float(p[lag].sum() / tot)


GROWTH_SLOW = 1.10        # growth factor over the record below which a growing root does not matter for the peaks


def growth_class(r, t_window):
    """Classify the largest non-zero root ``r`` (from :func:`root_stability`) against the record length
    ``t_window`` [s]: ``(growth, factor)`` with growth ``none`` (every non-zero root decays), ``slow`` (a growing
    root, but ``exp(sigma t_window) < 1.10``: the peaks of this record are not affected) or ``growing``.
    A real part that would grow the response by less than 1e-6 over the record (``sigma t_window < 1e-6``) is
    round-off of a neutral root and counts as ``none``.  ``t_window`` None (record length unknown) counts every
    growing root as ``growing``."""
    if r["decayed"]:
        return "none", (float(np.exp(r["max_real_root"] * t_window)) if t_window else 1.0)
    sig = r["max_real_root"]
    if t_window and sig * t_window < 1e-6:
        return "none", float(np.exp(sig * t_window))
    fac = float(np.exp(min(sig * t_window, 700.0))) if t_window else float("inf")
    return ("slow" if fac < GROWTH_SLOW else "growing"), fac


def decay_summary(out, A, states=None, *, where="the response", worst_extra=None, t_window=None):
    """Write ``max_real_root`` (1/s), ``max_real_root_mode``, ``max_real_root_note`` and the growth class over the
    record of length ``t_window`` [s]: ``response_growth`` (``none`` / ``slow`` / ``growing``),
    ``response_growth_factor`` = exp(max_real_root t_window) and ``response_decayed`` (false only for
    ``growing``: the response grows during the record, the peaks are window values, not design values; then a
    ``summary.warnings`` entry and a log WARNING).  ``slow`` (growth < 10 % over the record) keeps
    ``response_decayed`` true and writes ``response_growth_note`` (no warning).  ``worst_extra`` (dict from
    :func:`root_stability`) replaces the computed one when the caller already merged several phases."""
    r = worst_extra if worst_extra is not None else root_stability(A, states)
    g, fac = growth_class(r, t_window)
    s = out.summary
    s["response_decayed"] = g != "growing"
    s["response_growth"] = g
    s["response_growth_factor"] = float(f"{fac:.6g}") if np.isfinite(fac) else None
    s["max_real_root"] = float(f"{r['max_real_root']:.7g}")
    s["max_real_root_mode"] = r["mode"]
    s["max_real_root_note"] = ("max_real_root = largest real part [1/s] of the roots of the state matrix that are not "
                               "exactly zero (neutral rigid-body / integrator roots excluded: "
                               f"{r['n_zero']} of {r['n_roots']}); negative = every mode decays, positive = "
                               "a growing root; response_growth tells whether it matters over this record "
                               "(growth factor exp(max_real_root x record length))")
    if g != "none" and "max_real_root_f" in r:
        share = r.get("max_real_root_lag_share")
        lagged = share is not None and share >= 0.5
        fit = s.get("rfa_fit_error")
        poor = s.get("rfa_fit_ok") is False
        origin = ("aerodynamic lag states of the rational-function fit (not a structural mode)" if lagged else
                  "structural mode coupled with the aerodynamics" if share is not None else "not known")
        s["response_growth_root"] = {
            "real_part": float(f"{r['max_real_root']:.7g}"), "frequency_hz": float(f"{r['max_real_root_f']:.7g}"),
            "damping_ratio": None if r.get("max_real_root_zeta") is None else float(f"{r['max_real_root_zeta']:.6g}"),
            "dominant_state": r["mode"].split("dominant state ")[-1],
            "lag_state_share": None if share is None else float(f"{share:.4g}"),
            "origin": origin + ("; the fit of the aerodynamics is poor (relative error "
                                f"{fit:.3g}), so the root can be an artefact of the fit" if (lagged or share is None) and poor
                                and isinstance(fit, (int, float)) else ""),
            "window_s": None if t_window is None else float(f"{t_window:.6g}")}
        s["response_growth_basis"] = (
            "response_growth_factor = exp(real part of the largest root x record length) is a property of the state "
            "matrix of the whole system over the longest record of the run; it is not measured on an output: "
            "whether an output shows the growth is in peak_at_end")
    if g == "slow":
        sig = r["max_real_root"]
        msg = (f"slowly growing root (real part {sig:.4g} 1/s, {r['mode']}, time to double "
               f"{np.log(2) / sig:.4g} s): the response grows by {100 * (fac - 1):.2g} % over this "
               f"{t_window:g} s record; the peaks of this record are not affected; a longer record would be")
        s["response_growth_note"] = msg
        out.log("  note: " + where + ": " + msg)
    elif g == "growing":
        msg = (f"{where} does not decay: the system has a growing root (real part {r['max_real_root']:.4g} 1/s, "
               f"{r['mode']}, time to double {np.log(2) / r['max_real_root']:.4g} s) at this flight point "
               "(flight speed above the flutter / divergence speed?); " + GROWTH_CLAUSE)
        lst = s.get("warnings")
        if not isinstance(lst, list):
            lst = [] if lst in (None, "", []) else [lst]
        if msg not in lst:
            lst.append(msg)
        s["warnings"] = lst
        out.log("  WARNING: " + msg)
        out._growth_warning = (msg, t_window)
    return r


GROWTH_CLAUSE = "the peaks and the critical gradient are values at the end of the time window, not design loads"
PEAK_END_FRACTION = 0.05      # a peak in the last 5 % of the record counts as "at the end of the record"


def record_peak_report(out, t, series, labels=None):
    """Per output (station loads, span cuts) of the critical record: ``peak_time`` (s), ``peak_at_end`` (true when
    the largest |value| lies in the last 5 % of the record) and ``end_over_peak`` (|last value| / peak), and the
    keys ``record_end_s`` / ``peak_at_end_rule``.  When the system has a growing root (``response_growth``
    growing) the warning says which outputs really peak at the end of the record and which do not, and
    ``response_growth_observed`` is written."""
    t = np.asarray(t, float)
    if t.size < 3:
        return
    t_end = float(t[-1])
    t_end_from = t_end - PEAK_END_FRACTION * (t_end - float(t[0]))
    tp, at_end, ratio = {}, {}, {}
    for lab in (labels if labels is not None else list(series)):
        y = np.abs(np.asarray(series[lab], float))
        if y.shape != t.shape or not np.all(np.isfinite(y)) or y.max() <= 0.0:
            continue
        i = int(np.argmax(y))
        tp[lab] = float(f"{t[i]:.6g}")
        at_end[lab] = bool(t[i] >= t_end_from)
        ratio[lab] = float(f"{y[-1] / y[i]:.4g}")
    if not tp:
        return
    s = out.summary
    s["record_end_s"] = float(f"{t_end:.6g}")
    s["peak_time"] = tp
    s["peak_at_end"] = at_end
    s["end_over_peak"] = ratio
    s["peak_at_end_rule"] = (f"peak_at_end is true when the largest absolute value of the output lies in the last "
                             f"{100 * PEAK_END_FRACTION:g} % of the record (t >= {t_end_from:.4g} s of {t_end:.4g} s): "
                             "only then is the peak an end-of-record value; end_over_peak = |last value| / peak")
    gw = getattr(out, "_growth_warning", None)
    if gw is not None and s.get("response_growth") == "growing":
        msg, tw = gw
        obs = [l for l, b in at_end.items() if b]
        s["response_growth_observed"] = bool(obs)
        if obs:
            return
        s["response_growth_observed_note"] = (
            "the growing root of the system does not show in the outputs of the critical record: none of them peaks "
            f"in the last {100 * PEAK_END_FRACTION:g} % of it (latest peak at t = {max(tp.values()):.4g} s of "
            f"{t_end:.4g} s)")
        new = msg.replace(GROWTH_CLAUSE,
                          f"in the critical record no output peaks at its end (latest peak at t = "
                          f"{max(tp.values()):.4g} s of {t_end:.4g} s), so the peaks are not end-of-record values, "
                          "but a model that is unstable at this flight point is not a design basis")
        lst = s.get("warnings")
        if isinstance(lst, list) and msg in lst:
            lst[lst.index(msg)] = new
            out._growth_warning = (new, tw)


# ----------------------------------------------------------------- main wing / auto stations
def main_wing(mesh):
    """Boxes of the main wing: the horizontal surface with the largest span on the y >= 0 side, plus the
    horizontal surfaces that continue it spanwise inside its chordwise extent (inboard / outboard
    panels).  Returns ``(box mask (N,), y_root, y_tip)`` or ``None``."""
    if mesh is None or not getattr(mesh, "n", 0):
        return None
    sid = np.asarray(mesh.surface_id)
    info = []
    for s in range(len(mesh.surfaces)):
        b = sid == s
        if not b.any() or np.abs(mesh.normal[b, 2]).mean() < 0.7:
            continue
        c = mesh.corners[b]
        info.append({"s": s, "y0": float(c[:, :, 1].min()), "y1": float(c[:, :, 1].max()),
                     "x0": float(c[:, :, 0].min()), "x1": float(c[:, :, 0].max()),
                     "xc": float(mesh.colloc[b, 0].mean())})
    if not info:
        return None
    for h in info:
        h["right"] = max(0.0, h["y1"] - max(h["y0"], 0.0))       # span on the y >= 0 side
    w = max(info, key=lambda h: h["right"])
    if w["right"] <= 0:
        return None
    span = w["y1"] - max(w["y0"], 0.0)

    def x_at(s, lo, hi):                                  # chordwise extent of surface s over lo <= y <= hi
        b = (sid == s) & (mesh.colloc[:, 1] >= lo) & (mesh.colloc[:, 1] <= hi)
        if not b.any():
            return None
        x = mesh.corners[b][:, :, 0]
        return float(x.min()), float(x.max())

    keep = []
    for h in info:
        if h["right"] <= 0 or not (w["x0"] <= h["xc"] <= w["x1"]):
            continue
        overlap = min(h["y1"], w["y1"]) - max(h["y0"], w["y0"])
        if h is w or h["y0"] >= w["y1"] - 1e-6 * span or h["y1"] <= w["y0"] + 1e-6 * span:
            keep.append(h["s"])                               # outboard / inboard panels of a cranked wing
        elif overlap > 0.02 * span:
            # a surface beside the wing in span is part of it only where it touches the wing chordwise (a flap or
            # aileron panel); a canard or tail inside the chordwise extent of a swept wing (HA144A / HA144D:
            # forward-swept wing over x 13.5..35 ft, canard at 10..20 ft) is not
            lo, hi = max(h["y0"], w["y0"]), min(h["y1"], w["y1"])
            hx, wx = x_at(h["s"], lo, hi), x_at(w["s"], lo, hi)
            if hx is None or wx is None:
                continue
            gap = max(hx[0] - wx[1], wx[0] - hx[1])
            if gap <= 0.05 * (wx[1] - wx[0]):
                keep.append(h["s"])
    mask = np.isin(sid, keep)
    y_root = max(min(h["y0"] for h in info if h["s"] in keep), 0.0)
    y_tip = float(mesh.corners[mask][:, :, 1].max())
    return mask, y_root, y_tip


def net_mass(case):
    """Nodal mass model (:func:`flaap.loads_net.nodal_mass_model`) of a case whose modal model has no FE matrices of
    its own (a Nastran bulk deck, a re-oriented FE model), else ``None``."""
    if getattr(case.modal, "fe", None) is not None or getattr(case, "extra", None) is None:
        return None
    from ..loads_net import nodal_mass_model
    return nodal_mass_model(case)[0]


def station_inertia(out, case, stations, spans=()) -> dict:
    """``{label: row}`` of the inertia part ``-T M Phi`` of the static loads at ``stations`` and the span cuts
    ``spans``, from the FE matrices of the modal model or :func:`net_mass`; empty (and logged) without a mass."""
    from ..loads import COMPONENTS as C6, modal_load_matrices
    every = list(stations) + list(spans)
    if getattr(case.modal, "fe", None) is not None:
        return {lab: r for s in every for lab, r in zip(s.labels, modal_load_matrices(case.modal, s)[0])}
    nm = net_mass(case)
    if nm is None:
        out.log("station loads: aerodynamic part only (no FE mass matrix in this modal model)")
        return {}
    from ..loads_net import OTHER_MASS_HINT, other_surface_mass, station_ops
    rows = {}
    for s in every:
        Ti = station_ops(nm, s, False).Ti
        rows.update({lab: Ti[C6.index(c)] for lab, c in zip(s.labels, s.components)})
    for s in stations:
        t = other_surface_mass(case, nm, s)
        if t:
            out.log("  warning: " + t + OTHER_MASS_HINT)
    out.log("station loads: net (air load + inertia of the grids beyond the cut)")
    return rows


def auto_span_stations(case, n: int = 10):
    """``n`` monitor stations (normal +y) from the wing root towards the tip on the main wing.  Each
    station's free body is the main-wing boxes outboard of the cut (``box_mask``) and the FE nodes whose
    nearest aero box is a main-wing box (``node_mask``: wing structure and wing-mounted masses, not the
    tail or fuselage).  Moments are about the local quarter chord."""
    from ..loads import MonitorStation
    mesh = case.mesh
    mw = main_wing(mesh)
    if mw is None or n < 1:
        return []
    mask, y0, y1 = mw
    node_mask = None
    fe = getattr(case.modal, "fe", None) or net_mass(case)
    if fe is not None:
        from scipy.spatial import cKDTree
        _, j = cKDTree(mesh.colloc).query(np.asarray(fe.nodes, float))
        node_mask = mask[j]
    cy = mesh.corners[:, :, 1]
    st = []
    for i in range(n):
        y = y0 + (y1 - y0) * i / n
        strip = mask & (cy.min(1) <= y + 1e-9) & (cy.max(1) >= y - 1e-9)
        if not strip.any():                                   # gap: nearest boxes of the wing
            d = np.abs(mesh.colloc[:, 1] - y)
            d[~mask] = np.inf
            strip = d <= d.min() + 1e-9
        xle, xte = mesh.corners[strip][:, :, 0].min(), mesh.corners[strip][:, :, 0].max()
        z = float(mesh.colloc[strip, 2].mean())
        st.append(MonitorStation(f"span{i + 1:02d}", [xle + 0.25 * (xte - xle), y, z], [0.0, 1.0, 0.0], COMPONENTS,
                                 box_mask=mask, node_mask=node_mask))
    return st


def trim_load_notes(fe: bool, y_root: float, station_loads: bool) -> dict:
    """Plain-words ``summary`` notes for the trim loads (static trim): ``root_loads`` is the first automatic span
    cut (main wing only), ``loads`` the monitor stations of the ``station`` keys (default ``root``, every lifting
    surface outboard of the cut); they differ by the aerodynamic load of the surfaces other than the main wing."""
    mass = ("aerodynamic box forces plus the inertia (n_z x weight) of the FE nodes outboard of the cut" if fe
            else "aerodynamic box forces only (no FE mass matrix)")
    notes = {"root_loads_note": f"net section load at the wing-root span cut y = {y_root:.4g} m, main-wing boxes "
                                f"and wing nodes outboard of it only (tail and fuselage excluded): {mass}; Fz in N, "
                                "Mx and My in N m about the local quarter chord; equals Fz / Mx / My of station "
                                "span01 in spanload_trim.txt"}
    if station_loads:
        notes["loads_note"] = (f"net loads at the monitor stations (station keys): every lifting surface "
                               f"outboard of each cut (wing and tail), {mass}; a station at the root differs "
                               "from root_loads by the aerodynamic load of the surfaces other than the main "
                               "wing; Fz in N, Mx and My in N m")
    return notes


def _fmt3(p):
    return "(" + ", ".join(f"{float(x):.4g}" for x in p) + ")"


def main_surface_names(case) -> str:
    """Names of the lifting surface(s) that make up the main wing (the free body of the span cuts)."""
    try:
        mw = main_wing(case.mesh)
        names = [sf.name or f"surface{i + 1}" for i, sf in enumerate(case.mesh.surfaces)]
        keep = sorted({int(i) for i in np.asarray(case.mesh.surface_id)[mw[0]]})
        return ", ".join(names[i] for i in keep)
    except Exception:                                                    # noqa: BLE001 - notes only
        return "main wing"


LOADS_BASIS_NOTES = {
    "maneuver_free": "The station and root loads are increments from the initial 1 g trimmed state, not totals; "
                     "add the loads of the 1 g trim for totals. The load factor n_z is a total (1 + increment).",
    "maneuver_lateral": "The station and root loads are increments from the initial trimmed state, not totals.",
    "maneuver_restrained": "The station and root loads are increments from the undeflected restrained wing, "
                           "not totals; the weight and the loads of the initial state are not in them.",
    "transient": "The station and root loads, like every output of this response, are increments to the trimmed "
                 "steady state at t = 0, not totals; add the loads of that state for totals.",
    "gust": "The station and root loads are increments to the 1 g level-flight loads (zero without a gust), "
            "not totals; add the loads of the 1 g trim for totals.",
    "turbulence": "The station and root loads are increments about the 1 g level-flight loads (a design "
                  "increment of the turbulence, plus or minus A_bar x U_sigma, or a realisation of it), "
                  "not totals; add the loads of the 1 g trim for totals.",
}


_STATES = (("alpha", "alpha [deg]"), ("q", "q [deg/s]"), ("theta", "theta [deg]"), ("phi", "phi [deg]"), ("p", "p [deg/s]"),
           ("psi", "psi [deg]"), ("r", "r [deg/s]"), ("beta", "beta [deg]"), ("n_y", "n_y"))
_LATERAL = (("phi", "bank_deg"), ("p", "roll_rate_deg_s"), ("psi", "yaw_deg"), ("r", "yaw_rate_deg_s"),
            ("beta", "beta_deg"), ("n_y", "ny"))


def state_series(fs: dict) -> dict:
    """Time-history columns of the flight states ``fs`` (:func:`flaap.maneuver.flight_states`)."""
    return {lab: fs[k] if k == "n_y" else np.degrees(fs[k]) for k, lab in _STATES if k in fs}


def state_units() -> dict:
    """Unit of each flight state of :func:`state_series`, by its bare name."""
    return {k: "g" if k == "n_y" else lab.split("[")[1].rstrip("]") for k, lab in _STATES}


def signed_peak(x) -> float:
    """The value of the largest magnitude, with its sign (a nose-down maneuver has its peak below zero)."""
    x = np.asarray(x, float)
    return float(x[int(np.argmax(np.abs(x)))])


def attach_load_factor(sysm) -> list[str]:
    """Load-factor increments of a free-flying model as outputs of ``sysm``: ``dnz`` (free plunge, up positive) and
    ``dny`` (free side translation), the acceleration of the centre of gravity / g.  Every mode counts with its
    mass coupling to the translation, so the reference point of the pitch or roll mode does not matter."""
    from ..timedomain import OutputGroup, cg_translation
    from ..trim import G0
    names = [str(n).lower() for n in sysm.names[:sysm.ns]]
    done = []
    for label, mode in (("dnz", "plunge"), ("dny", "lateral")):
        if mode not in names:
            continue
        i = names.index(mode)
        m = float(sysm.M[i, i])
        if m <= 0.0 or np.abs(sysm.K[i]).max() > 1e-8 * max(float(np.abs(sysm.K).max()), 1e-300):
            continue                                       # held by a spring: not a free aircraft
        sysm.add_output(OutputGroup([label], inertia=cg_translation(sysm.M, i)[None, :sysm.ns] / G0))
        done.append(label)
    return done


def lateral_peaks(S: dict, fs: dict) -> None:
    """``peak_bank_deg``, ``peak_roll_rate_deg_s`` ... (signed value of the largest magnitude) and the end values."""
    from .runner import _num
    for k, name in _LATERAL:
        if k not in fs:
            continue
        x = np.asarray(fs[k]) if k == "n_y" else np.degrees(fs[k])
        if k == "phi" and np.abs(fs[k]).max() > 0.6:
            from ..notices import warn
            warn(f"The bank angle reaches {np.abs(x).max():.0f} deg. The equations are linear (sin of the bank "
                 "angle = the angle, axes that do not turn with the aircraft): the sideslip and the side motion are "
                 "only rough at such an angle; the roll rate and the loads of the roll are less affected.")
        S[f"peak_{name}"] = _num(signed_peak(x))
        S.setdefault("final", {})[name] = _num(x[-1])


def add_loads_basis(summary: dict, kind: str) -> None:
    """``loads_basis`` (``increment``) and ``loads_basis_note`` (one sentence, ``LOADS_BASIS_NOTES[kind]``) next to
    the loads blocks (``root_loads``, ``peak_loads``, ``station_loads``) of the maneuver, transient and gust routes:
    whether those loads are increments from the trimmed state or totals.  Written once."""
    summary.setdefault("loads_basis", "increment")
    summary.setdefault("loads_basis_note", LOADS_BASIS_NOTES[kind])


def station_notes(case, span, stations=None, *, basis="", fe=None, station_net=None, station_air=False) -> dict:
    """Plain-words ``summary`` entries that say what ``root_loads`` and the monitor-station loads are (B36 / B39 /
    B42 / B52): the two are different cuts of the same response, so their numbers differ.

    * ``root_loads_ref`` ``{x, y, z}`` and ``root_loads_surfaces``: the first automatic span cut ``span01`` - boxes of
      the main (largest horizontal) surface outboard of it only, moments about its local quarter chord;
    * ``station_ref.<name>`` ``[x, y, z]`` and ``station_loads_note``: every monitor station of the ``station`` keys
      (or the route's default ``root``) - every lifting surface outboard of the cut (or the ``surfaces`` it names),
      moments about the station point, usually another x than the quarter chord (a factor 6-7 in My is a
      different axis, not a different surface);
    * ``root_loads_note``: both in words (routes that set their own ``root_loads_note`` append ``root_loads_def``).
    ``basis`` names what the loads are relative to (incremental / total); ``fe`` overrides the inertia flag;
    ``station_net`` says whether the stations hold the nodal inertia when that differs from the span cuts;
    ``station_air``: the outputs ``.aero`` (air load only) stand next to the net ones."""
    if not span:
        return {}
    st0 = span["stations"][0]
    inertia = (span.get("method") == "fsm") if fe is None else bool(fe)
    mass = ("aerodynamic box forces plus the nodal inertia of the FE nodes outboard of the cut (force summation)"
            if inertia else "aerodynamic box forces only (no FE mass matrix in this modal model, no inertia)")
    surf = main_surface_names(case)
    ref = {"x": float(st0.point[0]), "y": float(st0.point[1]), "z": float(st0.point[2])}
    d = (f"root_loads = span cut span01 at y = {ref['y']:.4g} m: boxes of surface(s) {surf} outboard of it only "
         f"(the other lifting surfaces are not in it), {mass}; Fz in N, Mx and My in N m about the point "
         f"root_loads_ref = {_fmt3(st0.point)} (local quarter chord of the cut); max / min over the time window"
         + (" (and over all gradients H for the gust envelope)" if "gust" in basis else "")
         + (f"; {basis}" if basis else ""))
    notes = {"root_loads_note": d, "root_loads_def": d, "root_loads_ref": ref, "root_loads_surfaces": surf}
    if stations:
        ref_s = {s.name: [float(x) for x in s.point] for s in stations}
        parts = []
        for s in stations:
            on = ", ".join(s.surfaces) if s.surfaces else "every lifting surface outboard of the cut"
            comps = "/".join(s.components)
            parts.append(f"{s.name} at {_fmt3(s.point)}, cut normal {_fmt3(s.normal)}, {on} ({comps})")
        vert = any(abs(float(s.normal[2])) > 0.7 for s in stations)
        notes["station_ref"] = ref_s
        s_net = inertia if station_net is None else bool(station_net)
        mass_s = ("aerodynamic box forces plus the nodal inertia of the FE nodes outboard of the cut" if s_net else
                  "aerodynamic box forces only (no inertia)")
        if s_net and station_air:
            mass_s += " (names ending in .aero: the aerodynamic box forces alone)"
        notes["station_loads_note"] = (
            "loads of the monitor stations (station keys; <name>.<component> in the time history and peak table, "
            "peak.* / peak_loads.* = max |value| over time): " + "; ".join(parts) + f"; {mass_s}; moments about the "
            "station's own point (station_ref), so Mx / My differ from root_loads (other reference point and, where "
            "the cut also crosses the tail, other surfaces; a factor of several in My is another axis, not another "
            "surface); forces in N, moments in N m"
            + ("; a vertical surface carries its load as the side force Fy, the bending Mx and the torsion Mz "
               "(its Fz is ~0)" if vert else ""))
        cmp_ = station_vs_root_sentence(ref["y"], surf, stations, root_net=inertia, station_net=s_net)
        notes["station_loads_note"] += "; " + cmp_
        notes["root_loads_note"] += "; " + cmp_
    return notes


def stations_have_inertia(labels, stations):
    """True / False when the output names say whether the station loads hold the nodal inertia (``.fsm`` / ``.mdm`` /
    ``.mam``: net, ``.aero``: air load only), None when they do not say."""
    own = [str(l).rsplit(".", 1)[-1] for l in labels for s in stations or [] if str(l).startswith(s.name + ".")]
    if any(e in ("fsm", "mdm", "mam") for e in own):
        return True
    return False if "aero" in own else None


def station_vs_root_sentence(y_root, surf, stations, *, root_net=True, station_net=True) -> str:
    """Why ``root_loads.Fz_max`` (span cut span01) and the peak of a monitor station at the root differ."""
    parts = []
    for s in stations:
        on = ", ".join(s.surfaces) if s.surfaces else "every lifting surface"
        parts.append(f"{s.name} at y = {float(s.point[1]):.4g} m ({on})")
    return (f"root_loads (cut span01 at y = {y_root:.4g} m, main wing ({surf}) only) and the monitor station(s) "
            f"{'; '.join(parts)} are different free bodies of the same response: a peak value is the maximum over time "
            + ("of the net section load (aerodynamic box forces plus nodal inertia of what lies outboard of the cut) of "
               "that one cut" if root_net and station_net else "of the aerodynamic load of that one cut"
               if not root_net and not station_net else
               "of that one cut, and the station loads hold the nodal inertia while root_loads and the spanwise loads "
               "are the aerodynamic load only" if station_net else
               "of that one cut, and root_loads holds the nodal inertia while the station loads are the aerodynamic "
               "load only") + ", so root_loads.Fz_max and peak_loads.<station>.Fz agree only when cut position, surfaces and "
            "reference point are the same (a cut further inboard carries the load of the strip between the cuts; a "
            "station that includes the tail also carries the tail load)")


def span_labels(stations, suffix=""):
    return {c: [f"{s.name}.{c}{suffix}" for s in stations] for c in COMPONENTS}


def span_method_text(method: str, v: dict) -> str:
    """Words for the span-station log line: the load recovery method of the automatic span cuts (always force
    summation, or the aerodynamic part only without FE matrices) and, when ``loads_method`` asks for another one,
    that it belongs to the ``loads_<run>.txt`` files."""
    text = ("loads method fsm (force summation: aero + inertia)" if method == "fsm"
            else "loads method aero (aerodynamic part only: no FE matrices)")
    chosen = [x for x in str(v.get("loads_method", "fsm")).lower().replace(",", " ").split() if x]
    if v.get("loads_output") and chosen and chosen != ["fsm"] and chosen != [method]:
        from .words_spec import label
        text += (f"; {label('loads_method')} {', '.join(chosen)} applies to the station loads of loads_<run>.txt, "
                 "the span cuts always use force summation")
    return text


def setup_span_stations(out, v, case, sysm, tab):
    """Build the automatic span stations (``span_stations``, default 10) and attach them to the
    aeroelastic system ``sysm`` as output rows (force summation when the mass matrix exists: FE matrices of the
    modal model or :func:`net_mass`; else the aerodynamic part only).  Returns ``dict(stations, method, labels)`` or ``None``."""
    n = int(v.get("span_stations", 10) or 0)
    if n <= 0 or case.mesh is None:
        return None
    from ..loads import station_output_group
    st = auto_span_stations(case, n)
    if not st:
        out.log("span stations: no horizontal main wing found, spanwise loads skipped")
        return None
    nm = net_mass(case)
    method = "fsm" if nm is not None or getattr(case.modal, "fe", None) is not None else "aero"
    try:
        station_output_group(sysm, tab, case.mesh, case.modal, st, method, nm=nm)
    except Exception as e:                                               # noqa: BLE001
        out.log(f"span stations skipped: {e}")
        return None
    suf = "" if method == "fsm" else ".aero"
    labels = [f"{s.name}.{c}{suf}" for s in st for c in COMPONENTS]
    out.log(f"span stations: {n} cuts on the main wing y = {st[0].point[1]:.3g} .. {st[-1].point[1]:.3g} m "
            f"({span_method_text(method, v)})")
    return {"stations": st, "method": method, "labels": labels, "set": set(labels)}


def anim_enabled(v):
    return bool(v.get("plots", True)) and bool(v.get("animation", True))


RIGID_NAMES = {"plunge", "pitch", "roll", "yaw", "surge", "sway", "heave"}


def rigid_mask(case):
    """True for the rigid-body generalized coordinates (body axes or ~0 Hz modes) of ``case.names``."""
    names = list(case.names)
    try:
        f = np.sqrt(np.maximum(np.diag(case.K)[:len(names)] / np.diag(case.M)[:len(names)], 0)) / (2 * np.pi)
    except Exception:                                                    # noqa: BLE001
        f = np.ones(len(names))
    return np.array([n in RIGID_NAMES or f[i] < 0.05 for i, n in enumerate(names)])


def modal_history(case, labels, Y, controls=None, elastic_only=True):
    """(nt, nm_aero) generalized coordinates in the order of the aero modes (``case.names`` + controls)
    from response outputs ``eta:<name>``; ``controls`` = {name: deflection (nt,)} for the control modes.
    Rigid-body coordinates are zeroed with ``elastic_only`` (the display then shows the elastic
    deformation and control deflections, not the flight-path motion)."""
    Y = np.atleast_2d(np.asarray(Y, float))
    names = list(case.names)
    ctrl = list(getattr(case, "controls", []) or [])
    eta = np.zeros((Y.shape[0], len(names) + len(ctrl)))
    for i, n in enumerate(names):
        if f"eta:{n}" in labels:
            eta[:, i] = Y[:, labels.index(f"eta:{n}")]
    if elastic_only:
        eta[:, :len(names)][:, rigid_mask(case)] = 0.0
    for j, n in enumerate(ctrl):
        if controls and n in controls:
            eta[:, len(names) + j] = np.asarray(controls[n], float)
    return eta


def time_response_outputs(out, v, case, t, labels, Y, name, title, span, *, env=None, signal=None,
                          controls=None, meta=None, env_label="envelope", stations=None, basis=""):
    """Spanwise load file / figure and the deformation animation of a time response (outputs ``labels``,
    ``Y`` (nt, nout)).  ``env`` = (max, min) arrays over ``span['labels']`` for an envelope that spans more
    cases than this response (gust gradients).  Adds ``root_loads`` to the summary together with the notes of
    :func:`station_notes` (``stations`` = the monitor stations of the route, ``basis`` = incremental / total);
    returns those notes (``root_loads_def`` is only returned, not written)."""
    t = np.asarray(t, float)
    notes = {}
    Y = np.atleast_2d(np.asarray(Y, float))
    sp = None
    if span:
        cols = [labels.index(l) for l in span["labels"]]
        Ys = Y[:, cols]
        emax, emin = env if env is not None else (None, None)
        res = write_spanload(out, name, span["stations"], span["labels"], t, Ys, title, emax, emin, span["method"],
                             meta=meta, plots=bool(v.get("plots", True)))
        ix = res["idx"]
        out.summary["root_loads"] = {f"{c}_{k}": float(f"{arr[ix[c][0]]:.7g}") for c in COMPONENTS
                                     for k, arr in (("max", res["env_max"]), ("min", res["env_min"]))}
        out.summary["root_loads"]["y"] = float(res["y"][0])
        notes = station_notes(case, span, stations, basis=basis, station_net=stations_have_inertia(labels, stations),
                              station_air=any(str(l).startswith(s.name + ".") and str(l).endswith(".aero")
                                              for l in labels for s in stations or []))
        out.summary.update({k: x for k, x in notes.items() if k != "root_loads_def"})
        sp = {"y": res["y"], "comp": "Mx", "Y": Ys[:, ix["Mx"]], "env_max": res["env_max"][ix["Mx"]],
              "env_min": res["env_min"][ix["Mx"]], "unit": UNITS["Mx"], "title": "spanwise bending Mx",
              "env_label": env_label}
    if anim_enabled(v) and case.mesh is not None:
        eta = modal_history(case, labels, Y, controls)
        try:
            write_animation(out, name, case, t, eta, title, span=sp, signal=signal)
        except Exception as e:                                           # noqa: BLE001
            out.log(f"  animation {name} failed: {e}")
    return notes


# ----------------------------------------------------------------- spanload file
def write_spanload(out, name, stations, labels, t, Y, title, env_max=None, env_min=None, method="fsm",
                   note="", meta=None, plots=True, suffix=None):
    """``spanload_<name>.txt``: station table, envelope (max / min of each component per station) and the
    time-resolved distribution ``frames`` (one row per time, columns ``<comp>:<station>``).

    ``labels`` = output labels of ``Y`` (nt, nout); ``env_max`` / ``env_min`` (nout,) default to the
    max / min over time of ``Y``."""
    Y = np.atleast_2d(np.asarray(Y, float))
    ns = len(stations)
    if suffix is None:
        suffix = {"fsm": "", "aero": ".aero", "both": ".fsm", "mdm": ".mdm"}.get(method, "")
    lab = span_labels(stations, suffix)
    idx = {c: [labels.index(l) for l in lab[c]] for c in COMPONENTS}
    emax = Y.max(0) if env_max is None else np.asarray(env_max, float)
    emin = Y.min(0) if env_min is None else np.asarray(env_min, float)
    y = np.array([s.point[1] for s in stations])
    data = {"stations": {"name": [s.name for s in stations], "y": y.tolist(),
                         "x_ref": [float(s.point[0]) for s in stations], "z_ref": [float(s.point[2]) for s in stations]},
            "components": list(COMPONENTS), "units": dict(UNITS), "method": method, "note": note,
            "meta": meta or {}, "t": np.asarray(t, float).tolist(),
            "envelope": {c: {"max": emax[idx[c]].tolist(), "min": emin[idx[c]].tolist()} for c in COMPONENTS},
            "loads": {c: Y[:, idx[c]].tolist() for c in COMPONENTS}}
    out.data(f"spanload_{name}", data, "spanload", title)
    root = Y[:, idx["Mx"][0]]
    kpk = int(np.argmax(np.abs(root)))
    res = {"peak_index": kpk, "y": y, "idx": idx, "env_max": emax, "env_min": emin}
    if not plots:
        return res
    plt = _plt()
    fig, axs = plt.subplots(1, 3, figsize=(12, 3.6))
    for a, c in zip(axs, COMPONENTS):
        a.fill_between(y, emin[idx[c]], emax[idx[c]], color="#9fbfd6", alpha=0.5, label="envelope")
        a.plot(y, Y[kpk, idx[c]], "o-", color="#b84d48", ms=3, lw=1.4, label=f"t = {t[kpk]:.3f} s (peak root Mx)")
        a.axhline(0, color="0.5", lw=0.6)
        a.set_xlabel("y [m]"); a.set_ylabel(f"{c} [{UNITS[c]}]"); a.grid(alpha=0.3)
        a.set_title({"Fz": "shear Fz", "Mx": "bending Mx", "My": "torque My (about c/4)"}[c], fontsize=10)
    axs[0].legend(fontsize=7)
    fig.suptitle(title, fontsize=10)
    fig.tight_layout()
    out.savefig(fig, f"spanload_{name}.png", title)
    return res


# ----------------------------------------------------------------- deformation / animation
def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt


def display_shapes(case):
    """(nm, N, 4, 3) physical 3-D displacement of the aero box corners per unit modal coordinate:
    structural u + theta x r where the modal model has node shapes, else the splined normal displacement
    along the box normal.  Modes beyond the structural ones (hinge DOFs) use the normal displacement."""
    from .runner import aero_corner_shapes, corner_displacements
    h = aero_corner_shapes(case)                                         # (nm_aero, N, 4)
    hn = h[..., None] * case.mesh.normal[None, :, None, :]
    d = None
    try:
        d = corner_displacements(case)
    except Exception:                                                    # noqa: BLE001
        d = None
    if d is None:
        return hn
    nm = min(d.shape[0], hn.shape[0])
    return np.concatenate([d[:nm], hn[nm:]], axis=0)


def deformed_corners(case, eta, D=None):
    """Corner displacement (..., N, 4, 3) for modal coordinates ``eta`` (..., nm) of ``case.names``."""
    D = display_shapes(case) if D is None else D
    eta = np.asarray(eta)
    nm = min(D.shape[0], eta.shape[-1])
    return np.tensordot(eta[..., :nm], D[:nm], axes=([-1], [0]))


def _cmap(name):
    import matplotlib
    try:
        return matplotlib.colormaps[name]
    except AttributeError:                                               # matplotlib < 3.5
        from matplotlib import cm
        return cm.get_cmap(name)


def _surface_figure(plt, case, figsize, side_panels):
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    fig = plt.figure(figsize=figsize)
    if side_panels:
        gs = fig.add_gridspec(side_panels, 2, width_ratios=[1.35, 1])
        ax3 = fig.add_subplot(gs[:, 0], projection="3d")
        axs = [fig.add_subplot(gs[i, 1]) for i in range(side_panels)]
    else:
        ax3 = fig.add_subplot(1, 1, 1, projection="3d")
        axs = []
    ax3.add_collection3d(Poly3DCollection(list(case.mesh.corners), facecolors=(0, 0, 0, 0), edgecolor="0.6",
                                          linewidths=0.15, linestyles=":"))
    for ax in (ax3.xaxis, ax3.yaxis, ax3.zaxis):                       # light axes: orientation only
        ax.set_pane_color((1, 1, 1, 0))
        ax.set_major_locator(__import__("matplotlib").ticker.MaxNLocator(3))
        ax.set_tick_params(labelsize=6, pad=0)
    ax3.set_xlabel("x", fontsize=7, labelpad=-8); ax3.set_ylabel("y", fontsize=7, labelpad=-8)
    ax3.set_zlabel("z", fontsize=7, labelpad=-8)
    ax3.view_init(28, -125)
    return fig, ax3, axs


def _surface(ax3, pts, colors):
    """Add the deformed aero surface (a new collection: Poly3DCollection.set_verts is unreliable)."""
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    p = Poly3DCollection(list(pts), facecolors=colors, edgecolor="0.25", linewidths=0.1)
    ax3.add_collection3d(p)
    return p


def _save_gif(fig, path, nframes, update, fps=12, dpi=72, ax3=None):
    """Write an animated GIF: each frame is rendered once and the frames go to Pillow directly.

    ``update(f)`` sets frame ``f`` and returns the artists that change.  The static part of the figure
    (axes, ticks, labels, colour bar, curves) is drawn once and kept as a background; each frame restores
    it and draws only the changing artists on top (blitting).  The 3-D collections of ``ax3`` (undeformed
    outline, deformed surface) are drawn every frame in the depth order Axes3D.draw would use.  The frames
    share one palette (no dithering).  It replaces FuncAnimation + PillowWriter, which drew the whole figure
    about three times per frame (11.4 s for the 36-frame Goland flutter mode); if blitting is not available
    the figure is drawn once per frame."""
    from PIL import Image
    fig.set_dpi(dpi)
    canvas = fig.canvas
    arts = list(update(0))

    def dyn():
        return [a for a in (list(ax3.collections) if ax3 is not None else []) if a not in arts] + arts

    def grab():
        buf = np.asarray(canvas.buffer_rgba())
        return Image.fromarray(np.ascontiguousarray(buf[..., :3]))

    def draw_dynamic(items):
        in3 = [a for a in items if ax3 is not None and a.axes is ax3 and hasattr(a, "do_3d_projection")]
        if in3:
            depth = {id(a): a.do_3d_projection() for a in in3}
            for a in sorted(in3, key=lambda a: depth[id(a)], reverse=True):
                ax3.draw_artist(a)
        for a in items:
            if a in in3:
                continue
            (a.axes.draw_artist if a.axes is not None else fig.draw_artist)(a)

    frames, hidden = [], []
    try:
        hidden = [a for a in dyn() if a.get_visible()]
        for a in hidden:
            a.set_visible(False)
        canvas.draw()
        bg = canvas.copy_from_bbox(fig.bbox)
        for a in hidden:
            a.set_visible(True)
        for f in range(nframes):
            if f:
                arts = list(update(f))
            canvas.restore_region(bg)
            draw_dynamic(dyn())
            frames.append(grab())
    except (AttributeError, NotImplementedError, TypeError):   # no blitting: full draw per frame
        frames = []
        for a in hidden:
            a.set_visible(True)
        for f in range(nframes):
            update(f)
            canvas.draw()
            frames.append(grab())
    sample = [frames[i] for i in sorted({0, len(frames) // 3, (2 * len(frames)) // 3})]
    w, h = sample[0].size
    strip = Image.new("RGB", (w, h * len(sample)))
    for i, im in enumerate(sample):
        strip.paste(im, (0, i * h))
    pal = strip.quantize(colors=256)
    nod = getattr(Image, "Dither", Image).NONE
    # keep the white background white: Pillow's palette lookup works on 5-bit colour cells (approximate),
    # so every near-white entry (all channels >= 248, the cell of white) becomes pure white
    p = pal.getpalette()
    rgb = np.asarray(p[:768], int).reshape(-1, 3)
    for i in np.flatnonzero((rgb >= 248).all(1) | (np.arange(len(rgb)) == np.argmin((255 - rgb).sum(1)))):
        p[3 * i:3 * i + 3] = [255, 255, 255]
    pal.putpalette(p)
    gif = [im.quantize(palette=pal, dither=nod) for im in frames]
    gif[0].save(str(path), save_all=True, append_images=gif[1:], duration=int(1000 / fps), loop=0)
    return path


def write_animation(out, name, case, t, eta, title, *, signal=None, span=None, nframes=48, phase=False,
                    color=None, color_label="w [m]"):
    """``figures/anim_<name>.gif``: aero surface deformed by Σ η_i(t) φ_i (magnified, colour = normal
    displacement or ``color`` per box and frame), with optional side panels:

    ``span``   = dict(y, comp, Y (nt, ns), env_max, env_min, unit): spanwise distribution at t + envelope,
    ``signal`` = (label, values (nt,)): a time history with a moving marker.
    ``phase``  = True: ``t`` is a phase angle (flutter mode animation, label 'phase')."""
    try:
        import PIL  # noqa: F401
    except ImportError:
        out.log(f"  animation {name}: Pillow is not installed, GIF skipped")
        return None
    if case.mesh is None:
        return None
    plt = _plt()
    t = np.asarray(t, float)
    eta = np.asarray(eta)
    nt = t.size
    sel = np.unique(np.linspace(0, nt - 1, min(nframes, nt)).round().astype(int))
    D = display_shapes(case)
    disp = deformed_corners(case, eta[sel], D).real                     # (nf, N, 4, 3)
    c0 = case.mesh.corners
    L = float(np.ptp(c0.reshape(-1, 3), axis=0).max())
    dmax = float(np.abs(disp).max())
    if not dmax > 0:
        out.log(f"  animation {name}: zero deformation, GIF skipped")
        return None
    mag = 0.12 * L / dmax
    mag = float(f"{mag:.2g}") if mag < 10 else float(round(mag, -int(np.floor(np.log10(mag)))))
    wn = np.einsum("fnkc,nc->fn", disp, case.mesh.normal) / 4 if color is None else np.asarray(color)[sel]
    lim = float(np.abs(wn).max()) or 1.0
    side = (span is not None) + (signal is not None)
    fig, ax3, axs = _surface_figure(plt, case, (11, 5.2) if side else (7.5, 5.2), side)
    from matplotlib import cm
    from matplotlib.colors import Normalize
    norm = Normalize(-lim, lim)
    cmap = _cmap("coolwarm")
    holder = [_surface(ax3, c0 + mag * disp[0], cmap(norm(wn[0])))]
    allpts = np.concatenate([c0.reshape(-1, 3), (c0 + mag * disp[np.argmax(np.abs(disp).reshape(len(sel), -1).max(1))]).reshape(-1, 3)])
    from .runner import _set_equal_3d
    _set_equal_3d(ax3, allpts, zoom=0.8)
    fig.colorbar(cm.ScalarMappable(norm, cmap), ax=ax3, shrink=0.55, pad=0.0, label=color_label)
    ttl = fig.suptitle("", fontsize=9)
    arts = []
    ia = 0
    if span is not None:
        a = axs[ia]; ia += 1
        y = np.asarray(span["y"])
        a.fill_between(y, span["env_min"], span["env_max"], color="#9fbfd6", alpha=0.45,
                       label=span.get("env_label", "envelope"))
        Ysp = np.asarray(span["Y"])
        ln, = a.plot(y, Ysp[0], "o-", color="#b84d48", ms=3, lw=1.5, label="at t")
        a.axhline(0, color="0.5", lw=0.6)
        lo = min(float(np.min(span["env_min"])), float(np.min(Ysp)), 0.0)
        hi = max(float(np.max(span["env_max"])), float(np.max(Ysp)), 0.0)
        pad = 0.08 * (hi - lo) if hi > lo else 1.0
        a.set_ylim(lo - pad, hi + pad)
        a.set_xlabel("y [m]"); a.set_ylabel(f"{span['comp']} [{span.get('unit', '')}]", fontsize=8)
        a.set_title(span.get("title", f"spanwise {span['comp']}"), fontsize=9); a.grid(alpha=0.3)
        a.legend(fontsize=7, loc="upper right")
        arts.append(("span", ln))
    if signal is not None:
        a = axs[ia]
        sigs = signal if isinstance(signal, list) else [signal]
        cols = ["#3f6f91", "#c98a2b", "#5b8c5a", "#8a5fa0"]
        for n, (lab, val) in enumerate(sigs):
            a.plot(t, val, lw=1.2, color=cols[n % 4], label=lab)
            mk, = a.plot([t[0]], [val[0]], "o", color="#b84d48")
            arts.append(("signal", (mk, None, np.asarray(val))))
        vl = a.axvline(t[0], color="#b84d48", lw=0.8)
        arts.append(("signal", (None, vl, None)))
        a.set_xlabel("phase [rad]" if phase else "t [s]")
        if len(sigs) > 1:
            a.legend(fontsize=7, loc="upper right")
        else:
            a.set_ylabel(sigs[0][0], fontsize=8)
        a.grid(alpha=0.3)
    fig.tight_layout(rect=(0, 0, 1, 0.9))

    def frame(f):
        k = sel[f]
        holder[0].remove()
        holder[0] = _surface(ax3, c0 + mag * disp[f], cmap(norm(wn[f])))
        tag = f"phase {t[k]:.2f} rad" if phase else f"t = {t[k]:.3f} s"
        ttl.set_text(f"{title}\n{tag}  ·  displacement ×{mag:g}")
        for kind, obj in arts:
            if kind == "span":
                obj.set_ydata(np.asarray(span["Y"])[k])
            else:
                mk, vl, val = obj
                if mk is not None:
                    mk.set_data([t[k]], [val[k]])
                if vl is not None:
                    vl.set_xdata([t[k], t[k]])
        return [holder[0], ttl] + [o for kind, obj in arts
                                   for o in ((obj,) if kind == "span" else obj[:2]) if o is not None]

    path = out.fig / f"anim_{name}.gif"
    _save_gif(fig, path, len(sel), frame, fps=12, dpi=72, ax3=ax3)
    plt.close(fig)
    out.file(f"figures/anim_{name}.gif", "figure", f"Animation: {title}")
    out.log(f"  animation figures/anim_{name}.gif ({len(sel)} frames, displacement x{mag:g})")
    return path


def write_deformed_still(out, name, case, eta, title, color=None, color_label="w [m]", span=None):
    """``figures/<name>.png``: one deformed shape (static trim, divergence mode) coloured by the normal
    displacement or ``color`` (per box), with an optional spanwise distribution panel (``span`` as in
    :func:`write_animation`, ``Y`` (ns,))."""
    if case.mesh is None:
        return
    plt = _plt()
    from matplotlib import cm
    from matplotlib.colors import Normalize
    from .runner import _set_equal_3d
    disp = deformed_corners(case, np.asarray(eta)[None, :]).real[0]
    c0 = case.mesh.corners
    L = float(np.ptp(c0.reshape(-1, 3), axis=0).max())
    dmax = float(np.abs(disp).max()) or 1.0
    mag = 0.1 * L / dmax
    mag = float(f"{mag:.2g}")
    v = np.einsum("nkc,nc->n", disp, case.mesh.normal) / 4 if color is None else np.asarray(color, float)
    if color is None:
        lim = float(np.abs(v).max()) or 1.0
        norm, cmap = Normalize(-lim, lim), _cmap("coolwarm")
    else:
        norm, cmap = Normalize(float(v.min()), float(v.max()) if v.max() > v.min() else v.min() + 1), _cmap("viridis")
    fig, ax3, axs = _surface_figure(plt, case, (11, 4.8) if span is not None else (7.5, 5), 1 if span is not None else 0)
    pts = c0 + mag * disp
    _surface(ax3, pts, cmap(norm(v)))
    _set_equal_3d(ax3, np.concatenate([c0.reshape(-1, 3), pts.reshape(-1, 3)]), zoom=0.8)
    fig.colorbar(cm.ScalarMappable(norm, cmap), ax=ax3, shrink=0.55, pad=0.0, label=color_label)
    ax3.set_title(f"{title}\ndisplacement ×{mag:g} (dotted: undeformed)", fontsize=9)
    if span is not None:
        a = axs[0]
        a.plot(span["y"], span["Y"], "o-", color="#b84d48", ms=3)
        a.axhline(0, color="0.5", lw=0.6)
        a.set_xlabel("y [m]"); a.set_ylabel(f"{span['comp']} [{span.get('unit', '')}]"); a.grid(alpha=0.3)
        a.set_title(span.get("title", f"spanwise {span['comp']}"), fontsize=9)
    fig.tight_layout()
    out.savefig(fig, f"{name}.png", title)


def last_cycles(t, freq_hz, ncyc=3):
    """Slice of the last ``ncyc`` periods of a time history (the settled LCO / response), or the last
    quarter of the record when the frequency is unknown."""
    t = np.asarray(t, float)
    if freq_hz is not None and np.isfinite(freq_hz) and freq_hz > 0:
        i0 = int(np.searchsorted(t, t[-1] - ncyc / freq_hz))
    else:
        i0 = t.size - max(t.size // 4, 2)
    return slice(max(0, min(i0, t.size - 2)), None)


def write_section_animation(out, name, sec, t, h, alpha, beta, title, *, signal=None, nframes=48):
    """``figures/anim_<name>.gif``: 2-D pitch-plunge-flap airfoil (half chord ``sec.b``, elastic axis at
    ``a b``, hinge at ``c b`` from mid-chord; h positive up, alpha nose up, beta trailing edge down),
    magnified uniformly so the motion is visible, with the undeformed chord and an optional signal panel."""
    try:
        import PIL  # noqa: F401
    except ImportError:
        out.log(f"  animation {name}: Pillow is not installed, GIF skipped")
        return None
    plt = _plt()
    t = np.asarray(t, float)
    h, alpha = np.asarray(h, float), np.asarray(alpha, float)
    beta = np.zeros_like(t) if beta is None else np.asarray(beta, float)
    b, a, c = float(sec.b), float(sec.a), float(sec.c)
    sel = np.unique(np.linspace(0, t.size - 1, min(nframes, t.size)).round().astype(int))
    rot = float(np.max(np.abs(alpha)) + np.max(np.abs(beta)))
    hm = float(np.max(np.abs(h)))
    mag = min(np.radians(18) / rot if rot > 0 else np.inf, 0.6 * b / hm if hm > 0 else np.inf)
    mag = 1.0 if not np.isfinite(mag) else max(1.0, float(f"{mag:.2g}"))
    x = np.linspace(-b, b, 81)
    xi = (x + b) / (2 * b)                                # NACA 0012 thickness, display only
    th = 2 * 5 * 0.12 * 2 * b * (0.2969 * np.sqrt(xi) - 0.1260 * xi - 0.3516 * xi ** 2 + 0.2843 * xi ** 3
                                 - 0.1015 * xi ** 4)

    def shape(k):
        al, be, hh = mag * alpha[k], mag * beta[k], mag * h[k]
        xs, zs = x.copy(), np.zeros_like(x)
        f = x > c * b                                     # flap: rotate about the hinge, TE down
        xs[f] = c * b + (x[f] - c * b) * np.cos(be)
        zs[f] = -(x[f] - c * b) * np.sin(be)
        up, lo = zs + th / 2, zs - th / 2
        out_ = []
        for z in (up, lo):                                # pitch about the elastic axis (nose up) + plunge
            dx, dz = xs - a * b, z
            out_.append((a * b + dx * np.cos(al) + dz * np.sin(al), hh - dx * np.sin(al) + dz * np.cos(al)))
        return out_

    side = signal is not None
    fig = plt.figure(figsize=(11, 4.2) if side else (7, 4.2))
    ax = fig.add_subplot(1, 2, 1) if side else fig.add_subplot(1, 1, 1)
    ax.plot([-b, b], [0, 0], ":", color="0.6", lw=0.8)
    ax.plot([a * b], [0], "k+", ms=8)
    ax.annotate("e.a.", (a * b, 0), (a * b, -0.25 * b), fontsize=7, ha="center", color="0.4")
    if c < 1:
        ax.plot([c * b], [0], "x", color="0.4", ms=5)
    (u, l) = shape(sel[0])
    pu, = ax.fill(np.r_[u[0], l[0][::-1]], np.r_[u[1], l[1][::-1]], color="#7aa6c8", ec="#2f4f6a", lw=1.0)
    ea, = ax.plot([], [], "o", color="#b84d48", ms=4)
    lim_z = max(0.7 * b, mag * hm + 0.6 * b)
    ax.set_xlim(-1.35 * b, 1.35 * b); ax.set_ylim(-lim_z, lim_z); ax.set_aspect("equal")
    ax.set_xlabel("x [m] (flow →)"); ax.set_ylabel("z [m]"); ax.grid(alpha=0.25)
    arts = []
    if side:
        a2 = fig.add_subplot(1, 2, 2)
        lab, val = signal
        val = np.asarray(val)
        a2.plot(t, val, lw=1.1, color="#3f6f91")
        mk, = a2.plot([t[0]], [val[0]], "o", color="#b84d48")
        vl = a2.axvline(t[0], color="#b84d48", lw=0.8)
        a2.set_xlabel("t [s]"); a2.set_ylabel(lab, fontsize=8); a2.grid(alpha=0.3)
        arts = [mk, vl, val]
    ttl = fig.suptitle("", fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.9))

    def frame(f):
        k = sel[f]
        (u, l) = shape(k)
        pu.set_xy(np.c_[np.r_[u[0], l[0][::-1]], np.r_[u[1], l[1][::-1]]])
        ea.set_data([a * b], [mag * h[k]])
        ttl.set_text(f"{title}\nt = {t[k]:.3f} s  ·  h {h[k]:+.3g} m, α {np.degrees(alpha[k]):+.2f}°, "
                     f"β {np.degrees(beta[k]):+.2f}°  ·  motion ×{mag:g}")
        if arts:
            arts[0].set_data([t[k]], [arts[2][k]])
            arts[1].set_xdata([t[k], t[k]])
        return [pu, ea, ttl] + (arts[:2] if arts else [])

    path = out.fig / f"anim_{name}.gif"
    _save_gif(fig, path, len(sel), frame, fps=12, dpi=72)
    plt.close(fig)
    out.file(f"figures/anim_{name}.gif", "figure", f"Animation: {title}")
    out.log(f"  animation figures/anim_{name}.gif ({len(sel)} frames, motion x{mag:g})")
    return path
