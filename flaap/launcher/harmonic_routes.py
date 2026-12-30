"""``model freeplay``, ``mode describing_function`` with harmonic balance (:mod:`flaap.harmonic_balance`): several
harmonics (key ``lco_harmonics``), several nonlinear elements, laws that are not symmetric, a steady angle of attack.

:func:`run` serves the plants of :mod:`flaap.launcher.nonlinear_routes` and the two built-in ones of
:mod:`flaap.launcher.ext_routes`.  It writes the files of the describing function (``curves_lco_df.txt``,
``curves_lco_tm_vs_df.txt``, ``figures/lco_bifurcation.png``) with one group of curves per element, and the same
summary keys; ``lco_method`` says which of the two methods made them.
"""
from __future__ import annotations

import time

import numpy as np

from .builder import velocity_range
from .runner import _num, _plt, jlist, write_curves

METHOD = "harmonic balance"
#: colours of the figure: stable, unstable, time marching
BLUE, ORANGE, INK = "#257de0", "#f47230", "#23302c"
KIND_NOTE = {
    "period doubling": "the cycle gives way to one of twice its period",
    "a second frequency grows": "a second frequency builds up and the motion is no longer periodic",
}


def _as_list(x):
    return list(x) if isinstance(x, (list, tuple)) else [x]


def _spans(V, on) -> str:
    """``'48 to 52 m/s and at 60 m/s'`` for the entries of the sorted speeds ``V`` with ``on``."""
    out, i = [], 0
    while i < len(V):
        j = i
        while on[i] and j + 1 < len(V) and on[j + 1]:
            j += 1
        if on[i]:
            out.append(f"{V[i]:.4g} to {V[j]:.4g} m/s" if j > i else f"at {V[i]:.4g} m/s")
        i = j + 1
    return " and ".join(out)


def _no_cycle_note(els, df, V_fK, Vs, alpha0) -> str:
    from .nonlinear_spec import lco_note
    if len(els) == 1 and els[0].friction <= 0 and els[0].c2 <= 0 and not alpha0 and els[0].law.is_odd:
        return lco_note(df.V_f0, V_fK, float(Vs[0]), float(Vs[-1]))
    txt = f"No stable limit cycle in {Vs[0]:.4g} .. {Vs[-1]:.4g} m/s."
    if alpha0:
        txt += (" The steady load at this angle of attack can hold an element on one side of its gap; a smaller angle "
                "or another speed range may still have one.")
    return txt


def run(out, m, rho, v, harmonics: int, alpha0: float, t_end: float, dt: float, integ: str, amps, history,
        extra_row=None, V_fK: float = float("nan")) -> None:
    """Limit cycles over ``velocities`` and the time-marching check.

    ``m``: :class:`flaap.nonlinear_fe.MultiNonlinearAeroelastic`; ``alpha0`` [deg]; ``amps``: initial element
    deflections of the time marching; ``history(r, infos, V)`` writes the time history of the middle speed;
    ``extra_row(r)`` gives further columns of a time-marching row; ``V_fK``: flutter speed with the outer stiffness
    when it is known from a wider search than the sweep."""
    from ..harmonic_balance import harmonic_balance_lco
    from .ext_routes import lco_ranges
    els = m.elements
    ne, e = len(els), els[0]
    f = np.array([x.disp_factor for x in els])
    unit = [x.unit_label for x in els]
    Vs = velocity_range(v)
    asked = [float(V) for V in _as_list(v["tm_velocities"])] if "tm_velocities" in v else None
    inside = [V for V in asked or [] if Vs[0] <= V <= Vs[-1]]
    t0 = time.perf_counter()
    df = harmonic_balance_lco(m, rho, np.unique(np.r_[Vs, inside]), harmonics, alpha0=float(np.radians(alpha0)),
                              log=out.log)
    out.log(f"harmonic balance with {harmonics} harmonic{'s' if harmonics > 1 else ''} over {Vs.size} speeds: "
            f"{time.perf_counter() - t0:.1f} s")
    V_fold = float(df.V[df.stable].min()) if df.stable.any() else float("nan")
    if not np.isfinite(V_fK):
        V_fK = df.V_fK
    out.summary.update({"lco_method": METHOD, "lco_harmonics": int(harmonics), "V_f_linear": _num(V_fK),
                        "V_f0": _num(df.V_f0), "V_fold": _num(V_fold)})
    if alpha0:
        out.summary["alpha0_deg"] = _num(alpha0)
    if not np.isfinite(V_fold):
        out.summary["lco_note"] = _no_cycle_note(els, df, V_fK, Vs, alpha0)
        out.log("  " + out.summary["lco_note"])
    out.log(f"V_f(outer stiffness) = {V_fK:.4g} m/s, V_f(stiffness in the gap) = {df.V_f0:.4g} m/s, "
            f"stable LCO from {V_fold:.4g} m/s")
    rng, rtxt = lco_ranges(df, Vs, f[0], unit[0])
    if ne > 1 and rng:
        rtxt += f" The amplitude is that of {e.name}."
    out.summary["lco_ranges"], out.summary["lco_ranges_note"] = rng, rtxt
    out.log("  " + rtxt)
    if df.folds:
        out.summary["lco_turning_points"] = [{"V": _num(V), f"A_{unit[0]}": _num(f[0] * a),
                                              "f_hz": _num(w / (2 * np.pi))} for V, a, w in sorted(df.folds)]
    notes = []
    for kind, words in KIND_NOTE.items():
        on = [any(df.kind[i] == kind for i in np.nonzero(np.abs(df.V - V) <= 1e-9 * V)[0]) for V in Vs]
        if any(on):
            notes.append(f"{_spans(Vs, on)}: {words}")
    if notes:
        out.summary["lco_instability_note"] = ("Some unstable cycles mark the start of another motion that this method "
                                               "does not follow (" + "; ".join(notes) + "). Time marching shows it.")
        out.log("  " + out.summary["lco_instability_note"])

    _curves(out, df, els, Vs, inside, f, unit, V_fK, V_fold)

    tm_V = asked if asked is not None else (
        list(np.linspace(V_fold, min(V_fK, Vs[-1]) if np.isfinite(V_fK) else Vs[-1], 5)[1:-1])
        if np.isfinite(V_fold) else [])
    rows = []
    for V in tm_V:
        t0 = time.perf_counter()
        cycles = df.at(V)

        def march(V=V, cyc=None):
            view, xp, dp = m, None, np.zeros(ne)
            if alpha0:
                view, xp = m.preloaded_model(V, rho, float(np.radians(alpha0)))
                dp = np.array([x.info["delta_static"] for x in view.elements])
            x0 = view.initial_amplitudes(V, rho, amps) if cyc is None else 1.05 * df.start[cyc["nearest"]]
            r = view.simulate(V, rho, t_end, x0=x0, dt=dt, integrator=integ)
            if alpha0:
                ns = r.eta.shape[1]
                r.x, r.eta, r.etad = r.x + xp, r.eta + xp[:ns], r.etad + xp[ns:2 * ns]
                r.deltas = r.deltas + dp
                r.delta = r.deltas[:, 0]
            return r, [r.element_lco(j) for j in range(ne)]

        r, li = march()
        start = "initial deflection"
        if cycles and li[0].kind == "decay":              # a cycle that this deflection does not reach: start next to it
            r, li = march(cyc=cycles[-1])
            start = "next to the cycle"
        c = min(cycles, key=lambda c: abs(c["amplitude"][0] - li[0].amplitude)) if cycles else None
        dt_run = round(time.perf_counter() - t0, 2)
        for j, x in enumerate(els):
            u = unit[j]
            mid = lambda b, a: _num(0.0 if abs(b) < 1e-6 * abs(a) else f[j] * b)      # noqa: B023 - round-off is zero
            row = {"V": _num(V), **({"element": x.name} if ne > 1 else {}), "kind": li[j].kind,
                   f"A_tm_{u}": _num(f[j] * li[j].amplitude),
                   f"A_hb_{u}": _num(f[j] * c["amplitude"][j]) if c else None,
                   f"mean_tm_{u}": mid(li[j].mean, li[j].amplitude),
                   f"mean_hb_{u}": mid(c["mean"][j], c["amplitude"][j]) if c else None,
                   "f_tm_hz": _num(li[j].frequency), "f_hb_hz": _num(c["omega"] / (2 * np.pi)) if c else None,
                   "start": start, "t_s": dt_run}
            if j == 0 and extra_row is not None:
                row.update(extra_row(r))
            rows.append(row)
            out.log(f"  V = {V:7.3f}{' ' + x.name if ne > 1 else ''}: time marching {li[j].kind} (from "
                    f"{'the ' if start[0] == 'i' else ''}{start}), A = {row[f'A_tm_{u}']} {u}, f = {row['f_tm_hz']} Hz | "
                    f"harmonic balance A = {row[f'A_hb_{u}']}, f = {row['f_hb_hz']} Hz")
        if r.diverged:
            out.log(f"    the response diverged: march stopped at t = {r.t_stop:.4g} s")
        if V == tm_V[len(tm_V) // 2]:
            history(r, li, float(V))
    out.summary["time_marching"] = rows
    if rows:
        cur, nan = {}, float("nan")
        for j, x in enumerate(els):
            mine = [r_ for r_ in rows if r_.get("element", x.name) == x.name]
            head = _head("A", x, ne, unit[j])
            for k, lab in (("tm", "time marching"), ("hb", METHOD)):
                cur[f"{head}:{lab}"] = [nan if r_[f"A_{k}_{unit[j]}"] is None or (k == "tm" and r_["kind"] == "decay")
                                        else r_[f"A_{k}_{unit[j]}"] for r_ in mine]
        write_curves(out, "lco_tm_vs_df", tm_V, cur, "LCO amplitude: time marching vs harmonic balance", "V [m/s]",
                     f"A [{unit[0]}]", meta={"method": METHOD})
    if v.get("plots", True):
        _plot(out, df, els, rows, f, unit, V_fK)


def _head(what, e, ne, unit) -> str:
    return f"{what} {e.name.replace(':', '_')} [{unit}]" if ne > 1 else f"{what} [{unit}]"


def _branches(df) -> list:
    """The branches with more than the turning point they start from."""
    turn = {(float(V), float(a)) for V, a, _ in df.folds}
    return [b for b in df.branches() if b.size > 1 or (b.size and (float(df.V[b[0]]), float(df.A[b[0]])) not in turn)]


def _has_mean(df, j) -> bool:
    return bool(df.V.size and np.any(np.abs(df.el_mean[:, j]) > 1e-3 * np.abs(df.el_amplitude[:, j])))


def _curves(out, df, els, Vs, inside, f, unit, V_fK, V_fold) -> None:
    """``curves_lco_df.txt``: one column per branch of the solution (stable part, whole branch); the speeds of the
    turning points are added to the sweep, so the branches meet there."""
    x = np.unique(np.r_[Vs, inside, [V for V, _, _ in df.folds]])
    cur, ne = {}, len(els)
    what = []
    for j, e in enumerate(els):
        what.append((_head("A", e, ne, unit[j]), f[j] * df.el_amplitude[:, j]))
        if _has_mean(df, j):
            what.append((_head("mean", e, ne, unit[j]), f[j] * df.el_mean[:, j]))
    what.append(("f [Hz]", df.omega / (2 * np.pi)))
    branches = _branches(df)
    for head, y in what:
        k = 0
        for idx in branches:
            s = df.on_branch(idx, x, y, True)
            if np.isfinite(s).any():
                k += 1
                cur[f"{head}:stable {k}"] = s
        for k, idx in enumerate(branches):
            cur[f"{head}:all {k + 1}"] = df.on_branch(idx, x, y)
    if not cur or not branches:                                    # no cycle: an empty column keeps the file readable
        cur = {f"{what[0][0]}:stable 1": np.full(x.size, np.nan), "f [Hz]:stable 1": np.full(x.size, np.nan)}
    out.data("curves_lco_df", {"x": jlist(x, 7), "curves": {k: jlist(c, 6) for k, c in cur.items()},
                               "xlabel": "V [m/s]", "ylabel": f"A [{unit[0]}]", "logy": False,
                               "meta": {"V_f_linear": _num(V_fK), "V_f0": _num(df.V_f0), "V_fold": _num(V_fold),
                                        "element": els[0].name, "method": METHOD, "harmonics": int(df.harmonics)}},
             "curves", "LCO amplitude and frequency (harmonic balance)")


def _plot(out, df, els, rows, f, unit, V_fK) -> None:
    plt = _plt()
    ne = len(els)
    panels = []
    for j, e in enumerate(els):
        panels.append((f"Amplitude of {e.name} [{unit[j]}]", f[j] * df.el_amplitude[:, j], j, f"A_tm_{unit[j]}"))
        if _has_mean(df, j):
            panels.append((f"Middle of the motion of {e.name} [{unit[j]}]", f[j] * df.el_mean[:, j], j,
                           f"mean_tm_{unit[j]}"))
    panels.append(("LCO frequency [Hz]", df.omega / (2 * np.pi), 0, "f_tm_hz"))
    nc = min(3, len(panels))
    nr = -(-len(panels) // nc)
    fig, ax = plt.subplots(nr, nc, figsize=(4.6 * nc, 3.7 * nr), squeeze=False)
    for a in ax.flat[len(panels):]:
        a.set_visible(False)
    for a, (lab, y, j, key) in zip(ax.flat, panels):
        for idx in _branches(df):
            V, w, s = df.V[idx], y[idx], df.stable[idx]
            i = 0
            while i < V.size:                                      # runs of equal stability, joined to the next one
                k = i
                while k + 1 < V.size and s[k + 1] == s[i]:
                    k += 1
                q = slice(i, min(k + 2, V.size) if not s[i] else k + 1)
                a.plot(V[q], w[q], color=BLUE if s[i] else ORANGE, lw=2 if s[i] else 1.6, ls="-" if s[i] else (0, (4, 2)),
                       marker="o" if q.stop - q.start == 1 else None, ms=4)
                i = k + 1
        for r in rows:
            if r.get("element", els[j].name) == els[j].name and r["kind"] != "decay" and r.get(key) is not None:
                a.plot(r["V"], r[key], "^", color=INK, ms=8, mec="white", mew=1.2)
        for Vx, c in ((df.V_f0, "0.55"), (V_fK, "0.35")):
            if np.isfinite(Vx) and df.V.size:
                a.axvline(Vx, color=c, ls=":", lw=1)
        a.grid(color="0.9", lw=0.6)
        a.set_axisbelow(True)
        a.spines[["top", "right"]].set_visible(False)
        a.set_xlabel("V [m/s]")
        a.set_title(lab, fontsize=9, loc="left")
    a = ax[0, 0]
    if df.stable.any():
        a.plot([], [], color=BLUE, lw=2, label="stable")
    if df.stable.size and not df.stable.all():
        a.plot([], [], color=ORANGE, lw=1.6, ls=(0, (4, 2)), label="unstable")
    if any(r["kind"] != "decay" for r in rows):
        a.plot([], [], "^", color=INK, ms=8, mec="white", mew=1.2, label="time marching")
    if a.get_legend_handles_labels()[0]:
        a.legend(fontsize=8, frameon=False)
    n = df.harmonics
    fig.suptitle(f"Limit cycles by harmonic balance ({n} harmonic{'s' if n > 1 else ''})", fontsize=11)
    fig.tight_layout()
    out.savefig(fig, "lco_bifurcation.png", "LCO amplitude / frequency vs speed (harmonic balance)")
