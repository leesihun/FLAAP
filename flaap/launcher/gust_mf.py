"""The worst gust of each load (:func:`flaap.gust.matched_filter`): route ``gust`` / ``mode matched_filter`` and, with
the control law, route ``ase`` / ``mode matched_filter`` (:mod:`flaap.launcher.ase_loads`)."""
from __future__ import annotations

import numpy as np

from ..errors import InputError
from .runner import Output, _num, _plt, write_timehist


def _targets(v: dict, labels: list, span, st, defaults=None) -> list:
    want = v.get("matched_loads")
    want = [] if want in (None, "", "none") else [str(x) for x in (want if isinstance(want, (list, tuple)) else [want])]
    if want:
        low = {str(l).lower(): l for l in labels}         # the config parser writes list values in lower case
        # root.Mx names the same load as root.Mx.fsm (or .mdm / .aero, whichever the run has)
        want = [next((low[x.lower() + m] for m in ("", ".fsm", ".mdm", ".aero") if x.lower() + m in low), x) for x in want]
        bad = [x for x in want if x not in labels]
        if bad:
            from ..errors import InputError
            loads = [l for l in labels if ":" not in l]
            raise InputError(f"matched_loads {', '.join(bad)}: not an output of this run; loads: {', '.join(loads[:30])}",
                             field_name="matched_loads", hint=f"matched_loads {loads[0] if loads else labels[0]}")
        return list(dict.fromkeys(want))
    if defaults:
        return list(defaults)
    own = [l for s in (st or []) for l in labels if l.startswith(s.name + ".")]
    return own or (list(span["labels"][:3]) if span else [l for l in labels if l.startswith("etadd:")][:3])


def _fine_lines(om, H, period: float):
    """``H`` by cubic splines on lines close enough for a record of ``period`` seconds (the turbulence spectrum varies
    over V / L, much faster than the transfer functions near 0 Hz; a short period would wrap the slow gust tail)."""
    from scipy.interpolate import CubicSpline
    d = np.diff(om)
    if om.size < 4:
        return om, H
    step = min(2 * np.pi / period, float(np.max(d)))
    if np.allclose(d, d[0], rtol=1e-6) and d[0] <= step * (1 + 1e-9):
        return om, H
    f = np.linspace(om[0], om[-1], min(int(np.ceil((om[-1] - om[0]) / step)) + 1, 160001))
    return f, CubicSpline(om, H, axis=0)(f)


def matched_outputs(out: Output, v: dict, ss, V: float, us: float, res: dict, span, monset, st, *, defaults=None,
                    columns=None, units=None, replays=None) -> list:
    """Worst gust, time-correlated loads and the time-integration check for every target load.  ``defaults``: the
    targets without ``matched_loads``; ``columns(target, peak, y, labels)`` -> more columns of the record of a target
    (``y`` the response to its worst gust); ``units`` of the signals whose name does not give them; ``replays``
    ``{tag: f}``: the same gust on another model, ``f(target, t, gust, window)`` -> ``(peak, signals)`` (gust = ``wg`` and
    its rate; tag ``limited``: actuator limits, ``nonlinear``: nonlinear elements)."""
    from .. import gust as G
    from .. import gust_shapes as GS
    labels = list(res["labels"])
    om, H = np.asarray(res["omega"]), np.asarray(res["H"])
    L = float(v.get("turbulence_length", 762.0))
    targets = _targets(v, labels, span, st, defaults)
    spanset = span["set"] if span else set()
    show = [l for l in labels if l in targets or (l not in spanset and l not in monset and not l.startswith("eta"))]
    labels, H = show, H[:, [labels.index(l) for l in show]]
    om, H = _fine_lines(om, H, 20.0 * L / V)
    Phi = G.psd_function(GS.spectrum(v))(om, V, 1.0, L)
    if not us > 0:
        raise InputError("The turbulence intensity is 0, so there is no gust to look for.",
                         field_name="turbulence_intensity", hint="turbulence_intensity 15   # [m/s]")
    recs, corr, shapes = [], {}, {}
    for z in targets:
        i = labels.index(z)
        try:
            m = G.matched_filter(om, H, Phi, i, us, n=int(2 ** np.ceil(np.log2(4 * om.size))))
        except ValueError as e:
            out.log(f"  {z}: {e}")
            continue
        t, wg, y = m["t"], m["wg"], m["y"]
        k0 = int(np.argmax(y[:, i]))
        # independent check: the same gust history integrated on the state space
        u = np.zeros((t.size, len(ss.inputs)))
        u[:, ss.inputs.index("wg")] = wg
        u[:, ss.inputs.index("wg_dot")] = np.gradient(wg, t)
        ys, _ = ss.simulate(t, u)
        zs = ys[:, list(ss.outputs).index(z)]
        half = t.size // 4
        sim = float(zs[half:].max())
        corr[z] = {l: float(y[k0, labels.index(l)]) for l in show}
        recs.append({"load": z, "peak": float(y[k0, i]), "U_sigma_A_bar": m["peak"], "A_bar": m["Abar"],
                     "time_integration_peak": sim, "gust_max": float(wg.max()), "gust_min": float(wg.min()),
                     **(columns(z, float(y[k0, i]), y, labels) if columns else {})})
        out.log(f"matched filter {z}: peak {y[k0, i]:.6g} (U_sigma A_bar = {m['peak']:.6g}; the gust integrated in time gives "
                f"{sim:.6g}); gust velocity {wg.min():.4g} .. {wg.max():.4g} m/s")
        # record around the peak: where the gust or the load is above 0.1 % of its largest value
        big = np.abs(wg) > 2e-3 * np.abs(wg).max()
        big |= np.abs(y[:, i]) > 2e-3 * np.abs(y[:, i]).max()
        idx = np.nonzero(big)[0]
        a, b = max(int(idx[0]) - 5, 0), min(int(idx[-1]) + 6, t.size)
        # at most about 2500 rows over the whole record, and every sample around the peak load
        sl = np.union1d(np.arange(a, b, max(1, (b - a) // 2500)), np.arange(max(a, k0 - 500), min(b, k0 + 501)))
        shapes[z] = (t[sl] - t[k0], wg[sl], y[sl, i])
        lim = {}
        for tag, f in (replays or {}).items():
            recs[-1][f"peak_{tag}"], yl = f(z, t, np.c_[wg, np.gradient(wg, t)], slice(a, b))
            lim.update({f"{l}:{tag}": yl[l][sl] for l in show if l in yl})
        head = lambda k: k.rsplit(":", 1)[0] if k in lim else k                                       # noqa: E731
        unit = {k: units[head(k)] for k in [*show, *lim] if head(k) in units} if units else {}
        write_timehist(out, "matched_" + z.replace(".", "_").replace(":", "_"), t[sl] - t[k0],
                       {"wg [m/s]": wg[sl], **{l: y[sl, labels.index(l)] for l in show}, **lim},
                       f"Worst gust of {z}: peak {y[k0, i]:.5g} at t = 0", {"matched_load": z, "U_sigma": us, "V": V},
                       **({"units": unit} if units else {}))
    if not recs:
        raise ValueError("matched filter: none of the chosen loads responds to the gust")
    from .signal_units import coordinate_units, fill_units
    case = getattr(out, "case", None)
    every = dict.fromkeys([*show, *(out.summary.get("A_bar") or {})])
    known = {**(coordinate_units(case) if case is not None else {}), **(units or {})}
    known, _ = fill_units(every, {k: u for k, u in known.items() if k in every})
    out.data("matched_filter", {
        "units": known,
        "U_sigma": float(us), "velocity": float(V), "turbulence_length": L, "loads": recs,
        "correlated": [{"matched_load": z, **{l.replace(" ", "_"): x for l, x in c.items()}} for z, c in corr.items()],
        "meta": {"units": "N, N m, m/s", "peak": "largest load of any gust with the design turbulence energy = U_sigma A_bar",
                 "correlated": "loads at the instant of that peak, for the gust in timehist_matched_<load>.txt; the "
                               "negative gust gives all loads with the opposite sign"}},
        "matched_filter", "Worst gust of each load (matched filter)")
    out.summary["matched_filter"] = {r["load"]: {k: _num(x) for k, x in r.items() if k != "load"} for r in recs}
    out.summary["correlated_loads"] = {z: {l: _num(x) for l, x in c.items()} for z, c in corr.items()}
    if v.get("plots", True):
        plt = _plt()
        fig, axs = plt.subplots(2, 1, figsize=(7.5, 5.6), sharex=True)
        for z, (t, w, y) in shapes.items():
            axs[0].plot(t, w, lw=1.2, label=z)
            axs[1].plot(t, y / np.abs(y).max(), lw=1.2, label=z)
        span_t = max(min(6 * float(np.sqrt(np.sum(t ** 2 * w ** 2) / max(np.sum(w ** 2), 1e-300))) for t, w, _ in shapes.values()), 0.2)
        axs[1].set_xlim(max(-span_t, min(s[0][0] for s in shapes.values())), min(span_t, max(s[0][-1] for s in shapes.values())))
        axs[0].set_ylabel("gust velocity [m/s]"); axs[1].set_ylabel("load / its peak"); axs[1].set_xlabel("time from the peak load [s]")
        for a in axs:
            a.grid(alpha=0.3)
        axs[0].legend(fontsize=8)
        axs[0].set_title(f"Worst gust of each load, U_sigma = {us:.3g} m/s")
        out.savefig(fig, "matched_filter.png", "Worst gust of each load")
    return recs
