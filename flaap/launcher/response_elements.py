"""Nonlinear elements (rows ``nonlinearN``) in the time responses: transient force / eject, gust discrete, ase.

The rows are those of ``model freeplay`` (:mod:`flaap.launcher.nonlinear_spec`): a freeplay, bilinear, preloaded,
cubic or tabulated spring, with or without dry friction, at a control hinge, between two grids or in place of a CELAS
of a Nastran deck.  The solver is :mod:`flaap.nonlinear_response`.

A route calls :func:`setup` as soon as the case is built (residual vectors change the mode set, so the GAF table comes
after it), marches the model with :attr:`Elements.elements`, marches the comparison with :meth:`Elements.outer`, and
hands both histories to :meth:`Elements.report` and :meth:`Elements.series`.

The linear comparison has every element replaced by its outer stiffness (no gap, no friction).  A stability statement
is made for that model and for the one with the stiffness inside the gap.
"""
from __future__ import annotations

import copy

import numpy as np

from .nonlinear_spec import NL_DEFAULTS_GENERAL, element_specs

LABEL, LOAD_LABEL = "element:", "element_load:"
LINEAR = ":linear"
ASSUMPTION = ("nonlinear elements: exact switching between their straight-line pieces; the rest of the model is linear about "
              "the trimmed steady state")


def setup(out, v: dict, case):
    """:class:`Elements` of the case, or None without ``nonlinearN`` rows.  With residual vectors the modes of ``case``
    are replaced."""
    specs = element_specs(v)
    if not specs:
        return None
    from .nonlinear_routes import _build_elements, _collect, _residual
    out.log(f"nonlinear elements: {len(specs)}")
    items = _collect(case, specs, out.log)
    self = Elements()
    self.items = items
    self.w_hi = float(np.sqrt(np.max(np.abs(np.linalg.eigvals(np.linalg.solve(case.M, case.K))))))
    self.Kdiag0 = np.diag(np.asarray(case.K, float)).copy()
    self.b0 = [np.array(it["b"], float) for it in items]
    self.gex, self.rinfo = _residual(out, case, items, v)
    self.elements = _build_elements(out, case, items, v)
    contain_dampers(case, self.elements)
    _ground_beyond_cuts(v, case, items)
    self.steady = [float(it["spec"]["steady"] or 0.0) for it in items]
    self.tol = float(v.get("nonlinear_check_tol", NL_DEFAULTS_GENERAL["nonlinear_check_tol"]))
    return self


def _ground_beyond_cuts(v: dict, case, items) -> None:
    """Warn of the stations whose loads leave out an element to ground (a CELAS, or a spring that is in the stiffness
    matrix of the deck, is found there: ``loads.warn_ground_spring_beyond_cut``)."""
    from ..loads import warn_ground_element_beyond_cut
    from ..nodal_loads import node_ids
    from ..transient import find_node
    from .response import auto_span_stations
    from .runner import _stations
    n = int(v.get("span_stations", 0) or 0)
    stations = list(_stations(v)) + (auto_span_stations(case, n) if n and case.mesh is not None else [])
    in_deck = case.extra.get("nastran_fe") is not None
    for it in items:
        d = it["spec"]
        if it["kind"] != "node" or d["node"] is None or d["node2"] is not None or d["celas"] is not None \
                or (in_deck and it["K_nom"]):
            continue
        nodes = np.asarray(case.modal.nodes, float)
        x = nodes[find_node(nodes, node_ids(case), node=d["node"])]
        for st in stations:
            warn_ground_element_beyond_cut(d.get("name") or d["key"], x, nodes, st)


def contain_dampers(case, elements) -> None:
    """Put the viscous constants of the elements into the damping matrix of ``case``."""
    if not any(e.c > 0 for e in elements):
        return
    from ..nonlinear_fe import add_dampers
    C = add_dampers(case.C(), elements)
    if "hinge_MKC" in case.extra:
        M, K, _ = case.extra["hinge_MKC"]
        case.extra["hinge_MKC"] = (M, K, C)
    else:
        case.modal.C = C


def _trend(t, y, window: float):
    """Half peak-to-peak amplitude in the last third of the last ``window`` seconds, and the value it tends to when the
    change from one third to the next keeps falling by the same ratio (nan: the change does not fall)."""
    t0 = t[-1] - window
    a = []
    for i in range(3):
        m = (t >= t0 + i * window / 3) & (t <= t0 + (i + 1) * window / 3)
        a.append(0.5 * float(np.ptp(y[m])) if m.sum() > 2 else np.nan)
    d1, d2 = a[1] - a[0], a[2] - a[1]
    if abs(d2) <= 1e-3 * a[2]:
        return a[2], a[2]
    q = d2 / d1 if d1 else np.nan
    return a[2], a[2] + d2 * q / (1.0 - q) if 0.0 < q < 1.0 else np.nan


class Elements:
    """The elements of one run (``elements``, ``steady`` load of each) and what is reported about them."""

    def stiffness(self, K, which: str = "outer"):
        """``K`` with every element at its outer stiffness or at the one inside its gap (``which="gap"``)."""
        K = np.array(K, float)
        for e in self.elements:
            b = np.asarray(e.b, float)[:K.shape[0]]
            K += ((e.K_ref if which == "outer" else e.K_gap) - e.K_nom) * np.outer(b, b)
        return K

    def linear(self, system, which: str = "outer"):
        """Copy of the aeroelastic ``system`` with every element at its outer or gap stiffness."""
        s = copy.copy(system)
        s.K = self.stiffness(system.K, which)
        return s

    def response(self, system, V: float, rho: float):
        """The model with the elements under a gust: takes the place of its ``StateSpace``."""
        from ..nonlinear_response import NonlinearResponse, element_plant
        return NonlinearResponse(element_plant(system, self.elements, V, rho), self.elements, self.steady)

    def one_sided(self) -> bool:
        """The response to a load is not the mirror image of that to the opposite load."""
        if any(self.steady):
            return True
        for e in self.elements:
            x = float(e.scale) * np.linspace(0.05, 5.0, 100)
            f = np.array([[float(e.law.moment(s * xi)) for xi in x] for s in (1.0, -1.0)])
            if np.max(np.abs(f[0] + f[1])) > 1e-9 * np.max(np.abs(f)):
                return True
        return False

    def record(self, plant) -> float:
        """Least time [s] to follow a motion that grows inside the gap: five times its growth time, at most 10 s."""
        s = float(np.max(np.linalg.eigvals(plant.matrix(1)).real))
        return min(10.0, 5.0 / s) if s > 1e-6 else 0.0

    def units(self) -> dict:
        from .nonlinear_routes import _force_unit
        u = {}
        for e in self.elements:
            for tail in ("", LINEAR):
                u[f"{LABEL}{e.name}{tail}"] = e.unit_label
                u[f"{LOAD_LABEL}{e.name}{tail}"] = _force_unit(e)
        return u

    def series(self, deflection, force, eta, t, base=None) -> dict:
        """Histories in the user's units (deg or m; N m or N).  ``deflection`` / ``force`` (nt, ne) of the nonlinear run,
        ``eta`` (nt, ns) the coordinates of the linear one, ``base`` ``{element: (nt,)}`` the motion of the far end of
        an element in the linear one (the output of the actuator behind a hinge), ``t`` the time of the samples."""
        out = {}
        for j, e in enumerate(self.elements):
            y = (self.steady[j] / e.K_ref if e.K_ref else 0.0) + eta @ np.asarray(e.b, float)[:eta.shape[1]]
            y = y - (base or {}).get(e.name, 0.0)
            out[f"{LABEL}{e.name}"] = deflection[:, j] * e.disp_factor
            out[f"{LABEL}{e.name}{LINEAR}"] = y * e.disp_factor
            out[f"{LOAD_LABEL}{e.name}"] = force[:, j]
            out[f"{LOAD_LABEL}{e.name}{LINEAR}"] = y * e.K_ref + (e.c * np.gradient(y, t) if e.c > 0 else 0.0)
        return out

    def report(self, out, K, t, ser: dict, events: int, t_quiet: float, gap_root: float) -> list:
        """Summary keys ``elements``, ``nonlinearity``, ``residual_vectors``, ``element_response`` and
        ``element_events``; returns the warnings.  ``K``: stiffness of the marched model, ``ser``: :meth:`series`,
        ``t_quiet`` [s]: end of the last load, ``gap_root`` [1/s]: largest real part with the stiffness inside the gaps
        (positive: small motions grow, so the motion cannot die out)."""
        from ..nonlinear import lco_from_history
        from .nonlinear_routes import _force_unit, element_report
        from .runner import _num
        rows, warns = element_report(out, self.elements, self.items, self.b0, self.Kdiag0, np.diag(np.asarray(K, float)),
                                     self.gex, self.rinfo, self.tol)
        res = []
        for j, e in enumerate(self.elements):
            y, y1 = (ser[f"{LABEL}{e.name}{s}"] for s in ("", LINEAR))
            f, f1 = (ser[f"{LOAD_LABEL}{e.name}{s}"] for s in ("", LINEAR))
            row = {"name": e.name, "unit": e.unit_label, "load_unit": _force_unit(e), "steady_load": _num(self.steady[j]),
                   "steady_deflection": _num(y[0]), "max": _num(y.max()), "min": _num(y.min()),
                   "max_linear": _num(y1.max()), "min_linear": _num(y1.min()), "load_max": _num(f.max()),
                   "load_min": _num(f.min()), "load_max_linear": _num(f1.max()), "load_min_linear": _num(f1.min())}
            text = ""
            free = float(t[-1] - t_quiet)
            if free > 0.05 * float(t[-1] - t[0]):
                floor = 1e-3 * max(np.ptp(y), 1e-300)
                i = lco_from_history(t, y, 0.5 * free, amp_floor=floor)
                small = i.amplitude <= floor
                if gap_root > 0 and not small and np.isfinite(i.frequency):      # settles slowly: judge the last cycles
                    i = lco_from_history(t, y, min(0.5 * free, 16.0 / i.frequency), amp_floor=floor)
                state = {"decay": "decays", "growing": "grows", "irregular": "irregular", "lco": "steady oscillation"}[i.kind]
                a, limit = _trend(t, y, 0.5 * free)
                if state == "decays" and gap_root > 0 and not small:
                    state = "still shrinking"
                elif state == "steady oscillation" and abs(limit - a) > 0.03 * a:
                    state = "still shrinking" if limit < a else "still growing"
                row["after_load"] = state
                text = f"; after the last load the motion {state}" if state in ("decays", "grows") else (
                    "; after the last load " + {"irregular": "an irregular motion", "still shrinking": "a slowly shrinking "
                                                "oscillation", "still growing": "a slowly growing oscillation"}
                    .get(state, "a steady oscillation") + f" of +/- {i.amplitude:.4g} {e.unit_label} remains")
                if state.startswith("still") and np.isfinite(limit) and limit > 0:
                    row["after_load_amplitude_limit"] = _num(limit)
                    text += f" (tends to about {limit:.3g})"
                if state != "decays":
                    row["after_load_amplitude"] = _num(i.amplitude)
                    if np.isfinite(i.frequency):
                        row["after_load_frequency"] = _num(i.frequency)
                        text += f" at {i.frequency:.4g} Hz"
            res.append(row)
            out.log(f"  element {e.name}: {y.min():.4g} .. {y.max():.4g} {e.unit_label} (linear {y1.min():.4g} .. "
                    f"{y1.max():.4g}), load {f.min():.4g} .. {f.max():.4g} {row['load_unit']} (linear {f1.min():.4g} .. "
                    f"{f1.max():.4g}){text}")
        out.summary.update({"elements": rows, "nonlinearity": "; ".join(f"{r['name']}: {r['type']}" for r in rows),
                            "residual_vectors": self.rinfo, "element_response": res, "element_events": int(events)})
        if not events and all(e.law.piecewise_linear and e.c2 <= 0 for e in self.elements):
            text = ("no element left its straight-line piece in this time history: its loads are those of the linear model")
            out.summary["element_events_note"] = text
            out.log("  " + text)
        states = [r.get("after_load") for r in res]
        if all(states):
            out.summary["response_decayed"] = all(x == "decays" for x in states)
        if "grows" in states:
            warns.append("the response with the nonlinear elements still grows at the end of the run: its peaks are those of "
                         "this record (t_end), not design values")
        return warns

    def gap_root(self, out, root: float, mode: str):
        """Summary keys of the model with every element at the stiffness inside its gap (``root`` [1/s])."""
        from .runner import _num
        out.summary["max_real_root_gap"] = _num(root)
        out.summary["max_real_root_gap_mode"] = mode
        text = ("small motions grow (stiffness inside the gaps: largest real part "
                f"{root:.4g} 1/s, {mode}): a limit cycle is possible at this flight point") if root > 0 else (
                f"small motions decay (stiffness inside the gaps: largest real part {root:.4g} 1/s)")
        out.summary["element_note"] = text
        out.log("  " + text)

    def internal(self) -> list:
        """Output names of the elements in :class:`flaap.nonlinear_response.NonlinearResponse` (rad / m, N m / N)."""
        from ..nonlinear_response import FORCE_PREFIX, PREFIX
        return [p + e.name for e in self.elements for p in (PREFIX, FORCE_PREFIX)]

    def gust_report(self, out, K, r, ser: dict, events: int, t_quiet: float, env: dict, gap, R):
        """:meth:`report` and :meth:`gap_root` of a gust run ``r``, with the extremes over the whole envelope ``env``;
        ``gap``: state space with the stiffness inside the gaps, ``R``: :mod:`flaap.launcher.response`."""
        from ..notices import warn
        from .runner import _num
        g = R.root_stability(gap.A, gap.states)
        for w in self.report(out, K, r.t, ser, events, t_quiet, g["max_real_root"]):
            out.log("  warning: " + w)
            warn(w)
        self.gap_root(out, g["max_real_root"], g["mode"])
        for e, row, (y, f) in zip(self.elements, out.summary["element_response"], zip(*[iter(self.internal())] * 2)):
            for lab, name, fac in ((y, "", e.disp_factor), (f, "load_", 1.0)):
                j = env["labels"].index(lab)
                row[f"{name}envelope_max"] = _num(fac * env["max"][:, j].max())
                row[f"{name}envelope_min"] = _num(fac * env["min"][:, j].min())
            row["envelope_critical_H"] = _num(env["critical_H"][y])
        out.summary["element_gust_note"] = ("the response is not proportional to the gust velocity: the peaks hold for the gust "
                                            "velocities of this run")
        out.summary["max_real_root_note"] += "; for the model with every nonlinear element at its outer stiffness"

    def figure(self, out, ser: dict):
        """Load against deflection of every element, with the straight line of the linear model."""
        from .nonlinear_routes import _force_unit
        from .runner import _plt
        plt = _plt()
        n = len(self.elements)
        nc = min(n, 3)
        nr = (n + nc - 1) // nc
        fig, axs = plt.subplots(nr, nc, figsize=(4.4 * nc, 3.2 * nr + 0.4), squeeze=False)
        for a, e in zip(axs.ravel(), self.elements):
            for tail, sty, lab in ((LINEAR, dict(color="0.6", lw=1.0), "linear"), ("", dict(lw=1.2), "nonlinear")):
                a.plot(ser[f"{LABEL}{e.name}{tail}"], ser[f"{LOAD_LABEL}{e.name}{tail}"], label=lab, **sty)
            a.set_title(e.name, fontsize=9)
            a.set_xlabel(f"deflection [{e.unit_label}]", fontsize=8)
            a.set_ylabel(f"load [{_force_unit(e)}]", fontsize=8)
            a.grid(alpha=0.3)
            a.legend(fontsize=7)
        for a in axs.ravel()[n:]:
            a.set_visible(False)
        fig.tight_layout()
        out.savefig(fig, "element_loads.png", "Nonlinear elements: load against deflection")


def peak_of(env: dict, label: str) -> float:
    j = env["labels"].index(label)
    return float(max(np.max(np.abs(env["max"][:, j])), np.max(np.abs(env["min"][:, j]))))


def both_directions(out, G, ss, V, env: dict, other: dict, uds, back, key: str, t_end):
    """One envelope of the gusts in both directions: ``env`` (gust velocity ``uds(H)``) and ``other`` (``back(H)``), which
    is run at the gradients that the refinement added.  Returns it and the gust velocity of the larger peak of ``key``."""
    from .runner import _num
    lab, H = env["labels"], np.asarray(env["H"])
    idx = ss.index(lab)
    have = {float(h): i for i, h in enumerate(other["H"])}
    mx, mn = [], []
    for h in H:
        i = have.get(float(h))
        if i is None:
            y = G.discrete_gust(ss, V, float(h), back(float(h)), t_end=t_end).y[:, idx]
            mx.append(y.max(0))
            mn.append(y.min(0))
        else:
            mx.append(other["max"][i])
            mn.append(other["min"][i])
    other = {"H": H, "max": np.array(mx), "min": np.array(mn), "labels": lab}
    if peak_of(other, key) > peak_of(env, key):
        env, other, uds, back = {**env, **other}, env, back, uds
    amp = [np.maximum(np.abs(e["max"]), np.abs(e["min"])) for e in (env, other)]
    both = np.maximum(*amp)
    res = {**env, "max": np.maximum(env["max"], other["max"]), "min": np.minimum(env["min"], other["min"]),
           "critical_H": {l: float(H[np.argmax(both[:, j])]) for j, l in enumerate(lab)}}
    # the time history is that of the key output in its own direction
    res["critical_H"][key] = float(H[np.argmax(amp[0][:, lab.index(key)])])
    sign = lambda f: "up" if f(float(H[0])) > 0 else "down"                                     # noqa: E731
    a, b = peak_of(env, key), peak_of(other, key)
    out.summary["gust_directions"] = {"critical": sign(uds), "output": key, "peak": _num(a), "peak_opposite": _num(b)}
    out.log(f"gusts in both directions (the elements act differently): {key} peak {a:.6g} with the gust {sign(uds)}, "
            f"{b:.6g} with the gust {sign(back)}; the envelope holds both")
    return res, uds


def diverged(exc, hint="Take a lower velocity, or a shorter t_end to see how the growth starts."):
    """The error of a run whose response grows without limit."""
    from ..errors import InputError
    at = f" (stopped at {exc.time:.4g} s)" if getattr(exc, "time", None) is not None else ""
    return InputError("The response with the nonlinear elements grows without limit" + at + ": this flight point lies above "
                      "the flutter or divergence speed.", field_name="velocity", hint=hint)
