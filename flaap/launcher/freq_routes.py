"""Route ``transient``, mode ``frequency``: steady harmonic response to nodal forces, control-surface rotations and
prescribed structural motion (physics in :mod:`flaap.freqresp`, keys in :mod:`flaap.launcher.freq_spec`).

Writes ``freqresp.txt`` (kind ``freqresp``: ``table freqresp`` with ``f_hz`` and ``<output>.abs`` /
``<output>.phase_deg`` for every output), ``curves_freqresp_amplitude.txt`` / ``curves_freqresp_phase.txt`` (the
physical outputs, for the generic curve viewer), ``figures/freqresp.png`` and the summary keys of ``results.txt``
(excitation rows, frequency lines, k range, peaks).  The amplitude of every output is per the excitation as given:
N / N m per N or per rad, m or rad per N, ...; phase in degrees 0 .. 360 for the time dependence exp(i w t), a positive
phase = the output leads the reference by that angle (the reference is the zero phase of the rows: ``phase=`` and the
delay ``t0``).
"""
from __future__ import annotations

import numpy as np

from .. import freqresp as FR
from ..transient import MOTION_DOFS, direction_vector, find_node, read_load_table
from .builder import _path, build_case, density
from .freq_spec import frequency_lines
from .runner import (_attach_stations, _num, _plt, _stations, gaf_table, jlist, plot_modes, write_aero_mesh,
                     write_curves, write_modes)
from .transient_spec import load_specs

NOTE_PHASE = ("phase = arg(amplitude) in degrees, 0 .. 360, for the time dependence exp(i w t): the output leads the "
              "zero-phase reference of the rows (phase=, delay t0 -> -w t0) by that angle")


def _amplitude_table(row, v, base, cache):
    """(n, 2) table (f [Hz], factor) of a ``shape=table`` row, else None."""
    if row["shape"] != "table":
        return None
    if "points" in row:
        return np.asarray(row["points"], float).reshape(-1, 2)
    col = row["col"]
    if col not in cache:
        cache[col] = read_load_table(_path(v, "load_file", base), col)
    return cache[col]


def table_value(tb, f):
    """Piecewise-linear table value at ``f`` (Hz), the end values held outside.  A repeated abscissa is a jump; at the
    jump frequency itself the value is the mean of the values on both sides (what the MSC Nastran HA146D listing shows
    at 5.0 Hz for TABLED1 ``5. 1. 5. 0.``: half of the amplitude)."""
    f = np.asarray(f, float)
    y = np.interp(f, tb[:, 0], tb[:, 1])
    x = tb[:, 0]
    for xv in np.unique(x[1:][np.diff(x) == 0.0]):
        y = np.where(f == xv, float(np.mean(tb[x == xv, 1])), y)
    return y


def row_amplitude(row, tb, f):
    """Complex amplitude of an excitation row at the frequencies ``f`` [Hz]: ``amp T(f) exp(i phase) exp(-i w t0)``."""
    a = row["amp"] * (table_value(tb, f) if tb is not None else np.ones(np.size(f)))
    ph = np.radians(row.get("phase", 0.0)) - 2 * np.pi * np.asarray(f, float) * row.get("t0", 0.0)
    return a * np.exp(1j * ph)


def _pad(rows, ns):
    rows = np.atleast_2d(rows)
    return rows[:, :ns] if rows.shape[1] >= ns else np.hstack([rows, np.zeros((rows.shape[0], ns - rows.shape[1]))])


def _units(label: str) -> str:
    from .signal_units import signal_unit
    head = label.partition(":")[0]
    if head == "force":
        return "N or N m"
    if head == "eta":
        return ""
    if label.startswith("reaction"):
        return "N m" if label.rsplit(".", 1)[-1] in ("mx", "my", "mz") else "N"
    return signal_unit(label) or ""


def route_frequency(out, v: dict, base):
    vac = bool(v.get("in_vacuo", False))
    f = frequency_lines(v)
    rows = load_specs(v)
    ctl_names = list(dict.fromkeys(r["control"] for r in rows if "control" in r))
    case = build_case(v, base, need_aero=not vac, with_controls=bool(ctl_names))
    if ctl_names:
        miss = [c for c in ctl_names if c not in case.controls]
        if miss:
            from ..errors import InputError
            raise InputError(f"control {', '.join(map(repr, miss))} is not defined; controls: "
                             f"{', '.join(case.controls) or 'none'}", field_name="load1",
                             hint="a controlN name of the config or an AESURF name of the aero_deck")
    write_modes(out, case)
    tab = None
    if not vac:
        write_aero_mesh(out, case)
        tab = gaf_table(out, case)
    out.stage("Frequency response")
    ns = case.M.shape[0]
    modal = case.modal
    shapes = np.asarray(modal.shapes, float)
    if shapes.shape[2] < ns:
        shapes = np.concatenate([shapes, np.zeros(shapes.shape[:2] + (ns - shapes.shape[2],))], axis=2)
    shapes = shapes[:, :, :ns]
    nodes = np.asarray(modal.nodes, float)
    nid = getattr(modal, "node_ids", None)
    nid = None if nid is None else np.asarray(nid, int)
    V = 0.0 if vac else float(v["velocity"])
    rho = 0.0 if vac else density(v)
    g = float(v.get("structural_damping_g") or 0.0)
    interp = str(v.get("gaf_interp", "cubic")).lower()
    omega = 2.0 * np.pi * f
    nw = f.size

    # ---- excitation: forces -> P, control rotations -> delta, prescribed motion -> (B, X)
    cache: dict = {}
    P = np.zeros((nw, ns), complex)
    delta = np.zeros((nw, len(ctl_names)), complex)
    Brows, Xrows, Elabels, desc = [], [], [], []
    node_loads, motion_nodes = [], []                           # forces on the structure at its nodes (station loads)
    used = set()
    for r in rows:
        tb = _amplitude_table(r, v, base, cache)
        a = row_amplitude(r, tb, f)
        name = r["name"] if r["name"] not in used else r["key"]
        used.add(name)
        if "control" in r:
            c = ctl_names.index(r["control"])
            delta[:, c] += np.radians(1.0) * a                  # amp [deg] -> rad
            desc.append(f"{name}: control {r['control']} rotation, amplitude {r['amp']:g} deg"
                        + (f" x table" if tb is not None else "") + f", phase {r.get('phase', 0.0):g} deg, delay {r['t0']:g} s")
        elif "motion" in r:
            j = find_node(nodes, nid, r.get("node"), r.get("at"))
            Brows.append(shapes[j, MOTION_DOFS.index(r["motion"]), :])
            Xrows.append(a)
            motion_nodes.append((j, np.eye(6)[MOTION_DOFS.index(r["motion"])]))
            lab = f"n{int(nid[j]) if nid is not None else j + 1}.{r['motion']}"
            Elabels.append(lab)
            unit = "rad" if r["motion"].startswith("r") else "m"
            desc.append(f"{name}: prescribed motion of node {lab}, amplitude {r['amp']:g} {unit}"
                        + (" x table" if tb is not None else "") + f", phase {r.get('phase', 0.0):g} deg, delay {r['t0']:g} s")
        else:
            j = find_node(nodes, nid, r.get("node"), r.get("at"))
            pat = direction_vector(r.get("dof"), r.get("dir"), r.get("mdir"))
            P += np.outer(a, shapes[j].T @ pat)
            node_loads.append((j, np.asarray(pat, float), a))
            lab = f"n{int(nid[j]) if nid is not None else j + 1}"
            desc.append(f"{name}: force / moment at node {lab[1:]}, pattern [{', '.join(f'{x:g}' for x in pat)}], "
                        f"amplitude {r['amp']:g} N" + (" x table" if tb is not None else "")
                        + f", phase {r.get('phase', 0.0):g} deg, delay {r['t0']:g} s")
    for d in desc:
        out.log("  " + d)
    B = np.array(Brows) if Brows else None
    X = np.array(Xrows).T if Xrows else None
    if B is not None and not np.any(np.abs(B) > 0):
        from ..errors import InputError
        raise InputError("the prescribed motion is not carried by any retained mode (its mode-shape row is zero): "
                         "keep more modes (nmodes) or choose a DOF that the modes move", field_name="load1")
    Mc = cols = None
    if ctl_names:
        from .ase_routes import control_inertia
        Mc = control_inertia(case, ctl_names, v, out.log)
        n0 = case.modes.nm - len(case.controls)
        cols = np.array([n0 + case.controls.index(c) for c in ctl_names], int)

    # ---- outputs: station loads / constraint forces / node motion
    sink = FR.RowSink(ns, len(ctl_names or ()))
    st = _stations(v)
    fsm_group = None
    if st:
        if vac or tab is None or getattr(tab, "cp", None) is None:
            out.log("station loads: skipped (no aerodynamic pressures in this run)")
        else:
            method, made = _attach_stations(out, case, sink, tab, st, "both")
            fsm_group = made[0] if method in ("fsm", "both") else None
    groups = [(grp, "force") for grp in sink.groups]
    rx = v.get("reaction_dofs")
    if rx not in (None, "", []):
        from .. import gust_shapes as GS
        from ..errors import InputError
        try:
            grp = GS.reaction_output_group(case, ns, GS.reaction_pairs(rx))
        except ValueError as e:
            raise InputError(str(e), field_name="reaction_dofs") from None
        groups.append((grp, "force"))
        out.log(f"reaction_dofs: {', '.join(grp.labels)} (K u (1 + i g) + M u'' at the constrained DOF of the "
                "Nastran FE deck, deck basic axes, N / N m; the applied load at that DOF and the viscous damper "
                "force are not included)")
    rn = v.get("response_nodes")
    rd = v.get("response_dofs", ["uz"])
    rd = [str(x).lower() for x in (rd if isinstance(rd, list) else [rd])]
    respond: dict[int, list] = {}                     # node index -> DOF: response_nodes, then the loaded nodes
    for x in ([] if rn in (None, "", []) else rn if isinstance(rn, list) else [rn]):
        respond.setdefault(find_node(nodes, nid, int(x)), list(rd))
    for j, p, _ in node_loads:                        # where a force acts (as in the time-domain modes)
        own = [MOTION_DOFS[i] for i in np.flatnonzero(np.abs(p) > 1e-12)]
        respond[j] = list(dict.fromkeys(respond.get(j, []) + own + rd))
    for j, dofs in respond.items():
        from ..timedomain import OutputGroup
        labs = [f"disp:n{int(nid[j]) if nid is not None else j + 1}.{d}" for d in dofs]
        groups.append((OutputGroup(labs, stiffness=_pad(np.array([shapes[j, MOTION_DOFS.index(d), :] for d in dofs]), ns)),
                       "disp"))

    # ---- solve
    res = FR.solve(case.M, case.K, case.C(), omega, table=tab, V=V, rho=rho, g=g, interp=interp, P=P,
                   delta=delta if ctl_names else None, ctrl_cols=cols, M_ctrl=Mc, B=B, X=X)
    kmax = res.info["kmax"]
    if res.singular.any():
        bad = ", ".join(f"{x:g}" for x in f[res.singular][:6])
        out.log(f"  warning: no solution at {int(res.singular.sum())} frequency line(s) ({bad} Hz): the system is "
                "singular there (rigid-body modes at 0 Hz have no static response to a net load); the rows are NaN")
        out.summary["singular_frequencies_hz"] = jlist(f[res.singular], 6)
    if res.k_clamped.any():
        out.log(f"  warning: {int(res.k_clamped.sum())} line(s) above the last tabulated reduced frequency k = "
                f"{kmax:g} (from {f[res.k_clamped][0]:g} Hz): Q(k) is held at its last value there "
                "(k_list / kmax cover it)")
        out.summary["k_clamped_from_hz"] = _num(float(f[res.k_clamped][0]))
    if f[0] == 0.0 and not res.singular[0]:
        hz0 = np.sqrt(np.clip(np.linalg.eigvals(np.linalg.solve(case.M, case.K)).real, 0.0, None)) / (2 * np.pi)
        if (hz0 < 1e-3 * max(hz0.max(), 1e-12)).any():
            out.log("  warning: the 0 Hz line of a free-flying model (rigid-body modes) is not a static solution: the "
                    "rigid-body coordinates are set by the aerodynamics extrapolated to k -> 0 and the line is "
                    "ill-conditioned; leave it out of any comparison (start at a small frequency)")
            out.summary["zero_hz_note"] = ("0 Hz line of a model with rigid-body modes: ill-posed (depends on Q(k -> 0)); "
                                           "not a static solution")

    # ---- results
    cols_out: dict = {}
    series: dict = {}
    for i, n in enumerate(case.names[:ns]):
        series[f"eta:{n}"] = res.eta[:, i]
    if res.lam is not None:                                    # the force that drives a prescribed motion: -lam
        node_loads += [(j, p, -res.lam[:, e]) for e, (j, p) in enumerate(motion_nodes)]
    for grp, kind in groups:
        y = FR.group_response(grp, res, V=V, rho=rho, g=g, interp=interp,
                              bref=0.0 if tab is None else float(tab.bref), mach=0.0 if tab is None else float(tab.mach),
                              ctrl_cols=cols, kind=kind)
        if node_loads and grp is fsm_group:                     # summation of forces: also those applied at nodes
            from ..loads import nodal_load_matrix
            Tn = np.vstack([nodal_load_matrix(nodes, s_) for s_ in st])
            for j, p, a in node_loads:
                y = y + np.outer(a, Tn[:, 6 * j:6 * j + 6] @ p)
        for r_, lab in enumerate(grp.labels):
            series[lab] = y[:, r_]
            if kind == "disp":
                series[lab.replace("disp:", "acc:", 1)] = -(omega ** 2) * y[:, r_]
    if res.lam is not None:
        for e, lab in enumerate(Elabels):
            series[f"force:{lab}"] = -res.lam[:, e]
    phys = [k for k in series if not k.startswith("eta:")]
    for k, z in series.items():
        cols_out[f"{k}.abs"] = np.abs(z)
        cols_out[f"{k}.phase_deg"] = FR.phase_deg(z)
    units = {k: _units(k) for k in series}
    units = {k: u for k, u in units.items() if u}
    units["f_hz"] = "Hz"
    hz = np.sqrt(np.clip(np.linalg.eigvals(np.linalg.solve(case.M, case.K)).real, 0.0, None)) / (2 * np.pi)
    meta = {"velocity": V, "density": rho, "dynamic_pressure": 0.5 * rho * V * V, "mach": float(case.mach),
            "structural_damping_g": g, "gaf_interp": interp, "in_vacuo": vac,
            "tabulated_k": jlist(np.asarray(tab.k, float), 6) if tab is not None else [],
            "excitation": desc, "phase": NOTE_PHASE,
            "amplitude": "per the excitation as given: control rows in deg, motion rows in m or rad, forces in N / N m"}
    out.data("freqresp", {"f": jlist(f, 8), "series_names": list(series), "abs": {k: jlist(np.abs(z), 7) for k, z in series.items()},
                          "phase_deg": {k: jlist(FR.phase_deg(z), 6) for k, z in series.items()},
                          "meta": meta, "units": units}, "freqresp", f"Frequency response, V = {V:g} m/s")
    s = out.summary
    s.update({"velocity": V, "density": _num(rho), "dynamic_pressure": _num(0.5 * rho * V * V),
              "frequencies": [_num(float(f[0])), _num(float(f[-1])), int(f.size)],
              "structural_damping_g": _num(g), "gaf_interp": interp,
              "excitation": desc, "natural_frequencies_hz": jlist(np.sort(hz), 5),
              "phase_note": NOTE_PHASE})
    if tab is not None:
        s["reduced_frequency_range"] = [_num(float(res.k.min())), _num(float(res.k.max()))]
        s["tabulated_k"] = jlist(np.asarray(tab.k, float), 6)
    pk = {}
    for k in phys:
        a = np.abs(series[k])
        if np.isfinite(a).any():
            i = int(np.nanargmax(a))
            pk[k] = (_num(float(a[i])), _num(float(f[i])))
    s["peak"] = {k: v[0] for k, v in pk.items()}                  # the layout of the other transient modes (Studio tiles)
    s["peak_frequency_hz"] = {k: v[1] for k, v in pk.items()}
    s["outputs"] = list(series)
    out.log("peak amplitude of the outputs: " + "; ".join(f"{k} {d[0]:.5g} at {d[1]:g} Hz" for k, d in pk.items()))
    lim = (phys or [k for k in series if k.startswith("eta:")])[:12]      # control only: the modal coordinates
    if lim:
        write_curves(out, "freqresp_amplitude", f, {k: np.abs(series[k]) for k in lim},
                     "Frequency response: amplitude", "f [Hz]", "amplitude", logy=True)
        write_curves(out, "freqresp_phase", f, {k: FR.phase_deg(series[k]) for k in lim},
                     "Frequency response: phase", "f [Hz]", "phase [deg]")
    if v.get("plots", True):
        _figure(out, f, series, res)
        plot_modes(out, case)


def _figure(out, f, series, res):
    plt = _plt()
    phys = [k for k in series if not k.startswith(("eta:", "acc:"))]
    groups = []
    for title, sel in (("constraint forces", [k for k in phys if k.startswith("reaction")]),
                       ("station loads", [k for k in phys if not k.startswith(("reaction", "force", "disp"))]),
                       ("node displacement", [k for k in phys if k.startswith("disp:")]),
                       ("force on the prescribed DOF", [k for k in phys if k.startswith("force:")])):
        if sel:
            groups.append((title, sel[:6]))
    if not groups:
        groups = [("modal coordinates", [k for k in series if k.startswith("eta:")][:6])]
    n = len(groups)
    fig, axs = plt.subplots(2, n, sharex=True, figsize=(4.4 * n + 0.6, 5.6), squeeze=False)
    for c, (title, sel) in enumerate(groups):
        for k in sel:
            axs[0, c].plot(f, np.abs(series[k]), lw=1.4, label=k)
            axs[1, c].plot(f, FR.phase_deg(series[k]), lw=1.4)
        axs[0, c].set_title(title, fontsize=9)
        axs[0, c].set_yscale("log")
        axs[0, c].legend(fontsize=7)
        axs[0, c].set_ylabel("amplitude", fontsize=8)
        axs[1, c].set_ylabel("phase [deg]", fontsize=8)
        axs[1, c].set_xlabel("f [Hz]")
        for a in (axs[0, c], axs[1, c]):
            a.grid(alpha=0.3)
    fig.suptitle("Frequency response: amplitude and phase")
    out.savefig(fig, "freqresp.png", "Frequency response: amplitude and phase")
