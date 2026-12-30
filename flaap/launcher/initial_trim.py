"""Total loads of a time response: the loads of the trimmed flight before it plus the loads of the response
(key ``initial_trim``; routes gust / discrete, maneuver and transient).

The time responses are linear perturbations about a steady flight, so their station loads are increments.  The steady
flight is a static trim of the same aircraft (its own config file, run in ``cases/initial_trim/`` with the stations and
the load methods of this case): ``L(t) = L_trim + dL(t)`` for every station, component and load method.  A linear gust
of the other sign gives ``L_trim - dL(t)``; both are in the envelope.  ``loads_total_<run>.txt`` and
``timehist_loads_total_<run>.txt``; the increment files stay as they are.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from ..errors import InputError
from .initial_trim_spec import KEY

PART = {"fsm": "net", "mam": "net", "mdm": "elastic", "aero": "aero"}


def _fail(msg: str, hint: str | None = None):
    raise InputError(msg, field_name=KEY, hint=hint)


def wanted(v: dict) -> bool:
    return str(v.get(KEY) or "none").strip().lower() not in ("none", "")


fail = _fail


class InitialTrim:
    """The trimmed flight before the response: ``loads(station, method)`` (8,) and ``nz``."""

    def __init__(self, name: str, tr, nm, stations=()):
        self.name, self.nz = name, float(tr.half["user"].get("nz", 1.0))
        self.velocity, self.density, self.mach = (float(tr.half[k]) for k in ("velocity", "density", "mach"))
        self.symmetry, self.nm = tr.half["symmetry"], nm
        self.rows = [r for r in tr.net["stations"]]
        self._stress = getattr(tr, "fe_solution", None)
        self.box_part = self._box_part(tr, nm, stations)
        self.controls = {c: float(tr.half["user"][c]) for c in tr.half["controls"] if c in tr.half["user"]}

    def stress(self):
        """``(u, info)`` of the static solution of the trimmed loads (:func:`flaap.stress.static_displacement`)."""
        if self._stress is None:
            _fail(f"{self.name}: the trim gave no element stresses.", "element_stress true needs a structure with elements")
        return self._stress

    def _box_part(self, tr, nm, stations) -> dict:
        """Per station: air load of the boxes beyond the cut less that of the grids beyond it (6 components).  The force
        summation of a static trim takes the grids, that of a time response the boxes; the sum needs one of the two."""
        from .. import nodal_loads as NL
        from ..loads import aero_load_matrix, body_load_matrix, nodal_load_matrix, zona6_body_info
        from ..loads_net import _surface_boxes, full_station, with_derived
        case, cp = tr.half["case"], np.real(np.asarray(tr.cp)).ravel()
        q, out = 0.5 * self.density * self.velocity ** 2, {}
        cb = getattr(tr, "body_cp", None)
        cp, zb = NL.exposed_pressure(case, cp), None
        if cb is not None and nm is not None:
            zb = zona6_body_info(case.extra["zona6_model"], case.modal.nodes)
        for st in stations if nm is not None else ():
            Fa = np.zeros((nm.nn, 6))
            Fa[nm.case_rows] = NL.nodal_forces(case, np.where(_surface_boxes(case.mesh, st), cp, 0.0), q,
                                               None if st.surfaces else cb)
            s6 = full_station(st)
            y = aero_load_matrix(case.mesh, s6) @ (cp * q) - nodal_load_matrix(nm.nodes, s6) @ nm.zero(Fa.reshape(-1))
            if zb is not None:
                y = y + body_load_matrix(zb, case.mesh, [s6]) @ (cb * q)
            out[st.name] = with_derived(st, y)
        return out

    def loads(self, station: str, method: str):
        """Loads of ``method``, or of the summation of forces when the trim does not have that method."""
        from ..loads_net import ALL_COMPONENTS
        for m in () if method == "aero" else (method, "fsm"):
            for r in self.rows:
                if r["station"] == station and r["method"] == m and r["part"] == PART.get(m, "net"):
                    y = np.array([float(r[c]) for c in ALL_COMPONENTS])
                    return (y + self.box_part.get(station, 0.0) if m == "fsm" else y), m
        if method == "aero":
            for r in self.rows:
                if r["station"] == station and r["method"] == "fsm" and r["part"] == "aero":
                    return np.array([float(r[c]) for c in ALL_COMPONENTS]) + self.box_part.get(station, 0.0), "aero"
        _fail(f"{self.name}: the trim gave no loads at station {station}.")


def run(out, v: dict, base, case, V: float, rho: float) -> InitialTrim | None:
    """Trim the config of ``initial_trim`` and check that it is the flight this response starts from."""
    if not wanted(v):
        return None
    from ..loads_net import nodal_mass_model
    from .runner import _stations
    from .trim_halves import _other_run
    p = Path(str(v[KEY])).expanduser()
    p = p if p.is_absolute() else Path(base) / p
    cuts = {k: v[k] for k in v if k.startswith("station") and k[7:].isdigit()}
    if not cuts:
        _fail("Total loads need at least one load station (station1).")
    force = {**cuts, "loads_output": True, "loads_method": v.get("loads_method") or "fsm", "critical_load_sets": False}
    if v.get("element_stress"):
        force["element_stress"] = True
    tr = _other_run(out, p, v, folder="initial_trim", what="trimmed flight before the response", fail=_fail,
                    drop=("trim_other_half", *(f"station{i}" for i in range(1, 100))), force=force)
    if not getattr(tr, "half", None):
        _fail(f"{p.name} did not give the trimmed state of a free-flying aircraft.")
    if not (getattr(tr, "net", None) or {}).get("stations"):
        _fail(f"{p.name}: the trim gave no net loads at the stations, because its structure has no nodal mass.",
              "a structure with a finite-element mass (a Nastran bulk deck, a CalculiX deck, a plate or a beam)")
    ini = InitialTrim(p.name, tr, nodal_mass_model(tr.half["case"])[0], _stations(v))
    for what, unit, x, y in (("speed", " m/s", V, ini.velocity), ("density", " kg/m^3", rho, ini.density),
                             ("Mach number", "", float(case.mach), ini.mach)):
        if abs(x - y) > 1e-4 * max(abs(x), abs(y)):
            _fail(f"The trim is not the flight this response starts from: {what} {x:g}{unit} here, {y:g}{unit} in "
                  f"{p.name}.", f"the same {what} in both files")
    sym = str(getattr(case.mesh, "symmetry", "none") or "none")
    if sym != ini.symmetry:
        _fail(f"The trim has symmetry {ini.symmetry} and this case {sym}: the loads at a station are not of the same "
              "model.", f"symmetry {sym} in {p.name}")
    nm = nodal_mass_model(case)[0]
    if nm is not None and ini.nm is not None:
        a, b = _mass(nm), _mass(ini.nm)
        if abs(a - b) > 1e-3 * max(a, b):
            out.log(f"  warning: initial_trim: the structure weighs {a:.6g} kg here and {b:.6g} kg in {p.name}; the sum "
                    "of the two loads is that of one aircraft only when the structures are the same")
            out.summary.setdefault("notes", []).append(f"initial_trim: structure mass {a:.6g} kg here, {b:.6g} kg in {p.name}")
    out.log(f"  trimmed flight: n_z = {ini.nz:g}" + "".join(f", {c} = {x:.4g} deg" for c, x in ini.controls.items()))
    return ini


def _mass(nm) -> float:
    z = np.zeros((nm.nn, 6))
    z[:, 2] = 1.0
    z = z.reshape(-1, 1)
    return float(np.sum(z * np.asarray(nm.mul_M(z)).reshape(z.shape)))


def write_total(out, name: str, t, by_m: dict, ini: InitialTrim, title: str, both_signs: bool = False, nz=None):
    """``loads_total_<name>.txt`` / ``timehist_loads_total_<name>.txt`` from the increments ``{method: {station: (nt, 8)}}``."""
    from ..loads_net import ALL_COMPONENTS, envelope, peaks_correlated
    from .runner import _num, write_timehist
    t = np.asarray(t, float)
    base, peaks, env, series, swapped = [], [], [], {}, []
    signs = ((1.0, "up"), (-1.0, "down")) if both_signs else ((1.0, ""),)
    if nz is not None:
        series["n_z"] = ini.nz + np.asarray(nz, float)
    summ = {}
    for m, d in by_m.items():
        for st, dY in d.items():
            L0, used = ini.loads(st, m)
            if used != m:
                swapped.append(m)
            keep = [j for j in range(len(ALL_COMPONENTS)) if np.all(np.isfinite(dY[:, j]))]
            comps = [ALL_COMPONENTS[j] for j in keep]
            base.append({"station": st, "method": m, **{c: float(L0[j]) for j, c in zip(keep, comps)}})
            tot = {s: L0[keep] + s * dY[:, keep] for s, _ in signs}
            for s, word in signs:
                peaks += peaks_correlated(t, {st: tot[s]}, comps, m, {"gust": word} if word else None)
                for i, c in enumerate(comps):
                    series[f"{st}.{c}.{m}" + (f" ({word})" if word else "")] = tot[s][:, i]
            rec = [envelope(t, {st: tot[s]}, comps, m) for s, _ in signs]
            for i, c in enumerate(comps):
                hi = max((r[i] for r in rec), key=lambda r: r["max"])
                lo = min((r[i] for r in rec), key=lambda r: r["min"])
                e = {"method": m, "station": st, "component": c, "trim": float(L0[keep[i]]), "max": hi["max"],
                     "t_max": hi["t_max"], "min": lo["min"], "t_min": lo["t_min"]}
                env.append(e)
                if m == next(iter(by_m)) and c in ("Fz", "Mb", "Mt"):
                    summ[f"{st}_{c}"] = {k: _num(e[k]) for k in ("trim", "max", "t_max", "min", "t_min")}
    if not base:
        out.log("initial_trim: the response has no station loads - loads_total not written")
        return None
    note = (f"total loads = trimmed flight ({ini.name}, n_z = {ini.nz:g}) + response"
            + ("; both signs of the gust" if both_signs else ""))
    if swapped:
        note += f"; the trim part of {', '.join(sorted(set(swapped)))} is by summation of forces"
    # the shear, bending and torsion a structure is sized with come first, the in-plane forces last
    rank = {c: i for i, c in enumerate(("Fz", "Mb", "Mt", "Mx", "My", "Mz", "Fx", "Fy"))}
    stns = list(dict.fromkeys(b["station"] for b in base))
    series = dict(sorted(series.items(), key=lambda kv: (-1, -1) if kv[0] == "n_z" else
                         (stns.index(kv[0].rsplit(".", 2)[0]), rank[kv[0].rsplit(".", 2)[1]])))
    write_timehist(out, f"loads_total_{name}", t, series, f"Total station loads, {title}",
                   {"loads": "total: trimmed flight + response", "initial_trim": ini.name, "nz_trim": ini.nz},
                   {k: "g" if k == "n_z" else "N" if ".F" in k else "N m" for k in series})
    out.data(f"loads_total_{name}", {"case": f"{title}, total loads", "V": ini.velocity, "rho": ini.density,
                                     "meta": {"note": note, "initial_trim": ini.name, "nz_trim": ini.nz},
                                     "trim": base, "peaks": peaks, "envelope": env},
             "loads", f"Total station loads, trimmed flight + response ({name})")
    out.summary.setdefault("loads_total", {})[name] = {"file": f"loads_total_{name}.txt", "note": note, "peaks": summ}
    out.log(f"loads_total_{name}.txt: {note}")
    return env
