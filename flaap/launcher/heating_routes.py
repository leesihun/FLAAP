"""Route of ``model aero``, ``mode heating``: aerodynamic heating of the lifting surfaces and bodies of a config in
supersonic and hypersonic flow (:mod:`flaap.aero.heating`), written to ``heating.txt``.

A lifting surface is taken strip by strip: both sides, their slope against the free stream from incidence, jig shape,
control deflections and section thickness, inline panels (the leading edge of one on the trailing edge of the next) as one
running length.  A body is followed along its surface streamlines.  Parts do not see each other: no shock of a body or
wing on another part, no gap or junction heating.
"""
from __future__ import annotations

import math
import re

import numpy as np

from ..aero import heating as H
from ..errors import InputError

COLUMNS = ("q", "h_c", "Taw", "Tw", "p", "Te", "ue", "Re_s", "Re_theta")


def stream_of(v) -> tuple[H.Stream, str]:
    """Free stream of the config and where it comes from."""
    M = float(v["mach"])
    if v.get("freestream_pressure") is not None and v.get("freestream_temperature") is not None:
        return H.Stream(M, float(v["freestream_pressure"]), float(v["freestream_temperature"])), "given pressure and temperature"
    from ..atmosphere import isa, name
    alt, dT = float(v.get("altitude", 0.0)), float(v.get("isa_delta_temp") or 0.0)
    a = isa(alt, dT)
    return H.Stream(M, a.pressure, a.temperature), f"{name()}, altitude {alt:g} m" + (f", {dT:+g} K" if dT else "")


def _transition(v):
    kind = str(v.get("heating_flow", "turbulent")).lower()
    return {"laminar": None, "turbulent": 0}.get(kind, float(v.get("transition_reynolds", 5e5)))


# ---------------------------------------------------------------- lifting surfaces
class _Strip:
    """One streamwise strip of boxes: chord line, box borders and the slope of its two sides."""

    def __init__(self, mesh, idx, jig, dw, thick):
        c = mesh.corners[idx]                                    # inboard LE, outboard LE, outboard TE, inboard TE
        self.idx = idx
        self.sid = int(mesh.surface_id[idx[0]])
        self.le, self.te = (c[0, 0], c[0, 1]), (c[-1, 3], c[-1, 2])
        lem, tem = 0.5 * (c[0, 0] + c[0, 1]), 0.5 * (c[-1, 2] + c[-1, 3])
        self.origin, self.chord = lem, float(tem[0] - lem[0])
        edge = np.r_[0.5 * (c[:, 0, 0] + c[:, 1, 0]), tem[0]]
        self.xi = (edge - lem[0]) / self.chord                   # box borders
        e = c[0, 1] - c[0, 0]
        self.tan_sweep = float(e[0] / max(math.hypot(e[1], e[2]), 1e-12))
        self.normal = mesh.normal[idx[0]]
        self.at = (mesh.colloc[idx, 0] - lem[0]) / self.chord
        self.jig, self.dw, self.thick = jig[idx], dw[idx], thick

    def slope(self, xi, side, alpha):
        """Angle of the side ``side`` (+1: along the box normal) to the free stream, positive facing it [rad]."""
        xi = np.asarray(xi, float)
        box = np.clip(np.searchsorted(self.xi, xi, side="right") - 1, 0, len(self.jig) - 1)
        w = np.interp(xi, self.at, self.jig) + self.dw[box] - alpha * self.normal[2]
        out = side * w
        if self.thick is not None:
            h = 1e-4 * np.clip(xi / 1e-3, 1e-3, 1.0)
            a, b = np.maximum(xi - h, 0.0), np.minimum(xi + h, 1.0)
            out = out + np.arctan(0.5 * (self.thick(b) - self.thick(a)) / (b - a))
        return out


def _strips(case, v, base):
    """Strips of the lifting surfaces (body plates left out), with the names of the plates."""
    from .builder import _is_body_plate, section_pairs
    mesh = case.mesh
    secs = section_pairs(mesh, v, base)
    jig = getattr(mesh, "jig_slope", None)
    jig = np.zeros(mesh.n) if jig is None else -np.asarray(jig, float)
    dw = np.zeros(mesh.n)
    given = _deflections(v)
    for i, nm in enumerate(case.controls):
        if given.get(nm):
            col = case.modes.hx_c[:, len(case.names) + i if case.modes.hx_c.shape[1] > len(case.controls) else i]
            dw += np.arctan(col * math.tan(math.radians(given[nm])))
    unknown = [n for n in given if n not in case.controls]
    if unknown:
        raise InputError(f"There is no control surface {unknown[0]!r} "
                         f"(controls: {', '.join(case.controls) or 'none'}).", field_name="deflections")
    out, plates = [], []
    for _, idx in mesh.strips():
        s = int(mesh.surface_id[idx[0]])
        if _is_body_plate(mesh.surfaces[s]):
            if mesh.surfaces[s].name not in plates:
                plates.append(mesh.surfaces[s].name)
            continue
        pair, thick = secs[s], None
        st = _Strip(mesh, idx, jig, dw, None)
        if pair is not None:
            eta = _eta(mesh, s, idx)
            t0, t1 = (f if f is not None else (lambda x: np.zeros(np.shape(x))) for f in pair)
            thick = lambda x, t0=t0, t1=t1, e=eta: (1 - e) * t0(x) + e * t1(x)      # noqa: E731
        st.thick = thick
        out.append(st)
    return out, plates


def _eta(mesh, s, idx):
    """Span fraction of a strip on its surface."""
    c = mesh.corners[mesh.surface_id == s]
    a, m = c[0, 0], 0.5 * (mesh.corners[idx[0], 0] + mesh.corners[idx[0], 1])
    r = lambda p: np.hypot(p[..., 1] - a[1], p[..., 2] - a[2])                      # noqa: E731
    return float(np.clip(r(m) / max(float(r(c[:, 1]).max()), 1e-12), 0.0, 1.0))


def _deflections(v) -> dict:
    d = v.get("deflections")
    if isinstance(d, dict):
        return {str(k): float(x) for k, x in d.items()}
    d = list(d) if isinstance(d, (list, tuple)) else []
    return {str(n): float(x) for n, x in zip(d[::2], d[1::2])}


def _chains(strips):
    """Strips joined in the stream: the leading edge of one lies on the trailing edge of the one before."""
    before = {}
    for j, b in enumerate(strips):
        for i, a in enumerate(strips):
            if i != j and i not in before.values():
                tol = 2e-3 * max(a.chord, b.chord)
                if max(np.linalg.norm(a.te[k] - b.le[k]) for k in (0, 1)) < tol:
                    before[j] = i
                    break
    after = {i: j for j, i in before.items()}
    out = []
    for i in range(len(strips)):
        if i in before:
            continue
        ch = [i]
        while ch[-1] in after:
            ch.append(after[ch[-1]])
        out.append([strips[k] for k in ch])
    return out


def nose_radius(thick):
    """Nose radius / chord of a section thickness function, None for a sharp edge: t = 2 sqrt(2 r x) near the nose."""
    if thick is None:
        return None
    r = [float(np.squeeze(thick(x))) ** 2 / (8 * x) for x in (1e-5, 0.002, 0.01)]
    if r[2] <= 0 or r[1] < 0.6 * r[2]:                          # t ~ x (wedge): r falls with x
        return None
    return r[0] if 0.7 * r[1] < r[0] < 1.4 * r[1] else r[1]


def _side_name(normal, side) -> str:
    z, y = side * normal[2], side * normal[1]
    if abs(normal[2]) >= 0.5:
        return "upper" if z > 0 else "lower"
    return "right" if y > 0 else "left"


def _surfaces(case, v, base, st, wall, emissivity, trans, alpha, log):
    mesh = case.mesh
    strips, plates = _strips(case, v, base)
    names = [s.name for s in mesh.surfaces]
    per: dict = {}
    remarks = {"blunt": set(), "swept": set(), "vortex": set()}
    for chain in _chains(strips):
        x0 = chain[0].origin[0]
        total = float(chain[-1].origin[0] + chain[-1].chord - x0)
        start = np.array([(s.origin[0] - x0) / total for s in chain])
        size = np.array([s.chord / total for s in chain])
        mids = [0.5 * (s.xi[1:] + s.xi[:-1]) for s in chain]
        xi = np.concatenate([a + b * m for a, b, m in zip(start, size, mids)])
        for side in (1, -1):
            def slope(x, side=side):
                x = np.asarray(x, float)
                k = np.clip(np.searchsorted(start, x + 1e-12, side="right") - 1, 0, len(chain) - 1)
                r = np.empty(x.shape)
                for i, s in enumerate(chain):
                    on = k == i
                    if np.any(on):
                        # the sides follow the first strip: a panel drawn the other way round has its normal reversed
                        sg = side if float(s.normal @ chain[0].normal) >= 0 else -side
                        r[on] = s.slope(np.clip((x[on] - start[i]) / size[i], 0.0, 1.0), sg, alpha)
                return r
            r, shock = H.strip_heating(st, total, xi, slope, chain[0].tan_sweep, wall, emissivity, trans)
            if shock:
                remarks[shock].add(names[chain[0].sid])
            lam = chain[0].tan_sweep
            if lam > 1.0 and st.mach < 2.0 * math.hypot(1.0, lam) and np.degrees(np.mean(r["angle"])) < -3.0:
                remarks["vortex"].add(names[chain[0].sid])
            k = 0
            for s, m in zip(chain, mids):
                sg = side if float(s.normal @ chain[0].normal) >= 0 else -side
                n = len(m)
                c = mesh.corners[s.idx].mean(1)
                if s.thick is not None:
                    c = c + sg * s.normal * (0.5 * s.chord * np.asarray(s.thick(m), float))[:, None]
                rec = per.setdefault((s.sid, _side_name(s.normal, sg)), [])
                rec.append((s.idx, m, c, {q: np.asarray(a)[k:k + n] for q, a in r.items()}, mesh.area[s.idx]))
                k += n
    parts = []
    for (sid, side), rec in per.items():
        parts.append({"name": names[sid], "side": side, "kind": "surface",
                      "box": np.concatenate([a[0] for a in rec]), "xi": np.concatenate([a[1] for a in rec]),
                      "xyz": np.concatenate([a[2] for a in rec]), "area": np.concatenate([a[4] for a in rec]),
                      "data": {q: np.concatenate([a[3][q] for a in rec]) for q in rec[0][3]},
                      "shape": (len(rec), len(rec[0][1]))})
    if plates:
        log(f"  {', '.join(plates)}: body plate, no heating (give the body as bodyN)")
    return parts, strips, {k: ", ".join(sorted(n)) for k, n in remarks.items() if n}


def _edges(strips, mesh, v, st, wall, emissivity):
    """Heating of the attachment line of the leading edges with a radius."""
    from .heating_spec import radii
    names = [s.name for s in mesh.surfaces]
    given = {}
    if v.get("leading_edge_radius") is not None:
        try:
            given = radii(v["leading_edge_radius"], names)
        except (TypeError, ValueError) as exc:
            raise InputError(f"Leading-edge radius: {exc}.", field_name="leading_edge_radius") from None
    ends = {id(b) for ch in _chains(strips) for b in ch[1:]}      # inline panels have no leading edge of their own
    rows = []
    for s in strips:
        if id(s) in ends:
            continue
        cs = 1.0 / math.sqrt(1.0 + s.tan_sweep ** 2)
        R = given.get(names[s.sid])
        if R is None:
            r = nose_radius(s.thick)
            R = None if r is None else r * s.chord / cs            # across the edge the section is shorter by cos(sweep)
        if R is None:
            continue
        rows.append(_point(st, names[s.sid], s.origin, R, math.atan(s.tan_sweep), True, wall, emissivity))
    return rows


def _point(st, name, xyz, R, sweep, cylinder, wall, emissivity) -> dict:
    solve = lambda Tw: dict(zip(("q", "h_c", "Taw"), H.stagnation_point(st, R, Tw, sweep, cylinder)))   # noqa: E731
    Taw = solve(300.0)["Taw"]
    Tw = float(H.radiation_wall(solve, np.array(Taw), emissivity)) if wall is None else float(wall)
    r = solve(Tw)
    return {"part": name, "at": "leading edge" if cylinder else "nose", "x": xyz[0], "y": xyz[1], "z": xyz[2], "radius": R,
            "sweep_deg": math.degrees(sweep), "q": float(r["q"]), "h_c": float(r["h_c"]), "Taw": float(Taw), "Tw": Tw}


# ---------------------------------------------------------------- bodies
def body_shape(v, k, base, n_axial=121, n_phi=72):
    """:class:`flaap.aero.heating.BodySurface` of the config row ``k`` (bodyN), with True for a section that is not its own
    mirror image."""
    from ..aero.zona6 import body_of_revolution
    from . import words_spec
    from .builder import body_section_table
    p = v[k] if isinstance(v[k], list) else [v[k]]
    name = str(p[0])
    xn, yn, zn, L, R = (float(x) for x in p[1:6])
    sec = v.get(f"body_sections{k[4:]}")
    if sec is None:
        shape = str(p[6]).lower() if len(p) > 6 else "ellipsoid"
        s = body_of_revolution(name, (xn, yn, zn), L, R, n_axial, 12, False, shape).sections[0]
        return H.body_surface(name, s["xs"], s["yc"], s["zc"], s["ry"], s["rz"], n_phi), False
    try:
        kind, T = body_section_table(sec, base)
    except ValueError as exc:
        raise InputError(f"{words_spec.label('body_sections' + k[4:])}: {exc}", field_name=f"body_sections{k[4:]}") from None
    x = xn + T[:, 0]
    if kind in ("profile", "circle"):
        r = T[:, 1]
        if kind == "profile" and L > T[-1, 0]:                     # constant beyond the last row, as the panels
            x, r = np.r_[x, xn + L], np.r_[r, r[-1]]
        return H.body_surface(name, x, 0 * x + yn, 0 * x + zn, r, r, n_phi), False
    if kind == "ellipse":
        return H.body_surface(name, x, yn + T[:, 1], zn + T[:, 2], T[:, 3], T[:, 4], n_phi), False
    n = (T.shape[1] - 1) // 2
    ph = 2 * np.pi * np.arange(n_phi) / n_phi
    ring = np.empty((len(T), n_phi, 2))
    uneven = False
    for i, row in enumerate(T):
        y, z = row[1:1 + n], row[1 + n:]
        size = max(np.ptp(y), np.ptp(z), 1e-12)
        if y.min() > -1e-6 * size and y.max() > 0:                  # half section, bottom to top: mirror it
            y, z = np.r_[y, -y[::-1]], np.r_[z, z[::-1]]
        c = (0.5 * (y.max() + y.min()), 0.5 * (z.max() + z.min()))
        if size <= 1e-9 or np.ptp(y) < 1e-9 * size:
            ring[i] = np.column_stack([np.full(n_phi, yn + c[0]), np.full(n_phi, zn + c[1])])
            continue
        a = np.mod(np.arctan2(y - c[0], -(z - c[1])), 2 * np.pi)
        o = np.argsort(a)
        a, rr = a[o], np.hypot(y - c[0], z - c[1])[o]
        r = np.interp(ph, a, rr, period=2 * np.pi)
        ring[i] = np.column_stack([yn + c[0] + r * np.sin(ph), zn + c[1] - r * np.cos(ph)])
        uneven |= bool(np.max(np.abs(r - np.interp(-ph, a, rr, period=2 * np.pi))) > 0.02 * size)
    return H.body_surface(name, x, None, None, None, None, n_phi, ring=ring), uneven


def _bodies(v, base, st, wall, emissivity, trans, alpha, log):
    parts, points, notes = [], [], []
    keys = sorted((k for k in v if re.match(r"body\d+$", k)), key=lambda k: int(k[4:]))
    for k in keys:
        b, uneven = body_shape(v, k, base)
        if uneven:
            notes.append(f"{b.name}: the sections are not symmetric about their own middle plane; the heating of the side "
                         "towards +y is given")
        r = H.body_heating(st, b, alpha, wall, emissivity, trans)
        na, nc = r.shape
        X = r.xyz.reshape(na, nc, 3)
        parts.append({"name": b.name, "side": "body", "kind": "body", "box": np.arange(na * nc),
                      "xi": (r.xyz[:, 0] - b.P[0, 0, 0]) / max(float(np.ptp(b.P[..., 0])), 1e-12), "xyz": r.xyz,
                      "area": 2 * _grid_area(X), "data": r.data, "shape": r.shape})
        notes += [f"{b.name}: {t}" for t in r.notes]
        if b.nose_radius > 0:
            points.append(_point(st, b.name, b.P[0].mean(0), b.nose_radius, 0.0, False, wall, emissivity))
        log(f"  body {b.name}: {'round' if b.nose_radius > 0 else 'pointed'} nose"
            + (f", radius {b.nose_radius:.4g} m" if b.nose_radius > 0 else f", half angle {math.degrees(b.nose_angle):.4g} deg")
            + f", {na} stations x {nc} angles")
    return parts, points, notes


def _grid_area(X):
    """Area that belongs to each point of a grid (stations, angles, 3): a quarter of each panel around it."""
    d1, d2 = X[1:, 1:] - X[:-1, :-1], X[:-1, 1:] - X[1:, :-1]
    a = 0.5 * np.linalg.norm(np.cross(d1, d2), axis=-1) / 4
    out = np.zeros(X.shape[:2])
    for i in (slice(None, -1), slice(1, None)):
        for j in (slice(None, -1), slice(1, None)):
            out[i, j] += a
    return out.ravel()


# ---------------------------------------------------------------- route
def route_heating(out, v, base):
    from .builder import build_case
    from .runner import write_aero_mesh
    st, air = stream_of(v)
    wall = None if str(v.get("heating_wall", "given")).lower() == "radiation" else float(v.get("wall_temperature", 300.0))
    em, trans, alpha = float(v.get("emissivity", 0.8)), _transition(v), math.radians(float(v.get("alpha", 0.0)))
    has_wing = any(re.match(r"surface\d+$", k) for k in v) or v.get("structure") is not None
    parts, points, notes, case = [], [], [], None
    if has_wing:
        # flat boxes of the lifting surfaces only; the bodies are taken from their rows
        w = {k: x for k, x in v.items() if not re.match(r"body(_sections)?\d+$", k)}
        w.pop("thickness_section", None)
        w = {k: x for k, x in w.items() if not re.match(r"thickness_section\d+$", k)}
        case = build_case(dict(w, aero_method="dlm"), base, with_controls=True, need_modes=False, log=out.log)
        write_aero_mesh(out, case)
    out.stage("Aerodynamic heating")
    out.log(f"  free stream ({air}): M {st.mach:g}, p {st.p:.5g} Pa, T {st.T:.5g} K, V {st.V:.5g} m/s, q {st.q:.5g} Pa, "
            f"Re {st.reynolds:.4g} /m, total temperature {st.T0:.5g} K")
    remarks = {}
    if case is not None:
        parts, strips, remarks = _surfaces(case, v, base, st, wall, em, trans, alpha, out.log)
        points = _edges(strips, case.mesh, v, st, wall, em)
    bp, bq, bn = _bodies(v, base, st, wall, em, trans, alpha, out.log)
    parts, points, notes = parts + bp, points + bq, notes + bn
    if not parts:
        raise InputError("There is no lifting surface or body to heat.", field_name="surface1")
    if "blunt" in remarks:
        notes.append(f"{remarks['blunt']}: the shock is detached from the leading edge; pressures "
                     "there are modified Newtonian values")
    if "swept" in remarks:
        notes.append(f"{remarks['swept']}: the shock is detached in the plane normal to the swept leading edge; "
                     "pressures there are those of the streamwise section at the full Mach number")
    if "vortex" in remarks:
        notes.append(f"{remarks['vortex']}: vortices can form on the lee side of so much sweep; they are not in the "
                     "method, and where they come back to the surface the heating can be well above the value given")
    if st.T0 > 2000:
        notes.append(f"the total temperature is {st.T0:.0f} K: real air dissociates or absorbs heat in vibration, perfect "
                     "gas gives temperatures that are too high")
    if len({p["name"] for p in parts}) > 1:
        notes.append("each part is taken alone: no shock of one part on another, no junction or gap heating")
    _write(out, v, st, air, parts, points, notes, wall, em, trans)
    return case


def _write(out, v, st, air, parts, points, notes, wall, em, trans):
    num = lambda x: float(f"{float(x):.6g}")                        # noqa: E731
    rows, table = [], []
    for i, p in enumerate(parts):
        d = p["data"]
        n = len(p["xi"])
        k = int(np.argmax(d["q"]))
        table.append({"part": p["name"], "side": p["side"], "kind": p["kind"], "first": len(rows), "count": n,
                      "rows": int(p["shape"][0]), "columns": int(p["shape"][1]),
                      "q_max": num(d["q"][k]), "x_max": num(p["xyz"][k, 0]), "y_max": num(p["xyz"][k, 1]),
                      "z_max": num(p["xyz"][k, 2]), "Tw_max": num(np.max(d["Tw"])),
                      "heat_rate": num(np.sum(d["q"] * p["area"])), "area": num(np.sum(p["area"]))})
        for j in range(n):
            rows.append({"part": i, "box": int(p["box"][j]), "xi": num(p["xi"][j]),
                         **{c: num(a) for c, a in zip(("x", "y", "z"), p["xyz"][j])},
                         **{c: num(d[c][j]) for c in COLUMNS}, "turbulent": int(d["turbulent"][j])})
    data = {"mach": st.mach, "alpha": float(v.get("alpha", 0.0)), "air": air, "pressure": num(st.p),
            "temperature": num(st.T), "velocity": num(st.V), "dynamic_pressure": num(st.q), "reynolds_per_m": num(st.reynolds),
            "total_temperature": num(st.T0), "flow": str(v.get("heating_flow", "turbulent")).lower(),
            "transition_reynolds": trans if trans else None, "wall": "radiation" if wall is None else "given",
            "wall_temperature": wall, "emissivity": em if wall is None else None,
            "units": {"q": "W/m^2", "h_c": "W/(m^2 K)", "Taw": "K", "Tw": "K", "p": "Pa", "Te": "K", "ue": "m/s",
                      "x": "m", "y": "m", "z": "m", "heat_rate": "W", "area": "m^2", "radius": "m"},
            "axes_note": "q heat flux into the wall, h_c film coefficient: q = h_c (Taw - Tw); Taw recovery temperature, Tw wall "
                         "temperature; p, Te, ue pressure, temperature and speed at the edge of the boundary layer; Re_s, "
                         "Re_theta Reynolds numbers of running length and momentum thickness; surfaces: box = row of "
                         "aero_mesh.txt, xi chord fraction of the box centre; bodies: rows from nose to tail, columns from "
                         "the bottom (windward for a positive incidence) to the top, xi fraction of the length; heat_rate "
                         "of a body counts both halves",
            "notes": notes, "parts": table, "stagnation": [{k: num(x) if not isinstance(x, str) else x
                                                             for k, x in r.items()} for r in points],
            "points": rows}
    data = {k: x for k, x in data.items() if x is not None and x != []}
    out.data("heating", data, "heating", "Aerodynamic heating")
    top = max(table, key=lambda r: r["q_max"])
    hot = max(points, key=lambda r: r["q"]) if points else None
    out.summary["heating"] = {
        "file": "heating.txt", "flow": data["flow"], "wall": data["wall"], "total_temperature": num(st.T0),
        "velocity": num(st.V), "dynamic_pressure": num(st.q), "reynolds_per_m": num(st.reynolds),
        "q_max": top["q_max"], "q_max_part": f"{top['part']} {top['side']}".replace(" body", ""),
        "q_max_at": [top["x_max"], top["y_max"], top["z_max"]], "Tw_max": max(r["Tw_max"] for r in table),
        "heat_rate": num(sum(r["heat_rate"] for r in table)),
        **({"q_stagnation": num(hot["q"]), "q_stagnation_part": f"{hot['part']} {hot['at']}", "Tw_stagnation": num(hot["Tw"])}
           if hot else {}), "notes": notes}
    for r in table:
        out.log(f"  {r['part']} {r['side']}: largest heat flux {r['q_max']:.4g} W/m^2 at x {r['x_max']:.4g} y {r['y_max']:.4g}, "
                f"wall up to {r['Tw_max']:.4g} K, heat taken up {r['heat_rate']:.4g} W")
    for r in ([hot] if hot else []):
        out.log(f"  hottest edge or nose: {r['part']} {r['at']}, radius {r['radius']:.4g} m: {r['q']:.4g} W/m^2, "
                f"wall {r['Tw']:.4g} K")
    for t in notes:
        out.log(f"  NOTICE: {t}")
    if v.get("plots", True):
        _figures(out, parts, points, wall)


def _figures(out, parts, points, wall):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    quantity = (("Tw", "wall temperature [K]", 1.0),) if wall is None else ()
    for key, words, scale in (("q", "heat flux [kW/m²]", 1e-3), *quantity):
        n = len(parts)
        cols = min(n, 2)
        fig, axes = plt.subplots(-(-n // cols), cols, figsize=(5.4 * cols, 3.4 * -(-n // cols)), squeeze=False)
        for a in axes.ravel()[n:]:
            a.set_visible(False)
        for a, p in zip(axes.ravel(), parts):
            n1, n2 = p["shape"]
            val = np.asarray(p["data"][key], float)[:n1 * n2].reshape(n1, n2) * scale
            xi = p["xi"][:n1 * n2].reshape(n1, n2)
            if p["kind"] == "body":
                for j, t in ((0, "bottom"), (n2 // 2, "side"), (n2 - 1, "top")):
                    a.plot(xi[:, j], val[:, j], lw=1.8, label=t)
                a.set_xlabel("x / length")
            else:
                y = np.hypot(p["xyz"][:, 1], p["xyz"][:, 2]).reshape(n1, n2)[:, 0]
                for i in dict.fromkeys((0, n1 // 2, n1 - 1)):
                    a.plot(xi[i], val[i], lw=1.8, label=f"span {y[i]:.3g} m")
                a.set_xlabel("x / chord")
            a.set_ylabel(words)
            a.set_ylim(0, 1.15 * float(np.max(val[np.isfinite(val)])) or 1.0)
            a.set_title(f"{p['name']}" + ("" if p["kind"] == "body" else f", {p['side']} side"), fontsize=10)
            a.grid(alpha=0.25)
            a.legend(fontsize=8, frameon=False)
        fig.tight_layout()
        out.savefig(fig, "heating" if key == "q" else "heating_wall", "Heat flux" if key == "q" else "Wall temperature")
        plt.close(fig)
