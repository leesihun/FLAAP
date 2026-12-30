"""Force along the flight path in the static trim: ``m g n_x = thrust - drag``.

The equation belongs to the rigid-body motion ``surge``.  The boxes carry no force along the flow, so its aerodynamic
side is a drag coefficient of the trim state ``x``:

    CD(x) = CD0 + sum_v CD_v v + CD_p(x)

``CD0`` and ``CD_v`` are the field ``drag=`` of the ``aero_derivativeN`` rows (``CD0`` with the base pressure ``base_cp`` of the
``body_flowN`` rows), ``CD_p`` (key ``trim_drag``) is the quadratic
pressure drag or induced drag of the trimmed box pressures.  The trim is linear, so the quadratic part is linearised
about the last solution and the trim is solved again until the state stays (Newton).  Thrust is an ``applied_forceN``: its
line of action gives its lift and pitching moment.  Angles are small: the thrust acts along its direction on the airframe,
the drag along x.  The drag is a total; it has no moment about the reference point and is not spread over the structure."""
from __future__ import annotations

import copy

import numpy as np

from .. import trim_objective as O
from ..notices import warn
from ..trim import TrimError
from .measured_spec import ZERO, specs

SURGE = "surge"
START = np.radians(3.0)        # incidence about which the quadratic drag is first linearised
STEPS, TOL = 40, 1e-9
# rigid displacement -> trim variable of the same incidence
_SAME = {"pitch": "alpha", "yaw": "beta"}


class PathForce:
    """The x-force equation of one trim: replaces the ``surge`` row of the aerodynamics by the drag."""

    def __init__(self, out, v, case, sa, q, cp0, J, jf, S, c_ref, span):
        self.out, self.q, self.S, self.nv = out, q, S, sa.nv
        self.i = sa.index(SURGE)
        self.sa, self.J = copy.copy(sa), J
        self.kind = str(v.get("trim_drag") or "none").lower()
        flows = (case.extra.get("zona6") or {}).get("flows")
        self.half = case.mesh.symmetry != "none"
        self.g, self.c0, self.area = np.zeros(sa.nv), 0.0, S
        self._given(v, case, c_ref, span)
        if flows is not None and self.area:
            from ..aero.inlet_flow import base_drag_area
            self.c0 += base_drag_area(case.extra["zona6"]["bodies"], flows) / self.area
        self.x = None
        if self.kind == "none":
            return
        if cp0 is None or not S:
            raise ValueError(f"trim_drag {self.kind}: this aerodynamic method gives no box pressures")
        note = O.induced_drag_note(case) if self.kind == "induced" else None
        if note:
            raise ValueError(f"trim_drag induced: {note}")
        if O.has_bodies(v):
            warn(f"trim_drag {self.kind}: the drag of the wings and tails only, without the bodies; give the drag of the "
                 "bodies as drag= in an aero_derivativeN row")
        self.quad = O.drag_value(case, cp0, None if J is None else J["cp"], f"{self.kind}_drag", jf)
        self.x = np.zeros(sa.nv)
        for n in ("alpha", "pitch"):
            if n in sa.names:
                self.x[sa.index(n)] = START
                break

    def _given(self, v, case, c_ref, span):
        rows = [s for s in specs(v) if s["drag"] is not None]
        if not rows:
            return
        from .measured import reference
        self.area, c, b, _ = reference(case, v)
        scale = {"pitch_rate": c / c_ref, "roll_rate": b / span, "yaw_rate": b / span}
        names, lost = self.sa.names, []
        for s in rows:
            var = s["variable"]
            if var == ZERO:
                self.c0 += s["drag"]
                continue
            hit = [n for n in names if n == var or _SAME.get(n) == var]
            if not hit:
                lost.append(var)
            for n in hit:
                self.g[names.index(n)] += s["drag"] * scale.get(var, 1.0)
        if lost:
            self.out.log(f"  drag= not used, no such variable in this trim: {', '.join(lost)}")

    def coefficient(self, x) -> float:
        """CD of the trim state ``x`` on the area ``area``."""
        cd = self.c0 + float(self.g @ x[:self.nv])
        return cd if self.x is None else cd + self.quad(x[:self.nv])[0] / self.area

    def _operators(self):
        """``(Q0, w0)`` with the drag linearised about ``self.x`` in the surge row."""
        Q, const = self.sa.Q0.copy(), self.area * self.c0
        Q[self.i] = self.area * self.g
        if self.x is not None:
            d, grad = self.quad(self.x)
            Q[self.i] += grad
            const += d - float(grad @ self.x)
        J = self.J
        if J is None:
            if const == 0.0:
                return Q, None
            J = {"Q": np.zeros(self.sa.ns), "cp": None if self.sa.cp0 is None else np.zeros(self.sa.cp0.shape[0]),
                 "loads": {k: 0.0 for k in self.sa.load_rows}}
        J = dict(J, Q=np.array(J["Q"], float))
        J["Q"][self.i] = const
        return Q, J

    def trim(self, *a, **kw):
        """:meth:`flaap.trim.StaticAeroelastic.trim` with the drag of its own solution in the surge equation."""
        err = np.inf
        for _ in range(STEPS):
            self.sa.Q0, w0 = self._operators()
            tr = self.sa.trim(*a, w0=w0, **kw)
            if self.x is None:
                return tr
            x = np.asarray(tr.xi, float)[:self.nv]
            err, self.x = float(np.abs(x - self.x).max()) / max(float(np.abs(x).max()), 1e-12), x
            if err < TOL:
                return tr
        raise TrimError(f"the trim with trim_drag {self.kind} did not settle in {STEPS} steps (last relative change "
                        f"{err:.1e}); there may be no flight state in which thrust and drag balance")

    def report(self, tr, acc) -> tuple:
        """``(log lines, results)`` of the solved trim."""
        cd = self.coefficient(np.asarray(tr.xi, float))
        drag = self.q * self.area * cd
        parts = [f"{self.c0:.6g} at zero incidence"] if self.c0 else []
        lin = float(self.g @ np.asarray(tr.xi, float)[:self.nv])
        parts += [f"{lin:.6g} from the given derivatives"] if self.g.any() else []
        if self.x is not None:
            parts.append(f"{cd - self.c0 - lin:.6g} {self.kind} drag of the trimmed pressures")
        lines = [f"  {'drag':>14s} = {drag: .6g} N      CD = {cd:.6g} (area {self.area:.6g} m^2)"
                 + (": " + " + ".join(parts) if parts else "")]
        return lines, {"CD_trim": cd, "drag_N": drag, "drag_area": self.area, "nx": 0.0 - float(acc.get(SURGE, 0.0)) / 9.80665,
                       "drag_basis": ("half model" if self.half else "whole aircraft")}
