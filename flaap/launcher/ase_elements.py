"""Hinge springs and nonlinear elements (rows ``nonlinearN``) in the closed-loop responses of ``model ase``.

``hinge_dof`` makes the rotation of a control an elastic coordinate.  When that control is also actuated, the actuator
turns it through the hinge spring: the spring then stands for the stiffness of the actuator and its linkage, and a
nonlinear element on it (free play, friction, ...) lies between the actuator output and the surface.

Three models are made of the same plant: ``linear`` (every element at its stiffness outside the gap; flutter speeds,
margins and the linear comparison), the marched one with the elements, and ``gap`` (every element at the stiffness inside
its gap; tells whether small motions grow).
"""
from __future__ import annotations

import numpy as np

SURFACE = "_surface"                        # <control>_surface: rotation of a control that is an elastic coordinate
FLUTTER_NOTE = "flutter speeds are those of the linear model with every nonlinear element at its outer stiffness"


def hinge_index(case) -> dict:
    """``{control: column}`` of the controls that are elastic coordinates (``hinge_dof``)."""
    names = list(case.names)
    return {h["name"]: names.index(f"{h['name']} hinge") for h in case.extra.get("hinge", [])}


def hinge_springs(case, act) -> dict:
    """``{control: (b, K, C)}`` of the actuated controls among them (:class:`flaap.ase.ASEModel`)."""
    K, C = np.asarray(case.K, float), np.asarray(case.C(), float)
    out = {}
    for c, i in hinge_index(case).items():
        if c in act:
            b = np.zeros(len(case.names))
            b[i] = 1.0
            out[c] = (b, K[i, i], C[i, i])
    return out


def surface_group(case):
    """Outputs ``<control>_surface`` [rad], or None without ``hinge_dof``."""
    from ..timedomain import OutputGroup
    idx = hinge_index(case)
    if not idx:
        return None
    rows = np.zeros((len(idx), len(case.names)))
    rows[np.arange(len(idx)), list(idx.values())] = 1.0
    return OutputGroup([c + SURFACE for c in idx], stiffness=rows, elastic=False)


def models(P: dict, sensors, rho: float):
    """``(linear ASEModel, LoopElements or None)`` of a plant ``P``."""
    from ..ase import ASEModel
    nl, hinges, effs = P.get("nl"), P.get("hinges") or {}, P.get("effectors")
    if nl is None:
        return ASEModel(P["sysm"], P["acts"], sensors, rho, hinges=hinges, effectors=effs), None
    le = LoopElements(nl, hinges)
    make = lambda w: ASEModel(nl.linear(P["sysm"], w), P["acts"], sensors, rho, hinges=le.springs(w),   # noqa: E731
                              effectors=effs)
    le.marched = ASEModel(P["sysm"], P["acts"], sensors, rho, hinges=hinges, elements=nl.elements, steady=nl.steady,
                         effectors=effs)
    le.gap = make("gap")
    return make("outer"), le


class LoopElements:
    """The elements of a closed-loop run: ``marched`` and ``gap`` models, histories and report."""

    def __init__(self, nl, hinges: dict):
        from ..ase import hinge_of
        self.nl, self.hinges = nl, hinges
        self.at = {e.name: hinge_of(e, hinges) for e in nl.elements}          # element -> its actuated hinge or None

    def springs(self, which: str) -> dict:
        """The hinges with the outer / gap stiffness of the element that sits on each."""
        K = {self.at[e.name]: e.K_ref if which == "outer" else e.K_gap for e in self.nl.elements if self.at[e.name]}
        return {c: (b, K.get(c, k), d) for c, (b, k, d) in self.hinges.items()}

    @property
    def signs(self) -> tuple:
        """Directions of a load to run: both when the elements answer them differently."""
        return (1.0, -1.0) if self.nl.one_sided() else (1.0,)

    @staticmethod
    def coordinates(ase) -> list:
        return [f"eta:{n}" for n in ase.struct_names]

    def series(self, ase, r: dict, lin: dict) -> dict:
        """``element:*`` histories of the marched run ``r`` next to the linear run ``lin`` (whose outputs contain
        :meth:`coordinates`)."""
        col = lambda l: lin["y"][:, lin["outputs"].index(l)]                                # noqa: E731
        eta = np.stack([col(l) for l in self.coordinates(ase)], axis=1)
        return self.nl.series(r["deflection"], r["force"], eta, lin["t"], {n: col(c) for n, c in self.at.items() if c})

    def report(self, out, ase, V: float, ctl, t, ser: dict, events: int, t_quiet: float, figure=True):
        """Summary keys of the elements for one response (``ser``: :meth:`series`)."""
        from . import response as R
        from ..notices import warn
        A = self.gap.closed_loop(V, ctl, gust=False, extra_outputs=[])
        g = R.root_stability(A.A, A.states)
        for w in self.nl.report(out, self.marched.system.K, t, ser, events, t_quiet, g["max_real_root"]):
            out.log("  warning: " + w)
            warn(w)
        self.nl.gap_root(out, g["max_real_root"], g["mode"])
        s = out.summary
        s["element_flutter_note"] = FLUTTER_NOTE
        if s.get("max_real_root_note"):
            s["max_real_root_note"] += "; for the model with every nonlinear element at its outer stiffness"
        from .response_elements import ASSUMPTION
        s["assumptions"] = [ASSUMPTION] + [a for a in s.get("assumptions", []) if a != ASSUMPTION]
        if figure:
            self.nl.figure(out, ser)
