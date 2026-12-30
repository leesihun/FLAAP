"""Uniform cantilever stick wing from section properties (``structure beam``).

Same beam element, axis and sign conventions as the Goland model (``flaap.models.goland``; ``structure goland``
is this model with the Goland numbers): straight beam from the root along +y (or along the swept elastic axis for
``sweep_deg``), Euler-Bernoulli bending + St-Venant torsion, consistent mass with the chordwise offset of the
centre of gravity.  The aero planform is the rectangle of ``chord`` x ``span`` whose leading edge is x = 0; the
elastic axis and the c.g. are given as fractions of the chord behind the leading edge.

Pitch inertia is given about the **elastic axis** (the Goland 8.64 kg m convention); the beam element takes it
about the c.g.: ``I_cg = I_ea - m d^2`` with ``d = x_cg - x_ea``.
"""
from __future__ import annotations

import numpy as np

from ..geometry import Surface
from ..structures.beam import BeamProperties, build_beam_model
from ..structures.modal import FEModel, ModalModel


def beam_properties(chord: float, EI: float, GJ: float, mass: float, inertia_ea: float, ea: float,
                    cg: float | None = None) -> BeamProperties:
    """``BeamProperties`` from the user-facing numbers (``ea`` / ``cg`` fractions of the chord from the leading
    edge, ``cg`` defaults to ``ea``; ``inertia_ea`` the pitch inertia per length about the elastic axis)."""
    x_ea = float(ea) * chord
    x_cg = x_ea if cg is None else float(cg) * chord
    I_cg = float(inertia_ea) - float(mass) * (x_cg - x_ea) ** 2
    if not I_cg > 0.0:
        raise ValueError("the pitch inertia about the elastic axis is not larger than mass x offset^2 "
                         f"({inertia_ea:g} <= {mass * (x_cg - x_ea) ** 2:g} kg m)")
    return BeamProperties(EI=float(EI), GJ=float(GJ), m=float(mass), I_cg=I_cg, x_ea=x_ea, x_cg=x_cg)


def beam_fe(span: float, chord: float, EI: float, GJ: float, mass: float, inertia_ea: float, ea: float,
            cg: float | None = None, nelem: int = 20, sweep_deg: float = 0.0) -> FEModel:
    y = np.linspace(0.0, float(span), int(nelem) + 1)
    return build_beam_model(y, beam_properties(chord, EI, GJ, mass, inertia_ea, ea, cg), name="beam wing",
                            sweep_deg=sweep_deg)


def beam_surface(span: float, chord: float, nchord: int = 6, nspan: int = 12, sweep_deg: float = 0.0,
                 spacing: str = "linear") -> Surface:
    """Rectangular planform; ``sweep_deg`` (positive aft) shears it like ``goland_surface`` (streamwise chord kept,
    semispan ``span cos(sweep)``)."""
    if float(sweep_deg) == 0.0:
        return Surface("beam", (0.0, 0.0, 0.0), chord, (0.0, span, 0.0), chord, nchord=nchord, nspan=nspan,
                       chord_spacing=spacing)
    lam = np.radians(float(sweep_deg))
    return Surface("beam", (0.0, 0.0, 0.0), chord, (span * np.sin(lam), span * np.cos(lam), 0.0), chord,
                   nchord=nchord, nspan=nspan, chord_spacing=spacing)


def beam_modal(nmodes: int, span: float, chord: float, EI: float, GJ: float, mass: float, inertia_ea: float,
               ea: float, cg: float | None = None, nelem: int = 20, damping: float = 0.0,
               sweep_deg: float = 0.0) -> ModalModel:
    return beam_fe(span, chord, EI, GJ, mass, inertia_ea, ea, cg, nelem, sweep_deg).modes(nmodes, damping=damping)
