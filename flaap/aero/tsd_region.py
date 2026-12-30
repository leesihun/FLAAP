"""Local frame of a TSD region: one lifting surface, or the coplanar panels of one cranked wing, in any attitude.

The TSD solvers know a flat half wing in the plane z = 0 that runs along +y.  A wing with dihedral, a V-tail half, a
vertical fin or a left wing is laid into that plane: x stays, y is the distance along the span from the root (plus the
root's own distance from the plane y = 0), z is the distance from the surface.  Nothing is projected: span, sweep and
chord are the true ones.  For a horizontal right wing the frame is the model frame and the numbers do not change.

``up`` is the side of positive incidence and camber (see ``Surface.jig_sign``): it is the box normal, reversed on a left
wing.  Motions and pressure jumps are both counted along the box normal, so the reversal cancels in every linear response
and only the mean flow has to know it.

At the root the local flow is mirrored (flat wall).  What the real surroundings do instead - the other half with its
dihedral, an antisymmetric image, a fuselage, a free lower edge of a fin - is linear and enters through the coupling
(:mod:`.tsd_coupling`).
"""
from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np

from ..geometry import Surface
from .tsd_planform import JOIN_TOL, join_surfaces

FLAT = 1e-9


def _span_axis(s) -> np.ndarray:
    d = np.subtract(s.tip_le, s.root_le).astype(float)
    d[0] = 0.0
    n = np.linalg.norm(d)
    if not n > 0:
        raise ValueError(f"surface '{s.name}' has no span")
    return d / n


@dataclass
class Frame:
    """Unfolded planform ``surface`` (root to tip) with its panels ``panels`` in the order of the input."""

    surface: Surface
    panels: list
    origin: np.ndarray
    axis: np.ndarray                       # unit vector root -> tip in the y-z plane
    up: np.ndarray                         # unit vector towards positive incidence
    y0: float                              # local y of the root
    identity: bool

    def local(self, points) -> np.ndarray:
        """(..., 3) points of the model in the local frame."""
        p = np.asarray(points, float)
        if self.identity:
            return p
        d = p - self.origin
        return np.stack((p[..., 0], self.y0 + d @ self.axis, d @ self.up), axis=-1)

    def incidence(self, alpha: float, beta: float = 0.0) -> float:
        """Mean incidence of the surface for the angle of attack ``alpha`` and the sideslip ``beta`` (wind from the right
        positive) of the model, in the unit given: the free stream is U (1, -beta, alpha)."""
        return float(alpha) * float(self.up[2]) - float(beta) * float(self.up[1])

    @property
    def vertical(self) -> bool:
        return abs(self.axis[1]) < 0.5

    def mirrored_in_model(self, mesh) -> bool:
        """True when the root wall of the local flow is the symmetry plane of the model."""
        return self.identity and self.y0 == 0.0 and mesh.symmetry == "symmetric" and mesh.ground_z is None

    def needs_coupling(self, symmetry) -> bool:
        """True for a wing whose root meets its other half in a model that is not symmetric: the local flow alone would
        answer every motion as if both halves moved alike."""
        return symmetry != "symmetric" and self.y0 == 0.0 and not self.vertical


def frame(surfaces) -> Frame:
    """Local frame of a surface or of adjoining coplanar panels (any order).  Raises ``ValueError``."""
    surfaces = list(surfaces)
    axis = _span_axis(surfaces[0])
    first = min(surfaces, key=lambda s: float(np.dot(s.root_le, axis)))
    origin = np.asarray(first.root_le, float)
    if abs(axis[1]) >= 0.5:
        ends = [(float(s.root_le[1]), float(s.tip_le[1])) for s in surfaces]
        for s, (r, t) in zip(surfaces, ends):
            if r * t < -FLAT * s.span ** 2:
                raise ValueError(f"surface '{s.name}' runs across the plane y = 0. Give the left and the right half as "
                                 "two surfaces, each from its root to its tip.")
            if abs(t) < abs(r):
                raise ValueError(f"surface '{s.name}' runs from its tip to its root. Swap its two ends.")
    up = float(first.jig_sign) * np.array([0.0, -axis[2], axis[1]])
    tol = JOIN_TOL * float(first.root_chord)
    for s in surfaces:
        if max(abs(np.dot(np.subtract(p, origin), up)) for p in (s.root_le, s.tip_le)) > tol or \
                np.dot(_span_axis(s), axis) <= 0:
            raise ValueError(f"surface '{s.name}' does not lie in the plane of '{surfaces[0].name}' (another dihedral, "
                             "height or direction). A TSD region is one flat wing.")
    if axis[1] > 0 and abs(axis[2]) <= FLAT:
        surf = join_surfaces(surfaces)
        return Frame(surf, surfaces, origin, axis, up, float(origin[1]) if abs(origin[1]) > FLAT * max(1., surf.span)
                     else 0.0, True)
    y0 = abs(float(origin[1]))
    y0 = y0 if y0 > FLAT * max(1.0, first.span) else 0.0

    def flat(p):
        return float(p[0]), y0 + float(np.dot(np.subtract(p, origin), axis)), 0.0
    panels = [replace(s, root_le=flat(s.root_le), tip_le=flat(s.tip_le)) for s in surfaces]
    return Frame(join_surfaces(panels), panels, origin, axis, up, y0, False)


@dataclass
class Region:
    """A frame with the boxes of a mesh: ``ids`` surface numbers from root to tip, ``mask`` their boxes."""

    ids: tuple
    mask: np.ndarray
    frame: Frame

    @property
    def surface(self):
        return self.frame.surface

    @property
    def panels(self):
        return self.frame.panels

    @property
    def kinks(self) -> list:
        return [float(p.root_le[1]) for p in self.panels[1:]]


def region(mesh, index) -> Region:
    """The TSD region made of one surface, or of the surfaces ``index`` (panels of one cranked wing)."""
    ids = tuple(int(i) for i in np.atleast_1d(index))
    axis = _span_axis(mesh.surfaces[ids[0]])
    ids = tuple(sorted(ids, key=lambda i: float(np.dot(mesh.surfaces[i].root_le, axis))))
    return Region(ids, np.isin(mesh.surface_id, ids), frame([mesh.surfaces[i] for i in ids]))


def gust_component(mesh, mask) -> float:
    """Component of the unit gust along the normal of the boxes ``mask`` (one plane)."""
    g = getattr(mesh, "gust_dir", None)
    if g is None:
        g = (0.0, 0.0, 1.0)
    else:
        from ..gust_shapes import effective_direction
        g = effective_direction(g, getattr(mesh, "symmetry", "none"))
    return float(np.dot(mesh.normal[mask][0], g))
