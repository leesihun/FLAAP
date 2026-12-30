"""Lifting-surface geometry and aerodynamic box (panel) meshes.

Conventions (used throughout FLAAP-Python)
-----------------------------------------
* aerodynamic axes: ``x`` downstream, ``y`` to the right (span), ``z`` up
* SI units
* every lifting surface is a CAERO1-like trapezoid split into
  ``nchord x nspan`` boxes; each box carries

  - a doublet (bound vortex) line at 1/4 box chord,
  - a collocation (downwash) point at 3/4 box chord, mid-span,
  - a pressure / force point at the middle of the doublet line,
  - a normal ``n = (0, -sin(gamma), cos(gamma))`` (gamma = dihedral).

* the symmetry plane is ``y = 0`` (only the right half is modelled when
  ``symmetry`` is ``'symmetric'`` or ``'antisymmetric'``).

Jig shape (incidence, twist, camber)
------------------------------------
The boxes stay on the planar trapezoid (thin lifting-surface theory); the jig
shape enters only through the boundary condition, as the local slope
``AeroMesh.jig_slope`` [rad] of every box (leading edge displaced along the
box normal ``n = x x (root -> tip)``)::

    jig_slope = jig_sign * (radians(incidence + twist(eta)) - dz_c/dx(xi, eta))

The angles of the config are "leading edge up" for every surface within 60 deg
of horizontal: ``jig_sign = -1`` for such a surface drawn root -> tip towards
-y (left wing, left V-tail half; its normal points down), else +1.  Steeper
surfaces (fins) keep +1, so their angle is a toe along ``n``.

* ``incidence`` [deg]: rotation of the whole surface about its own span axis
  (the line in the plane of the surface normal to x), so on a dihedral surface
  it is a rotation about the dihedral line, not about the body y axis;
* ``twist(eta)`` [deg]: piecewise-linear table (eta, deg), streamwise
  sections; with ``twist_axis = 'normal'`` the table gives the twist of the
  sections normal to the swept twist axis (the line at chord fraction
  ``twist_axis_chord``, sweep Lambda_a) and the streamwise twist is
  ``theta_streamwise = theta_normal cos(Lambda_a)``;
* ``dz_c/dx(xi, eta)``: slope of the mean line, interpolated linearly in eta
  between the root and tip mean lines (``flat``, NACA 4-digit or a file).

Evaluated at the collocation point (3/4 box chord, box mid-span).  A rotation
about the surface's own span axis gives the full slope on any dihedral, so the
normalwash is ``w/U = -jig_slope`` (no cos(gamma) factor, see
:func:`flaap.aero.gaf.jig_normalwash`).  On a fin built root-bottom
(normal ``-y``) a positive slope moves the leading edge to the left (-y),
i.e. it acts like positive sideslip on that fin ("toe" positive = LE along
the box normal).

The Fortran routine ``aero_paneling_VLM.f90`` used a span-along-``X`` /
chord-along-``Y`` legacy frame with the trailing edge at ``Y = 0``.  Use
:func:`surface_from_legacy` to convert ``LEE_input.txt`` geometry; it
produces exactly the same box corners (``X1..X4``/``Y1..Y4``), 1/4-chord
pressure points (``CP``) and 3/4-chord vortex points (``lvpx``) as the
original, but expressed in the aerodynamic frame.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

import numpy as np


#: an explicit division list may miss 0 and 1 by this much (pre-processors print 1 as .9999999); the end
#: values are then set to exactly 0 and 1
SPACING_END_TOL = 1e-6


def _spacing(n: int, kind: str | Sequence[float] = "linear") -> np.ndarray:
    """Return ``n+1`` division fractions in [0, 1].  An explicit list must hold ``n + 1`` increasing values
    whose first and last lie within :data:`SPACING_END_TOL` of 0 and 1 (snapped to 0 and 1)."""
    if not isinstance(kind, str):
        s = np.array(kind, dtype=float).ravel()
        if s.size != n + 1:
            raise ValueError(f"explicit spacing must have n + 1 = {n + 1} division values (got {s.size})")
        if abs(s[0]) > SPACING_END_TOL or abs(s[-1] - 1.0) > SPACING_END_TOL:
            raise ValueError(f"explicit spacing must run from 0 to 1 (within {SPACING_END_TOL:g}); got first "
                             f"{s[0]:.10g}, last {s[-1]:.10g}")
        s[0], s[-1] = 0.0, 1.0
        if np.any(np.diff(s) <= 0.0):
            raise ValueError("explicit spacing values must increase (a zero or negative box width at division "
                             f"{int(np.nonzero(np.diff(s) <= 0.0)[0][0]) + 1})")
        return s
    i = np.arange(n + 1) / n
    if kind == "linear":
        return i
    if kind == "cosine":
        return 0.5 * (1 - np.cos(np.pi * i))
    if kind == "sine":          # clustered at the outboard / trailing end
        return np.sin(0.5 * np.pi * i)
    raise ValueError(f"unknown spacing '{kind}'")


@dataclass
class ControlSurface:
    """Trailing-edge control surface on a lifting surface.

    ``hinge`` is the hinge-line chord fraction (0 = LE, 1 = TE), ``eta`` the
    spanwise fraction range covered.  Boxes whose centre lies aft of the
    hinge line inside the span range belong to the surface.

    Several ``ControlSurface`` entries with the same ``name`` (on different
    lifting surfaces) form one control input, like a Nastran/ZAERO AESLINK:
    the rotation of each part is ``gain`` x the control deflection (TE down
    positive).  ``antisymmetric`` flips the sign on a surface lying at
    ``y < 0`` (ailerons on a full model: right TE down, left TE up).
    "TE down" holds whichever way a near-horizontal surface is drawn (root ->
    tip towards +y or -y, see ``Surface.jig_sign``); on a fin positive moves
    the TE against the box normal.
    """

    name: str
    hinge: float = 0.75
    eta: tuple[float, float] = (0.0, 1.0)
    antisymmetric: bool = False
    gain: float = 1.0


@dataclass
class Surface:
    """Trapezoidal lifting surface (Nastran CAERO1 analogue)."""

    name: str
    root_le: Sequence[float]
    root_chord: float
    tip_le: Sequence[float]
    tip_chord: float
    nchord: int = 8
    nspan: int = 10
    chord_spacing: str | Sequence[float] = "linear"
    span_spacing: str | Sequence[float] = "linear"
    control_surfaces: list[ControlSurface] = field(default_factory=list)
    # jig shape (all optional; the defaults give a flat surface, see the module docstring)
    incidence: float = 0.0                          # [deg] about the surface span axis, positive LE up
    twist: Sequence[tuple[float, float]] | None = None   # ((eta, deg), ...) piecewise linear, washout < 0
    camber: tuple[str, str] | None = None           # (root, tip) mean line: flat | nacaMPXX | nacaMP | file
    twist_axis: str = "streamwise"                  # 'streamwise' | 'normal' (sections normal to the axis)
    twist_axis_chord: float = 0.25                  # chord fraction of the twist axis

    @property
    def span(self) -> float:
        r = np.asarray(self.root_le, float)
        t = np.asarray(self.tip_le, float)
        return float(np.hypot(t[1] - r[1], t[2] - r[2]))

    @property
    def area(self) -> float:
        return 0.5 * (self.root_chord + self.tip_chord) * self.span

    def corner_grid(self) -> np.ndarray:
        """(nspan+1, nchord+1, 3) array of lattice corner points."""
        r = np.asarray(self.root_le, float)
        t = np.asarray(self.tip_le, float)
        eta = _spacing(self.nspan, self.span_spacing)
        xi = _spacing(self.nchord, self.chord_spacing)
        le = r[None, :] + eta[:, None] * (t - r)[None, :]
        ch = self.root_chord + eta * (self.tip_chord - self.root_chord)
        pts = np.repeat(le[:, None, :], self.nchord + 1, axis=1).copy()
        pts[:, :, 0] += ch[:, None] * xi[None, :]
        return pts

    # ------------------------------------------------------------ jig shape
    def line_sweep(self, frac: float) -> float:
        """Sweep angle [rad] of the line at chord fraction ``frac`` (root -> tip), measured in the plane of
        the surface (span length in the y-z plane); positive aft."""
        r = np.asarray(self.root_le, float)
        t = np.asarray(self.tip_le, float)
        dx = (t[0] + frac * self.tip_chord) - (r[0] + frac * self.root_chord)
        ds = float(np.hypot(t[1] - r[1], t[2] - r[2]))
        return float(np.arctan2(dx, ds)) if ds > 0 else 0.0

    @property
    def has_jig(self) -> bool:
        """True when incidence, twist or camber differ from a flat surface."""
        return bool(self.incidence) or self._twist_table() is not None or self._camber_pair() is not None

    def _twist_table(self):
        if self.twist is None:
            return None
        tab = np.asarray(self.twist, float).reshape(-1, 2)
        if not np.any(tab[:, 1]):
            return None
        return tab[np.argsort(tab[:, 0], kind="stable")]

    def _camber_pair(self):
        if self.camber is None:
            return None
        r, t = (self.camber, self.camber) if isinstance(self.camber, str) else tuple(self.camber)
        fr, ft = mean_line(r), mean_line(t)
        return None if (fr is None and ft is None) else (fr, ft)

    def twist_deg(self, eta) -> np.ndarray:
        """Streamwise twist [deg] at the span fractions ``eta`` (incidence not included).  With
        ``twist_axis = 'normal'`` the table is the twist normal to the swept axis and the result is
        ``theta_normal cos(Lambda_axis)``."""
        eta = np.asarray(eta, float)
        tab = self._twist_table()
        if tab is None:
            return np.zeros_like(eta)
        th = np.interp(eta, tab[:, 0], tab[:, 1])
        if str(self.twist_axis).lower().startswith("normal"):
            th = th * np.cos(self.line_sweep(self.twist_axis_chord))
        return th

    def camber_slope(self, xi, eta) -> np.ndarray:
        """Mean-line slope dz_c/dx at chord fraction ``xi`` and span fraction ``eta`` (root and tip mean
        lines interpolated linearly in eta)."""
        xi, eta = np.broadcast_arrays(np.asarray(xi, float), np.asarray(eta, float))
        pair = self._camber_pair()
        if pair is None:
            return np.zeros_like(xi)
        sr = pair[0](xi) if pair[0] is not None else np.zeros_like(xi)
        st = pair[1](xi) if pair[1] is not None else np.zeros_like(xi)
        return (1.0 - eta) * sr + eta * st

    @property
    def jig_sign(self) -> float:
        """Sign that turns the user's "LE up" angles into a rotation along the box normal
        ``n = x x (root -> tip)`` (the convention of ``AeroMesh.jig_slope``): -1 for a surface within 60 deg of
        horizontal whose normal points down (a left wing or V-tail half drawn root -> tip towards -y), else +1.
        Steeper surfaces (fins) keep +1: positive toe moves the LE along ``n`` (to -y for a fin drawn
        root-bottom -> tip-top)."""
        r = np.asarray(self.root_le, float)
        t = np.asarray(self.tip_le, float)
        ds = float(np.hypot(t[1] - r[1], t[2] - r[2]))
        return -1.0 if ds > 0 and (t[1] - r[1]) / ds < -0.5 else 1.0

    def jig_slope(self, xi, eta) -> np.ndarray:
        """Local jig slope [rad], positive nose-up (LE up; for a fin LE along the normal, see ``jig_sign``):
        incidence + twist(eta) - dz_c/dx(xi, eta)."""
        xi, eta = np.broadcast_arrays(np.asarray(xi, float), np.asarray(eta, float))
        return np.radians(float(self.incidence) + self.twist_deg(eta)) - self.camber_slope(xi, eta)


@dataclass
class AeroMesh:
    """Flat arrays describing ``N`` aerodynamic boxes.

    ``corners[:, 0..3]`` = inboard-LE, outboard-LE, outboard-TE, inboard-TE.
    """

    corners: np.ndarray              # (N,4,3)
    surface_id: np.ndarray           # (N,)
    strip_id: np.ndarray             # (N,)  global strip index
    chord_index: np.ndarray          # (N,)  0 = leading box
    surfaces: list[Surface]
    symmetry: str = "none"           # 'none' | 'symmetric' | 'antisymmetric'
    control: dict[str, np.ndarray] = field(default_factory=dict)  # name -> (N,) hinge x or nan
    control_gain: dict[str, np.ndarray] = field(default_factory=dict)  # name -> (N,) gain (0 off)
    control_cos_sweep: dict[str, np.ndarray] = field(default_factory=dict)  # name -> (N,) cos(hinge sweep)
    jig_slope: np.ndarray | None = None  # (N,) jig slope [rad] at the collocation point, LE along the normal
    ground_z: float | None = None    # ground plane z = ground_z (method of images); None: free air

    # ---------------------------------------------------------------- derived
    def __post_init__(self):
        for name, xh in self.control.items():
            on = np.isfinite(xh)
            self.control_gain.setdefault(name, on.astype(float))
            self.control_cos_sweep.setdefault(name, on.astype(float))
        c = self.corners
        self.n = c.shape[0]
        self.jig_slope = (np.zeros(self.n) if self.jig_slope is None
                          else np.asarray(self.jig_slope, float).reshape(self.n))
        self.A = c[:, 0] + 0.25 * (c[:, 3] - c[:, 0])         # doublet line start
        self.B = c[:, 1] + 0.25 * (c[:, 2] - c[:, 1])         # doublet line end
        p34_in = c[:, 0] + 0.75 * (c[:, 3] - c[:, 0])
        p34_out = c[:, 1] + 0.75 * (c[:, 2] - c[:, 1])
        self.colloc = 0.5 * (p34_in + p34_out)                 # 3/4 chord
        self.force_point = 0.5 * (self.A + self.B)             # 1/4 chord
        self.center = c.mean(axis=1)
        dy = self.B[:, 1] - self.A[:, 1]
        dz = self.B[:, 2] - self.A[:, 2]
        self.gamma = np.arctan2(dz, dy)                        # dihedral
        self.e = 0.5 * np.hypot(dy, dz)                        # semi-width
        self.tan_sweep = (self.B[:, 0] - self.A[:, 0]) / (2 * self.e)
        self.chord = 0.5 * ((c[:, 3, 0] - c[:, 0, 0]) + (c[:, 2, 0] - c[:, 1, 0]))
        self.normal = np.stack([np.zeros(self.n), -np.sin(self.gamma),
                                np.cos(self.gamma)], axis=1)
        # area (planform projected on the box plane)
        d1 = c[:, 2] - c[:, 0]
        d2 = c[:, 3] - c[:, 1]
        self.area = 0.5 * np.linalg.norm(np.cross(d1, d2), axis=1)

    # ---------------------------------------------------------------- helpers
    @property
    def total_area(self) -> float:
        return float(self.area.sum())

    def strips(self):
        """Yield (strip index, box indices sorted LE->TE)."""
        for s in np.unique(self.strip_id):
            idx = np.where(self.strip_id == s)[0]
            yield s, idx[np.argsort(self.chord_index[idx])]

    def image(self) -> "AeroMesh":
        """Mirror image about ``y = 0`` with lift-positive orientation."""
        c = self.corners.copy()
        c[:, :, 1] *= -1
        c = c[:, [1, 0, 3, 2]]     # keep 'A' inboard->outboard ordering w.r.t. lift
        # the jig slope is a property of the section (nose-up about the local span axis), so a symmetric
        # model twists both halves the same way
        m = AeroMesh(c, self.surface_id, self.strip_id, self.chord_index,
                     self.surfaces, "none", dict(self.control), dict(self.control_gain),
                     dict(self.control_cos_sweep), self.jig_slope.copy())
        return m

    def ground_image(self) -> "AeroMesh":
        """Mirror image about the ground plane ``z = ground_z``.  The box order is kept, so its normals point up (along
        the wake side of the real boxes): the mirrored pressure jump is **minus** that of the real box."""
        c = self.corners.copy()
        c[:, :, 2] = 2.0 * self.ground_z - c[:, :, 2]
        return AeroMesh(c, self.surface_id, self.strip_id, self.chord_index, self.surfaces, "none", dict(self.control),
                        dict(self.control_gain), dict(self.control_cos_sweep), self.jig_slope.copy())

    def images(self) -> list:
        """``[(image mesh, sign of its dCp)]`` of the symmetry plane y = 0, of the ground plane and of both."""
        out = []
        if self.symmetry in ("symmetric", "antisymmetric"):
            out.append((self.image(), 1.0 if self.symmetry == "symmetric" else -1.0))
        if self.ground_z is not None:
            for m, f in [(self, 1.0)] + out[:]:
                g = AeroMesh.ground_image(m) if m is self else _with_ground(m, self.ground_z).ground_image()
                out.append((g, -f))
        return out

    def interior_hinge_mask(self, name: str) -> np.ndarray:
        return np.isfinite(self.control[name])

    def summary(self) -> str:
        return (f"AeroMesh: {self.n} boxes, {len(np.unique(self.strip_id))} strips, "
                f"area={self.total_area:.4g} m^2, symmetry={self.symmetry}")


def _with_ground(mesh: AeroMesh, z: float) -> AeroMesh:
    mesh.ground_z = float(z)
    return mesh


def _hinge_cos_sweep(s: Surface, hinge: float) -> float:
    """cos of the sweep angle of the hinge line (root -> tip at chord fraction ``hinge``)."""
    r = np.asarray(s.root_le, float)
    t = np.asarray(s.tip_le, float)
    dx = (t[0] + hinge * s.tip_chord) - (r[0] + hinge * s.root_chord)
    ds = float(np.hypot(t[1] - r[1], t[2] - r[2]))
    return float(ds / np.hypot(dx, ds)) if ds > 0 else 1.0


def mean_aerodynamic_chord(surfaces: Sequence[Surface]) -> float:
    """MAC of the trapezoidal surfaces, area weighted: int c^2 ds / int c ds.

    Per surface (linear chord over the span length L of the leading edge in the y-z plane):
    int c ds = L (c_r + c_t) / 2 and int c^2 ds = L (c_r^2 + c_r c_t + c_t^2) / 3, which gives the
    textbook (2/3) c_r (1 + lam + lam^2) / (1 + lam) for one trapezoid.  Falls back to the mean chord
    when no surface has a span.
    """
    s1 = s2 = 0.0
    for s in surfaces:
        r, t = np.asarray(s.root_le, float), np.asarray(s.tip_le, float)
        L = float(np.hypot(t[1] - r[1], t[2] - r[2]))
        cr, ct = float(s.root_chord), float(s.tip_chord)
        s1 += L * (cr + ct) / 2.0
        s2 += L * (cr * cr + cr * ct + ct * ct) / 3.0
    if s1 > 0:
        return s2 / s1
    return float(np.mean([0.5 * (s.root_chord + s.tip_chord) for s in surfaces]))


def _box_xi_eta(s: Surface, frac=0.75):
    """Collocation points of the boxes of ``s`` in surface coordinates: chord fraction xi at ``frac`` of the box
    chord (3/4 for the DLM / VLM; a scalar or one value per box, shape (nspan, nchord)) as a linear chord
    fraction on the trapezoid, and eta at box mid-span, broadcastable to (nspan, nchord)."""
    eta_edges = _spacing(s.nspan, s.span_spacing)
    xi_edges = _spacing(s.nchord, s.chord_spacing)
    xi_col = xi_edges[None, :-1] + np.asarray(frac, float) * np.diff(xi_edges)[None, :]
    eta_mid = 0.5 * (eta_edges[:-1] + eta_edges[1:])
    return xi_col, eta_mid[:, None]


def _box_fracs(mesh: "AeroMesh"):
    """Control point chord fraction per box of ``mesh``: ``mesh.panel_control`` of a supersonic panel mesh
    (:func:`flaap.aero.supersonic_panel.panel_mesh`), else 3/4."""
    pc = getattr(mesh, "panel_control", None)
    return np.full(mesh.n, 0.75) if pc is None else np.broadcast_to(np.asarray(pc, float), (mesh.n,))


def jig_slope_at(mesh: "AeroMesh", frac) -> np.ndarray:
    """``mesh.jig_slope`` re-evaluated with the control points at the box chord fraction ``frac`` (scalar or
    (N,)), for a method that does not collocate at 3/4 of the box chord (aero_method zona7: 0.95 / 0.5).
    Only the mean-line slope depends on the chord position; incidence and twist are per strip.  A mesh not
    made by :func:`build_mesh` (box count differs from the surfaces) keeps its slope when no surface has a
    mean line, and raises otherwise (the camber slope could not be placed)."""
    js = np.asarray(mesh.jig_slope, float)
    if not np.any(js):
        return js.copy()
    cambered = [s for s in mesh.surfaces if getattr(s, "has_jig", False) and s._camber_pair() is not None]
    if not cambered:
        return js.copy()
    if sum(s.nspan * s.nchord for s in mesh.surfaces) != mesh.n:
        raise ValueError("jig_slope_at: the mesh was not built from its surfaces (box count differs), so the "
                         "mean-line slope cannot be moved to the new control points")
    f = np.broadcast_to(np.asarray(frac, float), (mesh.n,))
    out = np.zeros(mesh.n)
    b = 0
    for s in mesh.surfaces:
        n = s.nspan * s.nchord
        if getattr(s, "has_jig", False):
            out[b:b + n] = s.jig_sign * s.jig_slope(*_box_xi_eta(s, f[b:b + n].reshape(s.nspan, s.nchord))).ravel()
        b += n
    return out


def jig_parts(mesh: AeroMesh) -> dict | None:
    """Split ``mesh.jig_slope`` [rad, along the box normal] into ``angle`` (incidence + twist) and ``camber``
    (-dz_c/dx),
    both (N,), with ``angle + camber == jig_slope``; None for a flat mesh or one not made by :func:`build_mesh`."""
    js = getattr(mesh, "jig_slope", None)
    if js is None or not np.any(js):
        return None
    if sum(s.nspan * s.nchord for s in mesh.surfaces) != mesh.n:
        return None
    ang, cam = np.zeros(mesh.n), np.zeros(mesh.n)
    frac = _box_fracs(mesh)
    b = 0
    for s in mesh.surfaces:
        n = s.nspan * s.nchord
        if getattr(s, "has_jig", False):
            xi, eta = np.broadcast_arrays(*_box_xi_eta(s, frac[b:b + n].reshape(s.nspan, s.nchord)))
            ang[b:b + n] = s.jig_sign * np.radians(s.incidence + s.twist_deg(eta)).ravel()
            cam[b:b + n] = -s.jig_sign * s.camber_slope(xi, eta).ravel()
        b += n
    if not np.allclose(ang + cam, js, rtol=0, atol=1e-12):
        return None
    return {"angle": ang, "camber": cam}


def build_mesh(surfaces: Sequence[Surface], symmetry: str = "none") -> AeroMesh:
    corners, sid, strip, cidx = [], [], [], []
    names = list(dict.fromkeys(cs.name for s in surfaces for cs in s.control_surfaces))
    n_tot = sum(s.nspan * s.nchord for s in surfaces)
    control = {n: np.full(n_tot, np.nan) for n in names}
    gain = {n: np.zeros(n_tot) for n in names}
    cos_sw = {n: np.zeros(n_tot) for n in names}
    jig = np.zeros(n_tot)
    strip0 = 0
    b = 0
    for k, s in enumerate(surfaces):
        g = s.corner_grid()
        ns, nc = s.nspan, s.nchord
        eta_edges = _spacing(ns, s.span_spacing)
        xi_edges = _spacing(nc, s.chord_spacing)
        left = 0.5 * (float(np.asarray(s.root_le)[1]) + float(np.asarray(s.tip_le)[1])) < 0.0
        if getattr(s, "has_jig", False):
            jig[b:b + ns * nc] = s.jig_sign * s.jig_slope(*_box_xi_eta(s)).ravel()
        for j in range(ns):
            for i in range(nc):
                corners.append(np.stack([g[j, i], g[j + 1, i], g[j + 1, i + 1], g[j, i + 1]]))
                sid.append(k)
                strip.append(strip0 + j)
                cidx.append(i)
                eta_c = 0.5 * (eta_edges[j] + eta_edges[j + 1])
                xi_c = 0.5 * (xi_edges[i] + xi_edges[i + 1])
                for cs in s.control_surfaces:
                    if cs.eta[0] - 1e-9 <= eta_c <= cs.eta[1] + 1e-9 and xi_c > cs.hinge:
                        # hinge x location at box mid-span (local chord)
                        le = 0.5 * (g[j, 0, 0] + g[j + 1, 0, 0])
                        ch = 0.5 * ((g[j, -1, 0] - g[j, 0, 0]) + (g[j + 1, -1, 0] - g[j + 1, 0, 0]))
                        control[cs.name][b] = le + cs.hinge * ch
                        # "TE down" is physical whatever the drawing direction: a surface drawn towards -y has
                        # its normal down (jig_sign -1), so its rotation along the normal changes sign
                        gain[cs.name][b] = cs.gain * s.jig_sign * (-1.0 if (cs.antisymmetric and left) else 1.0)
                        cos_sw[cs.name][b] = _hinge_cos_sweep(s, cs.hinge)
                b += 1
        strip0 += ns
    return AeroMesh(np.array(corners), np.array(sid), np.array(strip), np.array(cidx),
                    list(surfaces), symmetry, control, gain, cos_sw, jig)


# ---------------------------------------------------------------- config parsing (twistN)
def parse_twist(fields) -> list[tuple[float, float]]:
    """``twistN`` fields after the surface name -> ((eta, deg), ...).

    * ``root_deg, tip_deg``: linear from root to tip;
    * ``eta:deg, eta:deg, ...`` (at least two pairs, 0 <= eta <= 1): piecewise linear, constant beyond the
      first / last eta.
    """
    fields = list(fields)
    if len(fields) == 2 and all(":" not in str(f) for f in fields):
        try:
            return [(0.0, float(fields[0])), (1.0, float(fields[1]))]
        except (TypeError, ValueError):
            raise ValueError(f"twist: root and tip angles must be numbers, got {fields}") from None
    pairs = []
    for f in fields:
        s = str(f)
        if ":" not in s:
            raise ValueError(f"twist: give 'root_deg, tip_deg' or 'eta:deg' pairs, got {s!r}")
        a, b = s.split(":", 1)
        try:
            eta, deg = float(a), float(b)
        except ValueError:
            raise ValueError(f"twist: {s!r} is not eta:deg") from None
        if not (-1e-9 <= eta <= 1.0 + 1e-9):
            raise ValueError(f"twist: eta {eta:g} outside 0..1 ({s!r})")
        pairs.append((min(max(eta, 0.0), 1.0), deg))
    if len(pairs) < 2:
        raise ValueError("twist: give at least two eta:deg pairs (or root_deg, tip_deg)")
    if len({p[0] for p in pairs}) < len(pairs):
        raise ValueError("twist: repeated eta in the eta:deg pairs")
    return sorted(pairs)


def surface_report(s: Surface, mirrored: bool = False) -> dict:
    """Planform and jig quantities of one trapezoidal surface (as built, one side; y-z span length).

    span (length of the LE in the y-z plane), area, aspect ratio, taper ct / cr, LE / c/4 / TE
    sweep [deg] (in the plane of the surface), dihedral [deg] (atan of dz / |dy| of the LE), MAC with the x of
    its leading edge and its span station y, root incidence and root / tip twist [deg] (streamwise).

    ``span`` and ``area`` are those of the panel as drawn.  ``aspect_ratio`` is span^2 / area of the panel, or
    with ``mirrored`` (the panel of a symmetric / antisymmetric half model) that of the panel together with its
    mirror image, (2 span)^2 / (2 area) = 2 span^2 / area, i.e. the aspect ratio of the whole wing;
    ``aspect_ratio_basis`` says which."""
    r, t = np.asarray(s.root_le, float), np.asarray(s.tip_le, float)
    cr, ct = float(s.root_chord), float(s.tip_chord)
    L = float(np.hypot(t[1] - r[1], t[2] - r[2]))
    area = 0.5 * (cr + ct) * L
    lam = ct / cr if cr > 0 else float("nan")
    # in cr and ct, not in the taper: a panel that starts from a point (root chord 0) has a MAC too
    mac = (2.0 / 3.0) * (cr * cr + cr * ct + ct * ct) / (cr + ct) if cr + ct > 0 else float("nan")
    eta_mac = (cr + 2 * ct) / (3 * (cr + ct)) if cr + ct > 0 else float("nan")     # span station of the MAC
    tw = s.twist_deg(np.array([0.0, 1.0]))
    ar = (L * L / area) * (2.0 if mirrored else 1.0) if area > 0 else float("nan")
    rep = {"name": s.name, "span": L, "area": area, "aspect_ratio": ar,
           "aspect_ratio_basis": "panel and mirror image" if mirrored else "panel",
           "taper": lam, "sweep_le_deg": float(np.degrees(s.line_sweep(0.0))),
           "sweep_c4_deg": float(np.degrees(s.line_sweep(0.25))), "sweep_te_deg": float(np.degrees(s.line_sweep(1.0))),
           "dihedral_deg": float(np.degrees(np.arctan2(t[2] - r[2], abs(t[1] - r[1])))) if L > 0 else 0.0,
           "mac": mac, "x_mac_le": float(r[0] + eta_mac * (t[0] - r[0])),
           "y_mac": float(r[1] + eta_mac * (t[1] - r[1])),
           "incidence_deg": float(s.incidence), "twist_root_deg": float(tw[0]), "twist_tip_deg": float(tw[1])}
    if s.camber is not None:
        cam = (s.camber, s.camber) if isinstance(s.camber, str) else tuple(s.camber)
        rep["mean_line_root"], rep["mean_line_tip"] = (Path(str(c)).name for c in cam)
    if s.twist is not None and str(s.twist_axis).lower().startswith("normal"):
        rep["twist_axis"] = f"normal to the axis at {s.twist_axis_chord:g} c " \
                            f"(sweep {np.degrees(s.line_sweep(s.twist_axis_chord)):.3f} deg)"
    return rep


# ---------------------------------------------------------------- mean lines
_MEAN_LINES: dict = {}


def mean_line(spec):
    """Mean-line slope ``dz_c/dx (xi)`` from a spec, or None for a flat line.

    * ``flat`` / ``none`` / ``''`` / None -> None;
    * ``nacaMPXX`` or ``nacaMP`` (NACA 4-digit mean line, max camber M % at P/10 chord);
    * a callable (used as is);
    * a file name: two columns x/c, z/c of the mean line (``%`` / ``#`` comments, comma or blank separated);
      a closed airfoil contour (x falls to the LE then rises, Selig order) is turned into its mean line
      (upper + lower) / 2.  x is normalised to the chord when it does not run from 0 to 1.
    """
    if spec is None:
        return None
    if callable(spec):
        return spec
    key = str(spec).strip()
    if key.lower() in ("", "flat", "none", "0"):
        return None
    if key in _MEAN_LINES:
        return _MEAN_LINES[key]
    low = key.lower()
    if low.startswith("naca") and low[4:].isdigit() and len(low) in (6, 8):
        m, p = int(low[4]) / 100.0, int(low[5]) / 10.0
        if m == 0.0:
            fn = None
        else:
            if p <= 0.0 or p >= 1.0:
                raise ValueError(f"mean line {spec!r}: camber {int(low[4])} % needs a camber position 1..9")

            def fn(xi, m=m, p=p):
                xi = np.clip(np.asarray(xi, float), 0.0, 1.0)
                return np.where(xi < p, 2 * m / p ** 2 * (p - xi), 2 * m / (1 - p) ** 2 * (p - xi))
    else:
        fn = _mean_line_file(key)
    _MEAN_LINES[key] = fn
    return fn


def _mean_line_file(path: str):
    import os
    if not os.path.isfile(path):
        raise ValueError(f"mean line {path!r}: not flat, not nacaMPXX / nacaMP and no such file")
    rows = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.split("#")[0].strip()
            if not line or line.startswith("%"):
                continue
            parts = line.replace(",", " ").split()
            try:
                rows.append([float(parts[0]), float(parts[1])])
            except (ValueError, IndexError):
                continue        # header line (e.g. the airfoil name of a Selig file)
    if len(rows) < 3:
        raise ValueError(f"mean line file {path!r}: need at least 3 rows 'x/c z/c'")
    a = np.asarray(rows, float)
    x, z = a[:, 0], a[:, 1]
    d = np.diff(x)
    if np.any(d < 0) and np.any(d > 0):               # closed contour: split at the leading edge
        i = int(np.argmin(x))
        up, lo = a[:i + 1][::-1], a[i:]
        up, lo = up[np.argsort(up[:, 0], kind="stable")], lo[np.argsort(lo[:, 0], kind="stable")]
        xs = np.union1d(up[:, 0], lo[:, 0])
        x, z = xs, 0.5 * (np.interp(xs, up[:, 0], up[:, 1]) + np.interp(xs, lo[:, 0], lo[:, 1]))
    else:
        o = np.argsort(x, kind="stable")
        x, z = x[o], z[o]
    x0, x1 = float(x.min()), float(x.max())
    if x1 - x0 <= 0:
        raise ValueError(f"mean line file {path!r}: x does not vary")
    if abs(x0) > 1e-6 or abs(x1 - 1.0) > 1e-6:
        z = z / (x1 - x0)
        x = (x - x0) / (x1 - x0)
    x, iu = np.unique(x, return_index=True)
    z = z[iu]
    apart = np.r_[True, np.diff(x) > 1e-9]            # upper and lower stations equal but for rounding: no slope between them
    x, z = x[apart], z[apart]
    if x.size < 3:
        raise ValueError(f"mean line file {path!r}: need at least 3 distinct x/c values")
    s = np.gradient(z, x)

    def fn(xi, x=x, s=s):
        return np.interp(np.asarray(xi, float), x, s)
    return fn


# --------------------------------------------------------------------------
# Legacy (Fortran) geometry
# --------------------------------------------------------------------------
@dataclass
class LegacyGeometry:
    """Planform as given in ``LEE_input.txt`` (span along X, chord along Y,
    trailing edge at Y = 0)."""

    span: float
    chord: float
    ibte: tuple[float, float]
    obte: tuple[float, float]
    oble: tuple[float, float]
    ible: tuple[float, float]

    def to_aero(self, x_leg, y_leg):
        """Legacy (X span, Y chord) -> aero (x, y)."""
        return self.ible[1] - np.asarray(y_leg), np.asarray(x_leg)

    def from_aero(self, x, y):
        return np.asarray(y), self.ible[1] - np.asarray(x)


def surface_from_legacy(geo: LegacyGeometry, n_span: int, n_chord: int,
                        name: str = "wing") -> Surface:
    """Build the aero ``Surface`` equivalent to ``aero_paneling_VLM``."""
    x_ible, y_ible = geo.ible
    x_oble, y_oble = geo.oble
    x_ibte, y_ibte = geo.ibte
    x_obte, y_obte = geo.obte
    root_le = (0.0, x_ible, 0.0)
    tip_le = (y_ible - y_oble, x_oble, 0.0)
    return Surface(name, root_le, abs(y_ible - y_ibte), tip_le, abs(y_oble - y_obte),
                   nchord=n_chord, nspan=n_span)


def legacy_panel_arrays(mesh: AeroMesh, geo: LegacyGeometry) -> dict[str, np.ndarray]:
    """Return the Fortran ``panel`` module arrays (X1..X4, Y1..Y4, CP, lvp).

    Legacy ordering: corner 1 = inboard TE side? The Fortran code used
    ``x1``/``x4`` along the chord measured from the trailing edge, with the
    1/4 point from ``x1`` being the pressure point (``CPX``) i.e. the 3/4-
    chord collocation point in the aero frame.
    """
    c = mesh.corners
    X = {}
    # legacy y (chord, from TE) of inboard/outboard TE and LE corners
    _, y1 = geo.from_aero(c[:, 3, 0], c[:, 3, 1])  # inboard TE
    _, y2 = geo.from_aero(c[:, 2, 0], c[:, 2, 1])  # outboard TE
    _, y3 = geo.from_aero(c[:, 1, 0], c[:, 1, 1])  # outboard LE
    _, y4 = geo.from_aero(c[:, 0, 0], c[:, 0, 1])  # inboard LE
    X["x1"], X["x2"], X["x3"], X["x4"] = y1, y2, y3, y4    # (chordwise, legacy 'x')
    X["y1"] = c[:, 3, 1]
    X["y2"] = c[:, 2, 1]
    X["y3"] = c[:, 1, 1]
    X["y4"] = c[:, 0, 1]
    X["cpx"] = geo.from_aero(mesh.colloc[:, 0], mesh.colloc[:, 1])[1]
    X["cpy"] = mesh.colloc[:, 1]
    X["lvpx"] = geo.from_aero(mesh.A[:, 0], mesh.A[:, 1])[1]
    X["lvpy"] = mesh.A[:, 1]
    X["rvpy"] = mesh.B[:, 1]
    X["area"] = mesh.area
    return X
