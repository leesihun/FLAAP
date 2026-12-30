"""Transonic Small-Disturbance (TSD) aerodynamics for thin wings.

A 3-D, frequency-domain, time-linearised TSD solver in the spirit of
CAP-TSD / XTRAN3S / ATRAN3S, intended for flutter of thin swept wings
(e.g. AGARD 445.6, NACA 65A004, M up to ~0.96).

References
----------
* Batina, J.T., "Efficient algorithm for solution of the unsteady
  transonic small-disturbance equation", J. Aircraft 25(7), 1988, and the
  CAP-TSD code description, NASA TM-101565.
* Guruswamy, G.P. & Goorjian, P.M. (ATRAN3S) and Borland, C.J. &
  Rizzetta, D.P. (XTRAN3S), time-accurate 3-D TSD codes for wing flutter.
* Murman, E.M. & Cole, J.D., "Calculation of plane steady transonic
  flows", AIAA J. 9(1), 1971; Murman, E.M., "Analysis of embedded shock
  waves calculated by relaxation methods", AIAA J. 12(5), 1974 (fully
  conservative switching / shock-point operator).
* Berenger, J.-P., J. Comput. Phys. 114, 1994; Chew, W.C. & Weedon, W.H.,
  Microw. Opt. Tech. Lett. 7, 1994 (PML / complex coordinate stretching).

Non-dimensionalisation (all internal quantities)
------------------------------------------------
* lengths by the reference length ``Lref`` = root chord of the surface:
  ``x^ = x / Lref`` etc.;  time by ``Lref / U``
* perturbation potential by ``U Lref`` (so ``phi_x^ = u / U``)
* reduced frequency on the reference length: ``kbar = w Lref / U``
  (FLAAP's ``k = w bref / U`` is converted with ``kbar = k Lref / bref``)

Equations
---------
Steady (classical TSD, conservative form)::

    d/dx[(1 - M^2) phi_x - (g+1)/2 M^2 phi_x^2] + phi_yy + phi_zz = 0
    Cp = -2 phi_x

Unsteady, harmonic ``phi = phi0 + phi1 exp(i kbar t)`` linearised about
the steady mean flow ``phi0``::

    d/dx[A phi1_x] + phi1_yy + phi1_zz + M^2 kbar^2 phi1 - 2 i kbar M^2 phi1_x = 0
    A = 1 - M^2 - (g+1) M^2 phi0_x
    Cp1 = -2 (phi1_x + i kbar phi1)

With ``phi0 = 0`` this is the exact linear compressible potential
equation, so at subsonic Mach numbers and zero thickness the TSD results
must reproduce the doublet-lattice method (see ``tests/test_tsd.py``).

Symmetry in z
-------------
Only the upper half domain ``z >= 0`` is discretised:

* thickness (mean flow) problem - symmetric in z: Neumann
  ``phi_z = dz_t/dx`` on wing nodes, ``phi_z = 0`` elsewhere on ``z=0``.
  (So the nonlinear steady solution is restricted to symmetric sections
  at zero incidence; this is the mean flow used for flutter.)
* lifting (unsteady) problem - antisymmetric in z: Neumann
  ``phi1_z = w/U = dh/dx + i (w/U) h`` on the wing, ``phi1 = 0`` on
  ``z=0`` upstream and outboard of the wing, and in the wake
  ``phi1(x,y,0) = phi1_TE(y) exp(-i kbar (x - x_te))`` (half the convected
  circulation jump; this carries the Kutta condition, the pressure jump
  vanishes in the wake).  Pressure jump (lower minus upper Cp sign as in
  :mod:`flaap.aero.dlm`): ``dCp = Cp_l - Cp_u = 4 (phi1_x + i kbar phi1)``
  on the upper surface, positive for lift.

The spanwise symmetry plane is ``y = 0`` (symmetric half model).

Grid and discretisation
-----------------------
A sheared grid follows the leading/trailing edges::

    x^(u, y) = a(y) + b(y) u ,   physical LE at u = u_le, TE at u = u_te

(``a``, ``b`` linear in ``y`` on the wing and smoothly frozen outboard of
the tip).  Lines of constant ``y`` are streamwise, so upwinding in ``u`` is
upwinding in ``x``.  The equation multiplied by the Jacobian ``b`` is
written in conservation form::

    d_u(F - S G) + d_y(b G) + d_z(b phi_z) = 0,
    F = (1-M^2) p - (g+1)/2 M^2 p^2 ,  p = phi_u / b  (= phi_x)
    G = phi_y = phi_eta - (S/b) phi_u ,  S = a' + b' u

and discretised by a vertex-centred finite-volume scheme (nodes on
``z = 0``; half cells on ``z = 0`` and ``y = 0``).  The x-flux uses the
fully conservative Murman (1974) switching ``(1-mu_i) [F_{i+1/2} -
F_{i-1/2}] + mu_{i-1} [F_{i-1/2} - F_{i-3/2}]`` with ``mu = 1`` where
``A < 0`` (central at subsonic points, backward at supersonic points,
shock-point and sonic-point operators at transitions); the unsteady
``-2 i kbar M^2 phi_x`` flux uses the same switches (frozen from the mean
flow).  The cross-derivative (shear) terms are central.  The steady
problem is solved by Newton's method (switches re-evaluated after each
step, back-tracking line search).

For closed profiles, conservative_thickness=True integrates the actual
section height increments at cell faces, including the leading-edge sliver
upstream of the lifting nodes. The sign of the concave quadratic flux
derivative controls the optional flux_scheme="eo" (Engquist-Osher split).
Its increasing branch is centred, the decreasing branch is upwinded, and
the unsteady perturbation uses the exact spatial Jacobian of that split.
The time derivative of potential in the mixed term remains centred. This
is an alternative discretisation for comparison against the original one,
not the full CAP-TSD model (Batina et al., NASA NTRS 19880010885).

Chordwise wing nodes are uniform, ``u = (m + 1/2)/nchord``, spanwise nodes
``y = j dy`` with the tip half-way between nodes, ``(nspan - 1/2) dy``.
With the cell-face (u = 0, 1) edge placement the discrete solution behaves
as if the leading edge were ~0.85 cells upstream and the trailing edge
~0.15 cells upstream of the faces (first-order edge error caused by the
square-root LE singularity; calibrated against thin-airfoil theory and
the DLM).  The mapping therefore places the physical LE/TE at
``u_le = -0.85/nchord`` and ``u_te = 1 - 0.15/nchord`` (``edge_offset``
argument; ``None`` for the plain face placement).  This removes the
O(1/nchord) centre-of-pressure shift (~0.7 chordwise cells forward).

``le_refine`` > 1 makes the first cell ``le_refine`` times smaller than the
average one; the cells then grow by 15 % each up to one common size, and
the edge offsets count in the local edge cell.  A round nose at incidence
needs it: equal cells miss its suction peak (ONERA M6 at 3 deg).

Linear systems: every operator couples only neighbouring u-planes (plus
the i-2 plane of the supersonic backward operator), so it is solved
exactly by block-banded Gaussian elimination over the u-planes with dense
LAPACK kernels on the (ny*nz)^2 blocks (``linear_solver='block'``, much
faster than SuperLU for these 3-D grids; ``'splu'`` is kept as a check).

Generalised forces are integrated by parts on every strip (physical
``x``, ``h``), which avoids the leading-edge pressure singularity::

    int h dCp dx = 4 Lref [ h_TE phi_TE - int (dh/dx - i (kbar/Lref) h) phi dx ]

(``integration='direct'`` sums nodal dCp and is much less accurate.)

Far field: ``phi = 0`` upstream, ``phi_x + i kbar phi = 0`` downstream,
Robin (``d phi/dn = -phi (n.r)/r^2``, a cross-flow dipole decay) on the
outboard and upper boundaries.  For ``kbar > 0`` perfectly matched layers
(complex coordinate stretching, ``x~ = x - i n sigma(x)``, Berenger 1994;
Chew & Weedon 1994) occupy the outer ``pml_frac`` of the upstream,
outboard and upper far-field regions (the boundary rows use the same
stretched coordinates).  Without them, acoustic waves reflected from the
truncated boundaries spoil high-subsonic / high-k results (e.g. 30-40 %
errors at M = 0.9, k = 0.6 on the AGARD planform that also depend on the
domain size; with the PML: ~2 % and domain independent).  No PML is used
downstream (convected waves can have negative x phase velocity there).

Limitations
-----------
* thin planar half wing with straight or cranked edges (adjoining trapezoids with common edges, see
  :mod:`flaap.aero.tsd_planform`), root on the symmetry plane ``y = 0``; no steps in the edges
* this class solves the nonlinear steady flow only for the symmetric
  (thickness) problem; lift enters linearly through the time-linearised
  problem (k = 0 gives the steady lifting increment about the thickness
  mean flow).  :class:`flaap.aero.tsd_lifting.LiftingTSDSolver` solves the
  nonlinear mean flow with incidence and camber (shock positions vs alpha)
  and the flutter problem about it
* frozen shock position in the time-linearised problem (shock motion is
  represented only through the shock-point operator); cross-derivative
  shear terms are not upwinded, so strongly swept supersonic pockets are
  handled approximately
* classic, Ames or NLR coefficients; inviscid unless ``viscous`` gives a
  boundary layer (attached flow, aero.tsd_viscous). TSD Cp* differs from the isentropic value. For a lifting
  mean, tsd_periodic.periodic_pitch supports finite-amplitude EO pitch
  with each coefficient set.
* the edge-offset calibration assumes the default ``dz1 = 0.6/nchord``
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Sequence
import time
from types import SimpleNamespace

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import brentq

from ..errors import UnconvergedFlow
from ..geometry import Surface
from ..notices import say
from .tsd_planform import span_breaks, span_nodes

GAMMA = 1.4
LE_GROWTH = 1.15          # growth per cell of the chordwise grid refined at the leading edge (le_refine)
# Sonic switch cycles.  A converged state is re-switched (Murman: supersonic where the central A < 0).
# At a shock point the central A averages the supersonic and subsonic sides, so its sign can be
# undecided: the state converged under one switch set re-switches to another, and the update from
# there returns to the first set (a cycle of period 2 or more; the re-switched residual is that of one
# stencil change, 1e-6 .. 1e-3).  When the iteration converges a second time under a switch set it
# already converged under, the cycle is certain and the state is accepted with those switches held at
# the differing points, provided they are few (at most SONIC_HOLD_MIN points or SONIC_HOLD_FRAC of the
# supersonic points).  The held switches are stored with the mean flow and the unsteady operator
# linearises with them, so steady and unsteady use the same discrete equations.
SONIC_HOLD_MIN = 4
SONIC_HOLD_FRAC = 0.01
# Below this residual the sonic switches are held during a Newton / pseudo-time step: a sonic point that
# flips with every trial step otherwise makes the line search cut and lose ground for many iterations.
# The converged state is re-switched by the re-check, so a wrong frozen set is corrected, not kept.
SWITCH_FREEZE_RES = 1e-4


def _switch_key(*mus) -> int:
    return hash(tuple(np.flatnonzero(m).tobytes() for m in mus))


def _hold_limit(*mus) -> int:
    """Largest number of switch points a sonic cycle may hold (see SONIC_HOLD_MIN)."""
    return max(SONIC_HOLD_MIN, int(SONIC_HOLD_FRAC * sum(float(m.sum()) for m in mus)))


def _ptc_stalled(hist) -> bool:
    """Pseudo-transient residual has stopped falling (switch chatter): freeze the switches."""
    return len(hist) > 12 and min(hist[-4:]) > 0.8 * min(hist[-12:-4])


# Pseudo-transient divergence: the residual has grown at every one of the last PTC_DIVERGE_STEPS steps and
# stands above PTC_DIVERGE_FACTOR times the smallest residual of the pseudo-time history.  The time step then
# shrinks while the residual keeps growing (TM-4227 wing, 96 x 24: 22 such steps in 30 min, no supersonic point
# left), so further steps only spend time.
PTC_DIVERGE_STEPS = 6
PTC_DIVERGE_FACTOR = 3.0


def _ptc_diverging(hist) -> bool:
    """Pseudo-transient residual grows step after step (see PTC_DIVERGE_STEPS): stop."""
    h = np.asarray(hist[-(PTC_DIVERGE_STEPS + 1):], float)
    return (len(hist) > PTC_DIVERGE_STEPS and bool(np.all(np.diff(h) > 0))
            and h[-1] > PTC_DIVERGE_FACTOR * float(np.min(hist)))

__all__ = ["TSDSolver", "SteadyResult", "tsd_gaf_table", "modes_from_structure",
           "rigid_mode_funcs", "parabolic_arc", "naca4_thickness", "naca65a004",
           "cp_critical"]


# ---------------------------------------------------------------- sections
def parabolic_arc(tc: float) -> Callable:
    """Biconvex (parabolic-arc) section, total thickness ``t(xi) = 4 tc xi(1-xi)``."""
    def t(xi):
        xi = np.asarray(xi, float)
        return np.where((xi >= 0) & (xi <= 1), 4 * tc * xi * (1 - xi), 0.0)

    def slope(xi):   # d(t/2)/dxi  (upper-surface slope)
        xi = np.asarray(xi, float)
        return np.where((xi >= 0) & (xi <= 1), 2 * tc * (1 - 2 * xi), 0.0)
    t.slope = slope
    return t


def naca4_thickness(tc: float, closed_te: bool = True) -> Callable:
    """NACA 4-digit symmetric thickness ``t(xi)`` (00xx)."""
    a4 = -0.1036 if closed_te else -0.1015
    co = np.array([0.2969, -0.1260, -0.3516, 0.2843, a4])

    def t(xi):
        xi = np.clip(np.asarray(xi, float), 0, 1)
        return 10 * tc * (co[0] * np.sqrt(xi) + co[1] * xi + co[2] * xi ** 2
                          + co[3] * xi ** 3 + co[4] * xi ** 4)

    def slope(xi):
        xi = np.clip(np.asarray(xi, float), 1e-12, 1)
        return 5 * tc * (0.5 * co[0] / np.sqrt(xi) + co[1] + 2 * co[2] * xi
                         + 3 * co[3] * xi ** 2 + 4 * co[4] * xi ** 3)
    t.slope = slope
    return t


# NACA 65-010 half-thickness ordinates (Abbott & von Doenhoff), percent chord.
# NACA 65A004 half-thickness ordinates, % chord (Abbott & von Doenhoff; the
# "A" modification gives straight sides aft of ~80 % chord, finite TE)
_N65A_X = np.array([0, 0.5, 0.75, 1.25, 2.5, 5, 7.5, 10, 15, 20, 25, 30, 35, 40, 45, 50,
                    55, 60, 65, 70, 75, 80, 85, 90, 95, 100]) / 100
_N65A_Y = np.array([0.0, 0.311, 0.378, 0.481, 0.656, 0.877, 1.062, 1.216, 1.463, 1.649,
                    1.790, 1.894, 1.962, 1.997, 1.996, 1.952, 1.867, 1.742, 1.584, 1.400,
                    1.193, 0.966, 0.728, 0.490, 0.249, 0.009]) / 100


def naca65a004() -> Callable:
    """NACA 65A004 total thickness ``t(xi)`` from the tabulated ordinates
    (pchip in ``sqrt(xi)`` to follow the round leading edge), with
    ``.slope(xi)`` = upper-surface slope d(t/2)/dxi."""
    from scipy.interpolate import PchipInterpolator
    f = PchipInterpolator(np.sqrt(_N65A_X), 2 * _N65A_Y)
    fd = f.derivative()

    def t(xi):
        xi = np.clip(np.asarray(xi, float), 0, 1)
        return f(np.sqrt(xi))

    def slope(xi):
        xi = np.clip(np.asarray(xi, float), 1e-8, 1)
        return 0.5 * fd(np.sqrt(xi)) * 0.5 / np.sqrt(xi)
    t.slope = slope
    return t


def cp_critical(mach: float, gamma: float = GAMMA, tsd: bool = False) -> float:
    """Critical (sonic) pressure coefficient; ``tsd=True`` gives the TSD value
    ``-2 (1 - M^2) / ((g + 1) M^2)`` consistent with ``A = 0``."""
    m2 = mach * mach
    if tsd:
        return -2 * (1 - m2) / ((gamma + 1) * m2)
    return 2 / (gamma * m2) * (((2 + (gamma - 1) * m2) / (gamma + 1)) ** (gamma / (gamma - 1)) - 1)


# ---------------------------------------------------------------- mode funcs
def rigid_mode_funcs(x_ref: float, kinds: Sequence[str] = ("plunge", "pitch")):
    """Rigid-body mode functions ``f(x, y) -> (h, dh/dx)``.

    plunge ``h = 1``; pitch (nose up) ``h = -(x - x_ref)``; roll ``h = y``.
    Returns ``(funcs, names)``.
    """
    funcs = []
    for k in kinds:
        if k == "plunge":
            funcs.append(lambda x, y: (np.ones_like(np.asarray(x, float)),
                                       np.zeros_like(np.asarray(x, float))))
        elif k == "pitch":
            funcs.append(lambda x, y, xr=x_ref: (-(np.asarray(x, float) - xr),
                                                 -np.ones_like(np.asarray(x, float))))
        elif k == "roll":
            funcs.append(lambda x, y: (np.asarray(y, float) * np.ones_like(np.asarray(x, float)),
                                       np.zeros_like(np.asarray(x, float))))
        else:
            raise ValueError(k)
    return funcs, list(kinds)


class _SplineMode:
    """Mode function built from nodal ``uz`` with the infinite-plate spline."""

    def __init__(self, owner, col):
        self.owner = owner
        self.col = col

    def __call__(self, x, y):
        x, y = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float))
        G, Gx = self.owner._mats(x, y)
        u = self.owner.uz[:, self.col]
        return (G @ u).reshape(x.shape), (Gx @ u).reshape(x.shape)


class _SplineModeSet:
    def __init__(self, nodes, uz):
        self.nodes = np.asarray(nodes, float)[:, :2]
        self.uz = np.asarray(uz, float)
        self._cache = {}
        self._factor = None       # node-only pinv of the IPS system: built once, reused for every point set

    def _mats(self, x, y):
        from ..structures.spline import ips_evaluate, ips_factor
        pts = np.column_stack([np.ravel(x), np.ravel(y)])
        key = (pts.shape, hash(pts.tobytes()))
        if key not in self._cache:
            if len(self._cache) > 8:
                self._cache.clear()
            if self._factor is None:
                self._factor = ips_factor(self.nodes)
            self._cache[key] = ips_evaluate(self._factor, pts)
        return self._cache[key]


def modes_from_structure(nodes, shapes=None, names=None, mode_idx=None, node_idx=None):
    """Mode functions from a structural modal model (IPS spline of ``uz``).

    ``nodes`` may be a :class:`flaap.structures.modal.ModalModel` (then
    ``shapes`` is taken from it) or an (Nn, 3) node array with ``shapes``
    (Nn, 6, nm) or (Nn, nm) (normal displacement).  Returns ``(funcs,
    names)`` where each ``f(x, y) -> (h, dh/dx)`` (value and analytic
    x-slope of the infinite-plate spline, :func:`ips_matrices`).

    ``node_idx`` (index array or boolean mask over the nodes) restricts the spline to a node subset.  The
    IPS solve is a dense O(n^3) pinv, so a large FE model must be thinned (the launcher passes the planform
    subset of the DLM spline, ``builder.spline_subset_mask``); ``None`` uses every node.
    """
    if shapes is None and hasattr(nodes, "shapes"):
        mm = nodes
        nodes, shapes = mm.nodes, mm.shapes
        if names is None and getattr(mm, "labels", None):
            names = list(mm.labels)
    shapes = np.asarray(shapes, float)
    uz = shapes[:, 2, :] if shapes.ndim == 3 else shapes
    if mode_idx is not None:
        uz = uz[:, list(mode_idx)]
        if names is not None:
            names = [names[i] for i in mode_idx]
    if node_idx is not None:
        nodes, uz = np.asarray(nodes, float)[node_idx], uz[node_idx]
    from ..structures.spline import COLLINEAR_TOL, node_line
    xy = np.asarray(nodes, float)[:, :2]
    if xy.shape[0] >= 2 and node_line(xy).ratio < COLLINEAR_TOL:
        # an IPS of uz on nodes along one line (stick / beam model) drops the torsion: no incidence at all
        raise ValueError(
            f"modes_from_structure: the structural nodes are (nearly) collinear in x-y (s2/s1 = "
            f"{node_line(xy).ratio:.1e} < {COLLINEAR_TOL}); a plate spline of uz cannot recover torsion.  Use "
            "the rotation-aware spline of the case (flaap.launcher.builder.tsd_mode_funcs, i.e. the beam / "
            "plate_or_line_spline of the DLM route, which the launcher's aero_method tsd uses)")
    ms = _SplineModeSet(nodes, uz)
    funcs = [_SplineMode(ms, c) for c in range(uz.shape[1])]
    names = list(names) if names is not None else [f"mode{i + 1}" for i in range(uz.shape[1])]
    return funcs, names


# ---------------------------------------------------------------- grid utils
def _stretch(d0: float, length: float, n: int) -> np.ndarray:
    """Geometric increments with a fixed first cell; a single interval spans the extent."""
    if n <= 0:
        return np.zeros(0)
    if not np.isfinite([d0, length]).all() or d0 <= 0 or length <= 0:
        raise ValueError("TSD stretched-grid spacing and extent must be finite and positive")
    if n == 1:
        return np.array([length])
    if length <= d0:
        raise ValueError("TSD far-field extent must exceed its first grid spacing")
    if abs(n * d0 - length) < 1e-12 * length:
        return np.full(n, d0)

    def f(r):
        return d0 * (r ** n - 1) / (r - 1) - length if abs(r - 1) > 1e-12 else n * d0 - length
    lo, hi = (1.0 + 1e-10, 10.0) if n * d0 < length else (0.0, 1.0 - 1e-10)
    while f(hi) < 0:
        hi *= 2
    r = brentq(f, lo, hi)
    return d0 * r ** np.arange(n)


def _stretch_ratio(d0: float, length: float, n: int) -> float:
    """Growth ratio of the geometric increments of :func:`_stretch` (1 for a uniform grid)."""
    if n <= 1:
        return 1.0
    s = _stretch(d0, length, n)
    return float(s[1] / s[0])


def max_le_refine(n: int, growth: float = LE_GROWTH) -> float:
    """Largest ``le_refine`` ``n`` chordwise points allow (the cells then grow over the whole chord)."""
    return max(1.0, float(np.sum(growth ** np.arange(n))) / n)


def _chord_spacing(n: int, refine: float, growth: float = LE_GROWTH) -> np.ndarray:
    """``n`` chordwise cells of a unit chord whose first one is ``1 / (n refine)``: they grow by ``growth`` per cell
    up to one common size over the rest of the chord."""
    first = 1.0 / (n * refine)
    grown = first * growth ** np.arange(n)
    if grown.sum() < 1.0:
        raise ValueError(f"TSD le_refine {refine:g} is too large for {n} chordwise points: cells growing by "
                         f"{growth:g} from the leading edge do not reach the trailing edge")
    top = brentq(lambda c: np.minimum(grown, c).sum() - 1.0, first, grown[-1])
    return np.minimum(grown, top)


def _cells_for_growth(d0: float, length: float, n: int, growth, cell=None) -> int:
    """Smallest cell count ``>= n`` whose stretched increments (first cell ``d0``, total ``length``) grow by at
    most ``growth`` per cell and end in a cell of at most ``cell`` (``None``: no limit; both ``None`` keeps ``n``).
    A far field that is long compared with the wing otherwise ends in cells much larger than the wavelength of the
    unsteady waves (a 20-chord normal extent on 21 intervals ends in a 4.6-chord cell: the Q of a flat plate of
    aspect ratio 20 is 49 % off at k = 0.6 against the doublet lattice, 1-6 % with the limit)."""
    n = int(n)
    if growth is None and cell is None:
        return n
    while n < 400 and (length > d0 * n):
        r = _stretch_ratio(d0, length, n)
        if not ((growth is not None and r > growth) or (cell is not None and d0 * r ** (n - 1) > cell)):
            break
        n += 1
    return n


def _d1_faces(x):
    """(n-1, n) face difference operator d/dx."""
    n = x.size
    h = np.diff(x)
    r = np.arange(n - 1)
    return sp.csr_matrix((np.r_[-1 / h, 1 / h], (np.r_[r, r], np.r_[r, r + 1])), shape=(n - 1, n))


def _avg_faces(n):
    r = np.arange(n - 1)
    return sp.csr_matrix((np.full(2 * (n - 1), 0.5), (np.r_[r, r], np.r_[r, r + 1])), shape=(n - 1, n))


def _central(x, zero_first=False):
    """(n, n) node derivative: central inside, one-sided at the ends."""
    n = x.size
    rows, cols, vals = [], [], []
    for i in range(n):
        if i == 0:
            if zero_first:
                continue
            d = x[1] - x[0]
            rows += [0, 0]; cols += [0, 1]; vals += [-1 / d, 1 / d]   # noqa: E702
        elif i == n - 1:
            d = x[-1] - x[-2]
            rows += [i, i]; cols += [i - 1, i]; vals += [-1 / d, 1 / d]   # noqa: E702
        else:
            d = x[i + 1] - x[i - 1]
            rows += [i, i]; cols += [i - 1, i + 1]; vals += [-1 / d, 1 / d]   # noqa: E702
    return sp.csr_matrix((vals, (rows, cols)), shape=(n, n))


def _nd_order(shape, leaf: int = 40, sep_u: int = 2) -> np.ndarray:
    """Geometric nested-dissection ordering of a structured (u, y, z) grid.

    The box is bisected recursively along its longest index direction by
    separator planes (two planes thick in ``u`` because the supersonic
    backward operator reaches ``i-2``), separators ordered last.  This gives
    far less LU fill than COLAMD/MMD for the 3-D stencil.
    """
    idx = np.arange(int(np.prod(shape))).reshape(shape)
    out = []
    stack = [(0, shape[0], 0, shape[1], 0, shape[2], False)]
    # iterative post-order: (box, emitted?) ; separators are pushed so they
    # come out after both halves
    while stack:
        i0, i1, j0, j1, k0, k1, is_sep = stack.pop()
        if is_sep:
            out.append(idx[i0:i1, j0:j1, k0:k1].ravel())
            continue
        ext = [i1 - i0, j1 - j0, k1 - k0]
        n = ext[0] * ext[1] * ext[2]
        if n <= 0:
            continue
        d = int(np.argmax(ext))
        w = sep_u if d == 0 else 1
        if n <= leaf or ext[d] <= w + 2:
            out.append(idx[i0:i1, j0:j1, k0:k1].ravel())
            continue
        a = [i0, j0, k0][d] + (ext[d] - w) // 2
        lo = [i0, i1, j0, j1, k0, k1]
        hi = [i0, i1, j0, j1, k0, k1]
        sep = [i0, i1, j0, j1, k0, k1]
        lo[2 * d + 1] = a
        hi[2 * d] = a + w
        sep[2 * d], sep[2 * d + 1] = a, a + w
        # stack is LIFO: push separator first, then high, then low
        stack.append((*sep, True))
        stack.append((*hi, False))
        stack.append((*lo, False))
    return np.concatenate(out)


def _div(n, shift=0):
    """(n, n-1) node <- faces: row i = f_{i+1/2-shift} - f_{i-1/2-shift}."""
    rows, cols, vals = [], [], []
    for i in range(n):
        fp, fm = i - shift, i - 1 - shift
        if 0 <= fp <= n - 2:
            rows.append(i); cols.append(fp); vals.append(1.0)   # noqa: E702
        if 0 <= fm <= n - 2:
            rows.append(i); cols.append(fm); vals.append(-1.0)  # noqa: E702
    return sp.csr_matrix((vals, (rows, cols)), shape=(n, n - 1))


def _dual(x):
    """Dual-cell widths (half widths at the ends)."""
    v = np.empty_like(x)
    v[1:-1] = 0.5 * (x[2:] - x[:-2])
    v[0] = 0.5 * (x[1] - x[0])
    v[-1] = 0.5 * (x[-1] - x[-2])
    return v


def _blas_threads(P: int) -> int:
    """BLAS thread count for dense P x P block operations.  Small blocks gain
    nothing from many threads, and on a loaded machine an oversubscribed
    OpenBLAS pool spin-waits so badly that a 700 x 700 LU can take seconds
    instead of milliseconds.  ``FLAAP_BLAS_THREADS`` overrides."""
    import os
    env = os.environ.get("FLAAP_BLAS_THREADS")
    if env:
        return max(1, int(env))
    return int(min(os.cpu_count() or 1, 8, max(1, P // 400)))


def _block_solve(K, R, P: int, nb: int, max_bytes: float = 1.5e9):
    """:func:`_block_solve_impl` with the BLAS pool limited to
    :func:`_blas_threads` (when ``threadpoolctl`` is available)."""
    try:
        from threadpoolctl import threadpool_limits
    except ImportError:                            # pragma: no cover
        return _block_solve_impl(K, R, P, nb, max_bytes)
    with threadpool_limits(limits=_blas_threads(P), user_api="blas"):
        return _block_solve_impl(K, R, P, nb, max_bytes)


def _block_solve_impl(K, R, P: int, nb: int, max_bytes: float = 1.5e9):
    """Exact solution of ``K x = R`` for an operator that is block banded over
    ``nb`` u-planes of size ``P``: lower block bandwidth <= 2 (the i-2 entries
    come from the supersonic backward operator), upper bandwidth 1.

    Block Gaussian elimination (generalised Thomas algorithm) with LU
    (partial pivoting) of the dense diagonal blocks; the right-hand sides are
    processed during the forward sweep so only ``D_c^-1 C_c`` is stored.  If
    storing all ``nb`` dense blocks would exceed ``max_bytes`` the forward
    sweep is check-pointed every ~sqrt(nb) planes and recomputed segment by
    segment during the back substitution (about twice the work, memory
    ~2 sqrt(nb) blocks).
    """
    import scipy.linalg as sla
    K = K.tocsr()
    R = np.asarray(R)
    vec = R.ndim == 1
    R = R.reshape(K.shape[0], -1)
    dtype = np.result_type(K.dtype, R.dtype)
    slabs = [K[c * P:(c + 1) * P] for c in range(nb)]
    for c in range(nb - 2):
        if slabs[c][:, (c + 2) * P:].nnz:
            raise RuntimeError("operator is not block banded (upper bandwidth > 1)")

    def step(c, prev1, prev2):
        """Eliminate plane c given (Cp, dp) of planes c-1 and c-2."""
        slab = slabs[c]
        D = slab[:, c * P:(c + 1) * P].toarray().astype(dtype)
        d = np.array(R[c * P:(c + 1) * P], dtype=dtype)
        if c >= 1:
            A = slab[:, (c - 1) * P:c * P]
            if c >= 2:
                E = slab[:, (c - 2) * P:(c - 1) * P]
                if E.nnz:
                    d -= E @ prev2[1]
                    A = A.toarray() - E @ prev2[0]
            D -= A @ prev1[0]
            d -= A @ prev1[1]
        lu = sla.lu_factor(D, overwrite_a=True, check_finite=False)
        Cp = None
        if c + 1 < nb:
            C = slab[:, (c + 1) * P:(c + 2) * P].toarray().astype(dtype)
            Cp = sla.lu_solve(lu, C, overwrite_b=True, check_finite=False)
        return Cp, sla.lu_solve(lu, d, overwrite_b=True, check_finite=False)

    x = np.empty((nb * P, R.shape[1]), dtype)
    block_bytes = P * P * np.dtype(dtype).itemsize
    none = (None, None)
    if nb * block_bytes <= max_bytes:
        st = [None] * nb
        for c in range(nb):
            st[c] = step(c, st[c - 1] if c >= 1 else none, st[c - 2] if c >= 2 else none)
        x[(nb - 1) * P:] = st[nb - 1][1]
        for c in range(nb - 2, -1, -1):
            x[c * P:(c + 1) * P] = st[c][1] - st[c][0] @ x[(c + 1) * P:(c + 2) * P]
    else:
        seg = max(2, int(np.ceil(np.sqrt(nb))))
        starts = list(range(0, nb, seg))
        ckpt = {}
        p1 = p2 = none
        for c in range(nb):                       # forward sweep, keep check-points
            if c in starts:
                ckpt[c] = (p1, p2)
            cur = step(c, p1, p2)
            p1, p2 = cur, p1
        x[(nb - 1) * P:] = p1[1]
        for c0 in reversed(starts):               # recompute and back-substitute
            c1 = min(c0 + seg, nb)
            p1, p2 = ckpt[c0]
            st = []
            for c in range(c0, c1):
                cur = step(c, p1, p2)
                st.append(cur)
                p1, p2 = cur, p1
            for c in range(c1 - 1, c0 - 1, -1):
                if c == nb - 1:
                    continue
                Cp, dp = st[c - c0]
                x[c * P:(c + 1) * P] = dp - Cp @ x[(c + 1) * P:(c + 2) * P]
    return x[:, 0] if vec else x


class _PermLU:
    """LU of ``K[p][:, p]`` presented as a solver for ``K``."""

    def __init__(self, lu, p):
        self.lu, self.p = lu, p
        self.nnz = lu.L.nnz + lu.U.nnz

    def solve(self, b):
        b = np.asarray(b)
        x = np.empty(b.shape, np.result_type(b.dtype, self.lu.L.dtype))
        x[self.p] = self.lu.solve(np.ascontiguousarray(b[self.p]))
        return x


@dataclass
class SteadyResult:
    phi: np.ndarray            # (NU, NY, NZ) mean-flow potential
    cp: np.ndarray             # (nspan, nchord) upper-surface Cp = -2 phi_x on the wing
    x: np.ndarray              # (nspan, nchord) physical x of wing nodes
    y: np.ndarray              # (nspan,)
    mach: float
    n_supersonic: int
    converged: bool
    iterations: int
    residuals: list = field(default_factory=list)
    cp_star: float = np.nan    # TSD critical Cp
    switches: np.ndarray = None    # (N,) Murman switches the state is converged under (1 = supersonic)
    switches_held: int = 0         # points whose switch differs from a re-switch (sonic cycle, held)
    viscous: object = None         # boundary layer (tsd_viscous.ViscousResult) when the solver has one


class TSDSolver:
    """3-D frequency-domain TSD solver for a planar half wing (one trapezoid or several joined ones).

    Parameters
    ----------
    surface : flaap.geometry.Surface (root on ``y = 0``, planar) or :class:`flaap.aero.tsd_planform.JoinedWing`
    mach : free-stream Mach number (< 1)
    thickness : callable ``t(xi)`` total thickness / chord vs chord fraction
        (optionally with a ``.slope(xi)`` attribute = d(t/2)/dxi), or None
    nchord, nspan : grid nodes on the wing chord / half span
    n_up, n_down : chordwise nodes upstream / downstream of the wing
    n_out : spanwise nodes outboard of the tip
    nz : nodes in z (including z = 0)
    x_up, x_down : upstream / downstream extent in local chords
    y_out : extent outboard of the tip, z_top : height (units of root chord;
        default ``max(3, 1.5 s)`` and ``max(3, 2 s)`` with ``s`` = semispan/c_r)
    dz1 : first z spacing (root chords); default ``0.6 / nchord``
    symmetry : only 'symmetric' (half model, symmetric about y = 0)
    linear_solver : 'block' (default, exact block-banded elimination over
        u-planes) or 'splu' (SuperLU with nested dissection; slower)
    max_bytes : memory budget of the block solver's stored dense blocks;
        above it the elimination is check-pointed (~2x time)
    edge_offset : (d_le, d_te) in chordwise cells, computational position of
        the physical LE/TE (see module notes); None = plain face placement
    pml, pml_frac, pml_sigma : perfectly matched layers for kbar > 0 in the
        outer ``pml_frac`` of the upstream / outboard / top regions, with
        total imaginary stretch ``pml_sigma`` x layer thickness
    far_cell : largest outer cell (root chords) of the stretched upstream / downstream / outboard / normal grids,
        default 1.5; ``n_up``, ``n_down``, ``n_out`` and ``nz`` are raised until it holds (0 / None: the counts as
        given).  The default-size far field (aspect ratio up to ~3) is unchanged; a 10-chord semispan gets 56 instead
        of 22 normal points.  Flat plate, M 0.65, aspect ratio 20 against the doublet lattice, Q error at k = 0.4 / 0.6:
        7 / 49 % (counts fixed) -> 1.5 / 1.3 %.
    far_growth : optional largest growth ratio of the same grids (None: not limited)
    section2d : true two-dimensional section: a rectangular unswept strip (equal chords) whose spanwise ends are both
        symmetry walls (the last node lies on the wall and carries half a cell); ``nspan`` >= 2 nodes cover the
        width ``semispan``, no outboard region, and the generalised forces integrate over that width (use a unit-width
        strip for forces per unit span).  The flow is independent of y.  Flat plate against Theodorsen (M 0.01, k 0.1 /
        0.3 / 0.6): within 0.2 / 0.1 / 1.5 %.  The steady lifting far field (phi ~ 1/r Robin condition) converges
        slowly with ``z_top`` (k -> 0 lift slope 4.8 / 2.7 / 1.3 / 0.6 % low at z_top 10 / 20 / 40 / 80, M 0.65).
    root_wall : accept a wing whose root is not on y = 0 (it starts at the side of a body).  The symmetry plane of the
        solver then stands at the root section, as if the body side were a flat wall there; span positions, mode
        shapes and moments stay in the coordinates of the model.  Used for ``tsd_increment``, where only the difference
        to the flat plate solved with the same wall counts; off: the root must lie on y = 0
    viscous : optional :class:`flaap.aero.tsd_viscous.ViscousOptions`: turbulent boundary layer and wake on every strip,
        solved together with the steady flow and carried (quasi-steady) into the time-linearised problem
    """

    def __init__(self, surface: Surface, mach: float, thickness: Callable | None = None, *,
                 nchord: int = 24, nspan: int = 10, n_up: int = 12, n_down: int = 14,
                 n_out: int = 10, nz: int = 22, x_up: float = 4.0, x_down: float = 6.0,
                 y_out: float | None = None, z_top: float | None = None,
                 dz1: float | None = None, symmetry: str = "symmetric",
                 gamma: float = GAMMA, linear_solver: str = "block",
                 pivot_thresh: float = 0.1, edge_offset=(0.85, 0.15),
                 pml: bool = True, pml_frac: float = 0.4, pml_sigma: float = 1.0, le_refine: float = 1.0,
                 max_bytes: float = 1.5e9,
                 verbose: bool = False, sections=None, conservative_thickness=False, flux_scheme='murman',
                 coefficients='classic', edge_quadrature=False, far_growth=None, far_cell=1.5, section2d=False,
                 viscous=None, root_wall=False):
        if not 0.0 <= mach < 1.0:
            raise ValueError("TSDSolver requires 0 <= M < 1")
        if not np.isfinite(gamma) or gamma <= 1:
            raise ValueError("TSD gamma must exceed one")
        if sections is not None:
            if thickness is not None:
                raise ValueError("TSD: give either a thickness function or sections (flaap.aero.sections."
                                 "SectionField), not both")
            if sections.has_camber and not getattr(self, "lifting", False):
                raise ValueError("TSDSolver (symmetric mean flow) takes sections without camber; a cambered "
                                 "section needs LiftingTSDSolver")
        if symmetry != "symmetric":
            raise NotImplementedError("only the symmetric half model (y = 0 plane) is supported")
        for name, value in dict(nchord=nchord, nspan=nspan, n_up=n_up, n_down=n_down,
                                n_out=n_out, nz=nz).items():
            if not np.isfinite(value) or int(value) != value or value < 2:
                raise ValueError(f"TSD {name} must be an integer >= 2")
        nchord, nspan, n_up, n_down, n_out, nz = map(int, (nchord, nspan, n_up, n_down, n_out, nz))
        if not np.isfinite(gamma) or gamma <= 1:
            raise ValueError("TSD gamma must be finite and > 1")
        if not 0 < pml_frac < 1 or not np.isfinite(pml_sigma) or pml_sigma <= 0:
            raise ValueError("TSD requires 0 < pml_frac < 1 and finite pml_sigma > 0")
        r = np.asarray(surface.root_le, float)
        t = np.asarray(surface.tip_le, float)
        if (not np.isfinite(np.r_[r, t, surface.root_chord, surface.tip_chord]).all()
                or t[1] <= r[1] or min(surface.root_chord, surface.tip_chord) <= 0):
            raise ValueError("TSD needs finite coordinates, positive chords and a wing extending along +y")
        off = abs(r[1]) > 1e-9 * max(1.0, surface.span)
        if off and not root_wall:
            raise ValueError("TSD solver expects the wing root on the symmetry plane y = 0")
        if off and r[1] < 0:
            raise ValueError("TSD solver expects a wing on the +y side: its root lies at y < 0")
        self.y0 = float(r[1]) if off else 0.0            # y of the plane the flow is mirrored about
        if abs(t[2] - r[2]) > 1e-6 * surface.span:
            raise ValueError("TSD solver expects a planar wing (no dihedral)")
        self.surface = surface
        self.mach = float(mach)
        self.gamma = float(gamma)
        # NASA NTRS 19940028359, equations 2-6. F = -beta_x/2.
        self.coefficients = coefficients
        self.edge_quadrature = bool(edge_quadrature)
        if far_growth is not None and (not np.isfinite(far_growth) or far_growth <= 1.0):
            raise ValueError("TSD far_growth (largest cell growth ratio of the far-field grid) must be finite and > 1")
        self.far_growth = None if far_growth is None else float(far_growth)
        if far_cell is not None and (not np.isfinite(far_cell) or far_cell < 0):
            raise ValueError("TSD far_cell (largest outer cell of the far-field grid, root chords) must be finite and >= 0")
        self.far_cell = None if far_cell is None or far_cell == 0 else float(far_cell)     # 0 / None: no limit
        self.section2d = bool(section2d)
        m2 = self.mach**2
        self.beta_x = (self.gamma+1)*m2
        if coefficients == 'classic':
            self.G = self.H = 0.
        elif coefficients == 'ames':
            self.G, self.H = .5*(self.gamma-3)*m2, -(self.gamma-1)*m2
        elif coefficients == 'nlr':
            self.beta_x = (3.-(2.-self.gamma)*m2)*m2
            self.G, self.H = -.5*m2, -m2
        else:
            raise ValueError("TSD coefficients must be classic, ames or nlr")
        self.sonic_cp = -2.*(1.-m2)/self.beta_x if self.beta_x else np.nan
        if flux_scheme not in ("murman", "eo"):
            raise ValueError("TSD flux_scheme must be murman or eo")
        self.flux_scheme = flux_scheme
        self.conservative_thickness = bool(conservative_thickness)
        self.thickness = thickness
        self.sections = sections    # SectionField: replaces ``thickness`` (spanwise varying), None = off
        self.symmetry = symmetry
        if linear_solver not in ("block", "splu"):
            raise ValueError("linear_solver must be 'block' or 'splu'")
        self.linear_solver = linear_solver
        self.pivot_thresh = pivot_thresh
        self._perm = None
        self.max_bytes = float(max_bytes)
        self.pml, self.pml_frac, self.pml_sigma = bool(pml), float(pml_frac), float(pml_sigma)
        self._pml_ops = None
        self.verbose = verbose
        self.Lref = float(surface.root_chord)
        L = self.Lref
        self.s = (t[1] - r[1]) / L                       # nondim semispan
        # planform lines: y, leading edge, chord at the root, the kinks and the tip (root chords)
        self.brk_y, self.brk_a, self.brk_b = span_breaks(surface).T / L
        self.brk_y = self.brk_y - r[1] / L
        width = np.diff(self.brk_y)
        self.tan_le = np.diff(self.brk_a) / width        # per panel
        self.bp0 = np.diff(self.brk_b) / width
        lam = self.brk_b[-1]
        if self.section2d and (np.any(abs(self.brk_b - 1.0) > 1e-12) or np.any(abs(self.tan_le) > 1e-12)):
            raise ValueError("TSD section2d needs a rectangular, unswept strip (equal chords, no sweep): the section "
                             "problem is independent of y and is closed by a symmetry wall at both span ends")
        self.blend = lam if self.bp0[-1] >= 0 else min(lam, 0.5 * lam / abs(self.bp0[-1]))
        self.nchord, self.nspan = int(nchord), int(nspan)
        y_out = max(3.0, 1.5 * self.s) if y_out is None else y_out
        z_top = max(3.0, 2.0 * self.s) if z_top is None else z_top
        dz1 = 0.6 / nchord if dz1 is None else dz1
        for name, value, lower in (("x_up", x_up, 0.5 / nchord),
                                   ("x_down", x_down, 0.5 / nchord),
                                   ("y_out", y_out, 0.5 * self.s / (nspan - 0.5) if not self.section2d else 0.0),
                                   ("z_top", z_top, 0), ("dz1", dz1, 0)):
            if not np.isfinite(value) or value <= lower:
                raise ValueError(f"TSD {name} must be finite and > {lower:g} (root-chord units)")
        # computational positions of the physical LE / TE (see module notes)
        dle, dte = (0.0, 0.0) if edge_offset is None else map(float, edge_offset)
        self.edge_offset = (dle, dte)
        if self.edge_quadrature and (not np.isfinite([dle,dte]).all() or dle<-.5 or dte>.5):
            raise ValueError("edge quadrature requires wing stations inside the physical chord")
        if le_refine is None or not np.isfinite(le_refine) or le_refine < 1:
            raise ValueError("TSD le_refine (mean chordwise cell / leading-edge cell) must be finite and >= 1")
        self.le_refine = float(le_refine)
        self.cell_u = self._chord_cells()                # chordwise cell of every wing node, sum 1
        if self.le_refine == 1.0:
            self.u_le, self.u_te = -dle / self.nchord, 1.0 - dte / self.nchord
        else:
            self.u_le, self.u_te = -dle * self.cell_u[0], 1.0 - dte * self.cell_u[-1]
        self.gmap = 1.0 / (self.u_te - self.u_le)
        self._build_grid(n_up, n_down, n_out, nz, x_up, x_down, y_out, z_top, dz1)
        self._build_operators()
        self._mean = None           # SteadyResult
        self.viscous = viscous
        self._strips = None         # boundary layer of the converged mean flow
        if viscous is not None:
            from .tsd_viscous import ViscousStrips
            ViscousStrips(self, viscous, 1)      # reports a bad option before the flow is solved

    # ------------------------------------------------------------------ grid
    def _map(self, y):
        y = np.asarray(y, float)
        s, Lb = self.s, self.blend
        out = y > s * (1.0 + 1e-12)
        e = np.exp(-np.where(out, y - s, 0.0) / Lb)
        k = np.clip(np.searchsorted(self.brk_y, y, side="right") - 1, 0, self.bp0.size - 1)    # panel of the station
        y0, a0, b0, ta, tb = self.brk_y[k], self.brk_a[k], self.brk_b[k], self.tan_le[k], self.bp0[k]
        d = np.where(out, (s - y0) + Lb * (1 - e), y - y0)
        a, b = a0 + ta * d, b0 + tb * d
        ap, bp = np.where(out, ta * e, ta), np.where(out, tb * e, tb)
        # x = a + b u with the physical LE at u_le and the TE at u_te
        g, u0 = self.gmap, self.u_le
        b, bp = b * g, bp * g
        return a - b * u0, ap - bp * u0, b, bp

    def _chord_cells(self):
        """Widths of the dual cells of the wing nodes: uniform, or refined at the leading edge (``le_refine``)."""
        nc = self.nchord
        if self.le_refine == 1.0:
            self._uw = (np.arange(nc) + 0.5) / nc
            return np.full(nc, 1.0 / nc)
        c = _chord_spacing(nc, self.le_refine)
        # node spacings: the first and the last cell keep half a cell outside their node
        d = 0.5 * (c[1:] + c[:-1])
        self._uw = 0.5 * c[0] + np.r_[0.0, np.cumsum(d)]
        faces = np.r_[0.0, 0.5 * (self._uw[1:] + self._uw[:-1]), 1.0]
        return np.diff(faces)

    def _build_grid(self, n_up, n_down, n_out, nz, x_up, x_down, y_out, z_top, dz1):
        nc, ns = self.nchord, self.nspan
        du = 1.0 / nc
        uw = (np.arange(nc) + 0.5) * du if self.le_refine == 1.0 else self._uw
        d0, d1 = (du, du) if self.le_refine == 1.0 else (2 * uw[0], 2 * (1 - uw[-1]))   # cells at the two edges
        g = self.far_growth
        kinks = []
        n_up = _cells_for_growth(d0, x_up - 0.5 * d0, n_up, g, self.far_cell)
        n_down = _cells_for_growth(d1, x_down - 0.5 * d1, n_down, g, self.far_cell)
        up = -0.5 * d0 - np.cumsum(_stretch(d0, x_up - 0.5 * d0, n_up))
        dn = 1 + 0.5 * d1 + np.cumsum(_stretch(d1, x_down - 0.5 * d1, n_down))
        self.u = np.r_[up[::-1], uw, 1 + 0.5 * d1, dn]
        self.iw0 = n_up
        self.iw1 = n_up + nc - 1            # last wing node (wake starts after)
        self.n_up, self.n_down = n_up, n_down
        if self.section2d:
            # symmetry walls at y = 0 and y = s: every node is a wing node, the last one lies on the wall
            dy = self.s / (ns - 1)
            self.eta = np.arange(ns) * dy
        else:
            if self.bp0.size == 1:
                dy = self.s / (ns - 0.5)
                yw = np.arange(ns) * dy
            else:
                yw, kinks = span_nodes(self.brk_y, ns)
                dy = 2.0 * (self.s - yw[-1])
            n_out = 1 + _cells_for_growth(dy, y_out - 0.5 * dy, n_out - 1, g, self.far_cell)
            yo = self.s + 0.5 * dy + np.r_[0.0, np.cumsum(_stretch(dy, y_out - 0.5 * dy, n_out - 1))]
            self.eta = np.r_[yw, yo]
        self.dy = dy
        nz = 1 + _cells_for_growth(dz1, z_top, nz - 1, g, self.far_cell)
        self.zeta = np.r_[0.0, np.cumsum(_stretch(dz1, z_top, nz - 1))]
        self.shape = (self.u.size, self.eta.size, self.zeta.size)
        self.N = int(np.prod(self.shape))
        a, ap, b, bp = self._map(self.eta)
        if kinks:
            # the edge slopes jump on these nodes: mean over the two half cells, the weights of both the node
            # derivative and the finite-volume balance
            h = np.diff(self.eta)
            _, apf, _, bpf = self._map(0.5 * (self.eta[1:] + self.eta[:-1]))
            for j in kinks:
                w = h[j - 1] / (h[j - 1] + h[j])
                ap[j] = w * apf[j - 1] + (1 - w) * apf[j]
                bp[j] = w * bpf[j - 1] + (1 - w) * bpf[j]
        self.a, self.ap, self.b, self.bp = a, ap, b, bp
        # wing node physical coordinates (nspan, nchord)
        jw = np.arange(ns)
        self.wing_x = (a[jw, None] + b[jw, None] * uw[None, :]) * self.Lref
        self.wing_y = self.y0 + self.eta[jw] * self.Lref
        self.wing_eta = self.eta[jw] / self.s               # span fraction of the strip (0 root, 1 tip)
        self.wing_xi = np.broadcast_to((uw - self.u_le) * self.gmap, (ns, nc)).copy()
        self.te_x = (a[jw] + b[jw] * self.u_te) * self.Lref
        wy = np.full(ns, dy)
        if kinks:
            wy[1:-1] = 0.5 * (self.eta[2:ns] - self.eta[:ns - 2])
            wy[-1] = 0.5 * (self.eta[ns - 1] - self.eta[ns - 2]) + 0.5 * dy
        wy[0] = 0.5 * self.eta[1]
        if self.section2d:
            wy[-1] = 0.5 * dy                                # the wall node carries half a cell
        self.strip_width = wy * self.Lref                    # physical strip widths
        self.wing_area = (wy[:, None] * b[jw, None] / self.gmap * self.cell_u * self.Lref ** 2)

    @property
    def wing_points(self) -> np.ndarray:
        """(nspan*nchord, 2) physical (x, y) of the wing nodes (strip-major)."""
        return np.column_stack([self.wing_x.ravel(),
                                np.repeat(self.wing_y, self.nchord)])

    def grid_summary(self) -> str:
        NU, NY, NZ = self.shape
        return (f"TSD grid {NU} x {NY} x {NZ} = {self.N} nodes; wing {self.nchord} x {self.nspan}; "
                f"x/c in [{self.u[0]:.2f}, {self.u[-1]:.2f}], y/c_r <= {self.eta[-1]:.2f}, "
                f"z/c_r <= {self.zeta[-1]:.2f}, dz1 = {self.zeta[1]:.4f}")

    # ------------------------------------------------------------- operators
    def _operators(self, u, eta, zeta):
        """Finite-volume operators on the (possibly complex-stretched) grid
        coordinates ``u, eta, zeta``; the shear mapping a(y), b(y) is always
        evaluated at the real spanwise stations."""
        NU, NY, NZ = self.shape
        Iu, Iz = sp.identity(NU, format="csr"), sp.identity(NZ, format="csr")
        Iyz = sp.identity(NY * NZ, format="csr")
        Iuy = sp.identity(NU * NY, format="csr")

        def ku(A):
            return sp.kron(A, Iyz, format="csr")

        def ky(A):
            return sp.kron(Iu, sp.kron(A, Iz), format="csr")

        def kz(A):
            return sp.kron(Iuy, A, format="csr")

        o = SimpleNamespace()
        o.Du = ku(_d1_faces(u))
        o.Au = ku(_avg_faces(NU))
        o.Cu = ku(_central(u))
        o.DivU = ku(_div(NU))
        o.DivUs = ku(_div(NU, shift=1))
        Dy = ky(_d1_faces(eta))
        Ay = ky(_avg_faces(NY))
        Cy = ky(_central(eta, zero_first=True))
        DivY = ky(_div(NY))
        Dz = kz(_d1_faces(zeta))
        DivZ = kz(_div(NZ))

        Vu, Vy, Vz = _dual(u), _dual(eta), _dual(zeta)
        ap, b, bp = self.ap, self.b, self.bp
        er = self.eta
        uf = 0.5 * (u[1:] + u[:-1])
        af, apf, bf, bpf = self._map(0.5 * (er[1:] + er[:-1]))
        ones_z = np.ones(NZ)
        # u-face fields (NU-1, NY, NZ)
        S_uf = (ap[None, :] + bp[None, :] * uf[:, None])
        S_uf[:, 0] = 0.0                          # G = phi_y = 0 on the symmetry plane
        S_uf = (S_uf[:, :, None] * ones_z).ravel()
        o.b_uf = ((np.ones(NU - 1)[:, None] * b[None, :])[:, :, None] * ones_z).ravel()
        # eta-face fields (NU, NY-1, NZ)
        S_yf = ((apf[None, :] + bpf[None, :] * u[:, None])[:, :, None] * ones_z).ravel()
        b_yf = ((np.ones(NU)[:, None] * bf[None, :])[:, :, None] * ones_z).ravel()
        # node fields
        o.b_n = (np.ones(NU)[:, None, None] * b[None, :, None] * ones_z).ravel()
        o.Vfac_u = (np.ones(NU)[:, None, None] * Vy[None, :, None] * Vz[None, None, :]).ravel()
        Vfac_y = (Vu[:, None, None] * np.ones(NY)[None, :, None] * Vz[None, None, :]).ravel()
        o.Vfac_z = (Vu[:, None, None] * Vy[None, :, None] * b[None, :, None] * ones_z).ravel()
        o.vol_b = (Vu[:, None, None] * Vy[None, :, None] * Vz[None, None, :]
                   * b[None, :, None]).ravel()
        dg = sp.diags
        Lshear = -dg(o.Vfac_u) @ o.DivU @ dg(S_uf) @ (o.Au @ Cy - dg(S_uf / o.b_uf) @ o.Du)
        Ly = dg(Vfac_y) @ DivY @ (dg(b_yf) @ Dy - dg(S_yf) @ Ay @ o.Cu)
        if self.G or self.H:
            # Physical x,y derivatives at u and eta faces. Contravariant
            # fluxes are fx-S*fy and b*fy on the mapped trapezoid.
            o.xu = (dg(1./o.b_uf) @ o.Du).tocsr()
            o.yu = (o.Au @ Cy - dg(S_uf) @ o.xu).tocsr()
            o.xy = (dg(1./b_yf) @ Ay @ o.Cu).tocsr()
            o.yy = (Dy - dg(S_yf) @ o.xy).tocsr()
            o.shear_u = S_uf
            o.balance_u = (dg(o.Vfac_u) @ o.DivU).tocsr()
            o.balance_y = (dg(Vfac_y) @ DivY @ dg(b_yf)).tocsr()
        Lz = dg(o.Vfac_z) @ DivZ @ Dz
        o.Llin = (Lshear + Ly + Lz).tocsr()
        return o

    def _pml_coords(self):
        """Complex-stretched coordinates (perfectly matched layers) upstream,
        outboard and on top: x~ = x - i n sigma0 L xi^3 in the outer fraction
        ``pml_frac`` of each far-field region (n = outward direction)."""
        f, s0 = self.pml_frac, self.pml_sigma

        def layer(x, x_start, x_end):
            L = x_end - x_start
            xi = np.clip((x - x_start) / L, 0.0, None)
            return np.sign(L) * s0 * abs(L) * xi ** 3

        u = self.u.astype(complex)
        u0 = self.u[0]
        u = u - 1j * layer(self.u, (1 - f) * u0, u0)          # upstream: Im(u) grows upstream
        eta = self.eta.astype(complex)
        e1 = self.eta[-1]
        if not self.section2d:                      # a section strip ends on a symmetry wall: no outboard layer
            eta = eta - 1j * layer(self.eta, self.s + (1 - f) * (e1 - self.s), e1)
        zeta = self.zeta.astype(complex)
        z1 = self.zeta[-1]
        zeta = zeta - 1j * layer(self.zeta, (1 - f) * z1, z1)
        return u, eta, zeta

    def _unsteady_ops(self):
        if not self.pml:
            return self
        if self._pml_ops is None:
            self._pml_ops = self._operators(*self._pml_coords())
        return self._pml_ops

    def _build_operators(self):
        NU, NY, NZ = self.shape
        o = self._operators(self.u, self.eta, self.zeta)
        for k, v in vars(o).items():
            setattr(self, k, v)
        # masks
        I, J, K = np.meshgrid(np.arange(NU), np.arange(NY), np.arange(NZ), indexing="ij")
        self._I, self._J, self._K = I.ravel(), J.ravel(), K.ravel()
        interior = (I > 0) & (I < NU - 1) & (J < NY - 1) & (K < NZ - 1)
        if self.section2d:                          # the wall node is a finite-volume (half cell) node
            interior = (I > 0) & (I < NU - 1) & (K < NZ - 1)
        self.interior = interior.ravel()
        wing = np.zeros((NU, NY), bool)
        wing[self.iw0:self.iw1 + 1, :self.nspan] = True
        self.wing2d = wing
        wake = np.zeros((NU, NY), bool)
        wake[self.iw1 + 1:, :self.nspan] = True
        self.wake2d = wake
        # wing nodes on z = 0, flattened index arrays (nspan, nchord)
        jj, mm = np.meshgrid(np.arange(self.nspan), np.arange(self.nchord), indexing="ij")
        self.wing_idx = ((self.iw0 + mm) * NY + jj) * NZ
        # typical FV diagonal magnitude for boundary-row scaling
        d = np.abs(self.Llin.diagonal())
        self.bc_scale = float(np.median(d[self.interior & (d > 0)]))

    def _solve(self, K, rhs):
        """Solve ``K x = rhs`` (rhs (N,) or (N, nrhs)) for a grid operator.

        ``linear_solver='block'`` (default): exact block-banded Gaussian
        elimination over the chordwise u-planes (see :func:`_block_solve`),
        dense LAPACK kernels.  ``'splu'``: SuperLU with a geometric
        nested-dissection ordering (slower: scipy's SuperLU has no
        optimised BLAS, 3-D fill is large).
        """
        if self.linear_solver == "block":
            P = self.shape[1] * self.shape[2]
            return _block_solve(K, rhs, P, self.shape[0], self.max_bytes)
        if self._perm is None:
            self._perm = _nd_order(self.shape)
        p = self._perm
        Kp = K.tocsc()[p][:, p].tocsc()
        lu = spla.splu(Kp, permc_spec="NATURAL", diag_pivot_thresh=self.pivot_thresh,
                       options=dict(SymmetricMode=True))
        return _PermLU(lu, p).solve(rhs)

    def _node(self, i, j, k):
        NU, NY, NZ = self.shape
        return (np.asarray(i) * NY + np.asarray(j)) * NZ + np.asarray(k)

    def _bc_rows(self, kbar: float, antisym: bool):
        """Boundary-condition rows (sparse) and mask of rows they own."""
        NU, NY, NZ = self.shape
        if self.pml and kbar > 0:      # far-field rows in the stretched coordinates
            u, eta, zeta = self._pml_coords()
        else:
            u, eta, zeta = self.u, self.eta, self.zeta
        sc = self.bc_scale
        I, J, K = self._I, self._J, self._K
        owned = ~self.interior
        rows, cols, vals = [], [], []

        def add(r, c, v):
            rows.append(np.atleast_1d(r)); cols.append(np.atleast_1d(c))   # noqa: E702
            vals.append(np.broadcast_to(np.asarray(v, complex), np.atleast_1d(r).shape))

        done = np.zeros(self.N, bool)
        # z = 0 plane rows for the antisymmetric problem
        if antisym:
            on0 = (K == 0) & ~done
            wake0 = on0 & self.wake2d[I, J]
            off0 = on0 & ~self.wing2d[I, J] & ~self.wake2d[I, J]
            n = np.where(off0)[0]
            add(n, n, sc)
            n = np.where(wake0)[0]
            jn = J[n]
            # recursive form of phi(x) = phi_TE exp(-i kbar (x - x_te)): couples
            # only neighbouring u-planes (keeps the operator block-tridiagonal)
            ph = np.exp(-1j * kbar * self.b[jn] * (u[I[n]] - u[I[n] - 1]))
            add(n, n, sc)
            add(n, self._node(I[n] - 1, jn, 0), -sc * ph)
            done |= off0 | wake0
            owned = owned | off0 | wake0
        # upstream: phi = 0
        n = np.where((I == 0) & ~done)[0]
        add(n, n, sc)
        done[n] = True
        # downstream: phi_x + i kbar phi = 0
        n = np.where((I == NU - 1) & ~done)[0]
        h = (u[-1] - u[-2]) * self.b[J[n]]
        m = self._node(NU - 2, J[n], K[n])
        add(n, n, sc * (1 + 0.5j * kbar * h))
        add(n, m, sc * (-1 + 0.5j * kbar * h))
        done[n] = True
        # top: d phi/dz + phi z / r^2 = 0
        n = np.where((K == NZ - 1) & ~done)[0]
        hz = zeta[-1] - zeta[-2]
        r2 = (eta[J[n]] ** 2 if not self.section2d else 0.0) + zeta[-1] ** 2
        add(n, n, sc * (1 + hz * zeta[-1] / r2))
        add(n, self._node(I[n], J[n], NZ - 2), -sc * np.ones(n.size))
        done[n] = True
        # outboard: d phi/dy + phi y / r^2 = 0
        n = np.where((J == NY - 1) & ~done & (not self.section2d))[0]
        hy = eta[-1] - eta[-2]
        r2 = eta[-1] ** 2 + zeta[K[n]] ** 2
        add(n, n, sc * (1 + hy * eta[-1] / r2))
        add(n, self._node(I[n], NY - 2, K[n]), -sc * np.ones(n.size))
        done[n] = True
        assert np.all(done[owned])
        B = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                          shape=(self.N, self.N))
        fv = ~owned
        return B, fv

    def _switched_div(self, mu):
        """Murman fully conservative switched divergence ``DivU_sw``."""
        NU, NY, NZ = self.shape
        mu3 = mu.reshape(self.shape)
        mus = np.zeros_like(mu3)
        mus[1:] = mu3[:-1]
        return (sp.diags(1.0 - mu) @ self.DivU + sp.diags(mus.ravel()) @ self.DivUs).tocsr()

    # ---------------------------------------------------------------- steady
    def _thickness_slope(self, xi):
        if self.sections is not None:
            xi = np.asarray(xi, float)
            # section files: slope averaged over the node cell (aero.sections, "Averaged slopes of section files")
            return self.sections.thickness_slope(xi, self.wing_eta.reshape((-1,) + (1,) * (xi.ndim - 1)),
                                                 h=self.cell_u * self.gmap)
        t = self.thickness
        if t is None:
            return np.zeros_like(xi)
        if hasattr(t, "slope"):
            return np.asarray(t.slope(xi), float)
        h = 1e-6
        return 0.25 * (np.asarray(t(xi + h)) - np.asarray(t(xi - h))) / h

    def _thickness_rhs(self):
        """FV boundary integral of the symmetric thickness source over z=0.

        The nose can be in the dual cell just upstream of the lifting nodes.
        Apply that cell's jump to the symmetric field too. For a closed
        section the strip source must telescope to zero, even at a round LE.
        """
        rhs = np.zeros(self.N)
        ids = self.wing_idx.ravel()
        if not self.conservative_thickness:
            rhs[ids] = self.Vfac_z[ids] * self._thickness_slope(self.wing_xi).ravel()
            return rhs
        if self.sections is None and self.thickness is None:
            return rhs
        faces = .5*(self.u[1:] + self.u[:-1])
        if faces[0] > self.u_le or faces[-1] < self.u_te:
            raise ValueError("TSD far field intersects the section. Increase n_up or n_down.")
        xi = np.clip((faces-self.u_le)*self.gmap, 0., 1.)
        if self.sections is not None:
            x = np.broadcast_to(xi, (self.nspan, len(xi)))
            thickness = self.sections.thickness(x, self.wing_eta[:, None])
        else:
            thickness = np.broadcast_to(self.thickness(xi), (self.nspan, len(xi)))
        slopes = .5 * np.diff(thickness,axis=1) / (np.diff(faces)*self.gmap)
        indices = self._node(np.arange(1,len(self.u)-1)[None,:], np.arange(self.nspan)[:,None], 0)
        rhs[indices] = self.Vfac_z[indices] * slopes
        return rhs

    def _span_flux(self, phi):
        """Additional quadratic terms in the steady finite-volume balance."""
        if not (self.G or self.H):
            return 0.
        x, y = self.xu @ phi, self.yu @ phi
        return (self.balance_u @ (self.G*y*y - self.H*self.shear_u*x*y)
                + self.balance_y @ (self.H*(self.xy @ phi)*(self.yy @ phi)))

    def _linear_spatial(self, phi, ops=None):
        """Linear spatial terms and exact derivative of the span flux.

        Differentiate the real base flow on the physical grid. Stretch
        only the perturbation derivatives and flux integrals in the PML.
        """
        o = self if ops is None else ops
        if not (self.G or self.H):
            return o.Llin
        x, y = self.xu @ phi, self.yu @ phi
        du = (sp.diags(2*self.G*y - self.H*o.shear_u*x) @ o.yu
              - sp.diags(self.H*o.shear_u*y) @ o.xu)
        dy = self.H*(sp.diags(self.xy @ phi) @ o.yy + sp.diags(self.yy @ phi) @ o.xy)
        return o.Llin + o.balance_u @ du + o.balance_y @ dy

    def _flux_divergence(self, p, mu):
        """Conservative x flux and its exact tangent, before the face gradient.

        For concave F split at the sonic maximum. Only the decreasing
        part uses the upstream stencil. Both branches are C1 at sonic speed.
        """
        F, Af = self._flux(p)
        if self.flux_scheme == "murman":
            div = self._switched_div(mu)
            return div @ F, div, Af
        neg = Af < 0
        if not np.any(neg):
            return self.DivU @ F, self.DivU, Af
        dec = np.zeros_like(p)
        dec[neg] = -.5 * Af[neg]**2 / self.beta_x
        shift = self.DivUs - self.DivU
        div = self.DivU + shift @ sp.diags(neg.astype(float))
        return self.DivU @ F + shift @ dec, div, Af

    def _unsteady_x(self, phi0, stored, o, kbar):
        p = (self.Du @ phi0) / self.b_uf
        _, div, Af = self._flux_divergence(p, self._mean_switches(stored, phi0))
        adv = self.DivU if self.flux_scheme == "eo" else div
        return sp.diags(o.Vfac_u) @ (div @ sp.diags(Af / o.b_uf) @ o.Du
                - 2j*kbar*self.mach**2 * (adv @ o.Au))

    def _flux(self, p):
        a = 1. - self.mach**2
        return a*p - .5*self.beta_x*p*p, a - self.beta_x*p

    def _node_A(self, phi):
        px = (self.Cu @ phi) / self.b_n
        return 1 - self.mach**2 - self.beta_x*px

    @staticmethod
    def _validate_steady_inputs(tol, maxiter, ptc_maxiter, ptc_cfl0):
        if not np.isfinite(tol) or not 0 < tol < 1:
            raise ValueError("TSD steady tol must be finite and between 0 and 1")
        for name, count in (("maxiter", maxiter), ("ptc_maxiter", ptc_maxiter)):
            if not np.isfinite(count) or int(count) != count or count < 0:
                raise ValueError(f"TSD {name} must be a nonnegative integer")
        if not np.isfinite(ptc_cfl0) or ptc_cfl0 <= 0:
            raise ValueError("TSD ptc_cfl0 must be finite and positive")

    def steady(self, tol: float = 1e-9, maxiter: int = 40, verbose: bool | None = None,
               freeze_after: int = 25, ptc: bool = True, ptc_maxiter: int = 150,
               ptc_cfl0: float = 100.0) -> SteadyResult:
        """Nonlinear steady thickness flow, with pseudo-transient recovery if Newton fails."""
        self._validate_steady_inputs(tol, maxiter, ptc_maxiter, ptc_cfl0)
        verbose = self.verbose if verbose is None else verbose
        B, fv = self._bc_rows(0.0, antisym=False)
        B = B.real.tocsr()
        Pfv = sp.diags(fv.astype(float))
        rhs = self._thickness_rhs()
        phi = np.zeros(self.N)
        interior = self.interior

        def parts(phi, mu):
            p = (self.Du @ phi) / self.b_uf
            dF, Dsw, Af = self._flux_divergence(p, mu)
            R = fv * (self.Vfac_u * dF + self.Llin @ phi + self._span_flux(phi)) + B @ phi - fv * rhs
            return R, Dsw, Af

        def switches(phi):
            return ((self._node_A(phi) < 0) & interior).astype(float)

        mu = switches(phi)
        R, Dsw, Af = parts(phi, mu)
        res0 = max(np.linalg.norm(rhs), 1e-300)
        hist = [np.linalg.norm(R) / res0]
        converged = hist[-1] < tol
        it = 0
        t0 = time.perf_counter()
        seen = set()                     # switch sets a converged state was reached under
        held = [0]

        def recheck(phi, mu, R, Dsw, Af):
            """Re-switch a state converged under ``mu`` -> (mu, R, Dsw, Af, rel, ok); a sonic cycle is
            accepted with the differing switches held (see SONIC_HOLD_MIN)."""
            mu2 = switches(phi)
            n = int(np.abs(mu2 - mu).sum())
            key = _switch_key(mu)
            cycle = key in seen or _switch_key(mu2) in seen
            seen.add(key)
            if n == 0 or (cycle and n <= _hold_limit(mu)):
                if n:
                    held[0] = n
                    R2, _, _ = parts(phi, mu2)
                    if verbose:
                        say(verbose, f"  TSD steady: sonic switch cycle, {n} point(s) held at their converged switch "
                                     f"(re-switched residual {np.linalg.norm(R2) / res0:.2e})")
                return mu, R, Dsw, Af, np.linalg.norm(R) / res0, True
            R2, D2, A2 = parts(phi, mu2)
            return mu2, R2, D2, A2, np.linalg.norm(R2) / res0, False

        while not converged and it < maxiter:
            it += 1
            Jx = sp.diags(self.Vfac_u) @ Dsw @ sp.diags(Af / self.b_uf) @ self.Du
            Jm = (Pfv @ (Jx + self._linear_spatial(phi)) + B).tocsc()
            dphi = self._solve(Jm, -R)
            # back-tracking on the residual (switches recomputed unless frozen)
            lam, rn_old = 1.0, np.linalg.norm(R)
            for _ in range(8):
                trial = phi + lam * dphi
                mu_t = mu if (it > freeze_after or hist[-1] < SWITCH_FREEZE_RES) else switches(trial)
                Rt, Dt, At = parts(trial, mu_t)
                if np.linalg.norm(Rt) < rn_old or lam < 0.05:
                    break
                lam *= 0.5
            phi, mu, R, Dsw, Af = trial, mu_t, Rt, Dt, At
            hist.append(np.linalg.norm(R) / res0)
            if verbose:
                say(verbose, f"  TSD steady it {it:2d}: |R|/|R0| = {hist[-1]:.3e}  lam = {lam:.3f}  "
                             f"supersonic = {int(mu.sum())}  ({time.perf_counter() - t0:.1f} s)")
            converged = hist[-1] < tol
            if converged:
                # A frozen Newton residual is not enough: the switches must agree
                # with the state (or hold a confirmed sonic cycle).
                mu, R, Dsw, Af, hist[-1], converged = recheck(phi, mu, R, Dsw, Af)
        if not converged and ptc:
            if verbose:
                say(verbose, f"  TSD steady: Newton failed ({hist[-1]:.3e}); pseudo-transient recovery")
            # Restart from rest: continuation from a misplaced sharp shock can
            # destabilise the first pseudo-time steps.
            phi = np.zeros(self.N)
            mu = switches(phi)
            R, Dsw, Af = parts(phi, mu)
            hist.append(np.linalg.norm(R) / res0)
            p0 = len(hist) - 1
            cfl, frozen = float(ptc_cfl0), False
            for _ in range(ptc_maxiter):
                it += 1
                Jx = sp.diags(self.Vfac_u) @ Dsw @ sp.diags(Af / self.b_uf) @ self.Du
                Jm = (Pfv @ (Jx + self._linear_spatial(phi)) + B).tocsc()
                diag = Jm.diagonal()
                sign = np.sign(np.median(diag[fv])) or -1.0
                floor = 1e-8 * np.abs(diag[fv]).max()
                diag = np.where(fv, np.where(sign * diag > floor, diag, sign * floor), 0.0)
                old = np.linalg.norm(R)
                for _ in range(6):
                    step = self._solve(Jm + sp.diags(diag / cfl), -R)
                    trial = phi + step
                    trial_mu = mu if frozen else switches(trial)
                    Rt, Dt, At = parts(trial, trial_mu)
                    rn = np.linalg.norm(Rt)
                    if rn < 3 * old or cfl <= 1e-3:
                        break
                    cfl *= .2
                phi, mu, R, Dsw, Af = trial, trial_mu, Rt, Dt, At
                hist.append(rn / res0)
                cfl = float(np.clip(cfl * np.clip(old / max(rn, 1e-300), .3, 4), 1e-3, 1e12))
                frozen = frozen or hist[-1] < SWITCH_FREEZE_RES or _ptc_stalled(hist[p0:])
                converged = hist[-1] < tol
                if converged:
                    mu, R, Dsw, Af, hist[-1], converged = recheck(phi, mu, R, Dsw, Af)
                    frozen = converged
                if verbose:
                    say(verbose, f"  TSD PTC it {it}: relative residual={hist[-1]:.3e}, CFL={cfl:.3e}")
                if converged or not np.isfinite(hist[-1]):
                    break
                if _ptc_diverging(hist[p0:]):
                    if verbose:
                        say(verbose, f"  TSD PTC: the residual grew for {PTC_DIVERGE_STEPS} steps "
                                     f"(|R|/|R0| = {hist[-1]:.3e}); stopped, not converged")
                    break
        layer = None
        if self.viscous is not None and np.isfinite(phi).all():
            phi, (mu,), held[0], layer, converged, its, h = self._viscous_steady(phi, False, verbose)
            it += its
            hist += h
        phi3 = phi.reshape(self.shape)
        px = ((self.Cu @ phi) / self.b_n).reshape(self.shape)
        cp = -2 * px[self.iw0:self.iw1 + 1, :self.nspan, 0].T
        res = SteadyResult(phi3, cp, self.wing_x.copy(), self.wing_y.copy(), self.mach,
                           int(mu.sum()), bool(converged), it, hist,
                           self.sonic_cp,
                           switches=mu.copy(), switches_held=held[0], viscous=layer)
        self._mean = res
        return res

    def _viscous_steady(self, X, two, verbose):
        """Couple the boundary layer to the inviscid solution ``X`` (``two``: upper and lower fields)."""
        from .tsd_viscous import solve_steady
        X, mus, held, strips, _, converged, it, hist = solve_steady(self, self.viscous, X, two, verbose, say)
        self._strips = strips
        return X, mus, held, strips.result, converged, it, hist

    @property
    def mean_flow(self) -> SteadyResult:
        if self._mean is None:
            if (self.viscous is None and self.thickness is None
                    and (self.sections is None or not self.sections.has_thickness)):
                z = np.zeros(self.shape)
                self._mean = SteadyResult(z, np.zeros((self.nspan, self.nchord)), self.wing_x.copy(),
                                          self.wing_y.copy(), self.mach, 0, True, 0, [],
                                          self.sonic_cp if self.mach > 0 else np.nan)
            else:
                self.steady()
        return self._mean

    # -------------------------------------------------------------- unsteady
    def require_converged_mean_flow(self):
        """Never linearise an unconverged or non-finite nonlinear base state."""
        st = self.mean_flow
        fields = [st.phi, st.cp, st.residuals]
        if hasattr(st, "phi_lower"):
            fields.extend([st.phi_lower, st.cp_lower])
        if not st.converged or not all(np.isfinite(x).all() for x in fields):
            residual = st.residuals[-1] if st.residuals else float("nan")
            if st.viscous is not None:
                raise UnconvergedFlow(f"TSD flow with boundary layer is not converged (residual {residual:.3e}). At a "
                                   "strong shock the flow separates and a steady solution may not exist. Lower the "
                                   "incidence or the Mach number, or leave out tsd_reynolds to see the inviscid flow.",
                                   field_name="tsd_reynolds")
            murman = self.flux_scheme == "murman" and self.mach >= 0.9
            other = ("Near Mach 1 the Engquist-Osher flux converges where Murman-Cole switching does not." if murman else
                     "Check the grid, the incidence, the thickness and the Mach number, or raise the iteration limits "
                     "tsd_maxiter / tsd_ptc_maxiter; at a strong shock a sweep of the incidence from a lower angle also "
                     "helps.")
            raise UnconvergedFlow(f"The transonic mean flow did not converge ({st.iterations} iteration"
                               f"{'' if st.iterations == 1 else 's'}, relative residual {residual:.1e}), so there is no "
                               f"result. {other}",
                               field_name="tsd_flux_scheme" if murman else "tsd_maxiter",
                               hint="tsd_flux_scheme eo" if murman else None)
        return st

    def _mean_switches(self, stored, phi0):
        """Switches the mean flow converged under (held sonic-cycle points included); rebuilt from the
        state only when none were stored (trivial mean flow)."""
        if stored is not None and np.shape(stored) == (self.N,):
            return np.asarray(stored, float)
        return ((self._node_A(phi0) < 0) & self.interior).astype(float)

    def unsteady_matrix(self, kbar: float):
        """Assembled time-linearised (antisymmetric) operator at ``kbar``;
        returns (K, fv) where ``fv`` marks finite-volume rows."""
        if not np.isfinite(kbar) or kbar < 0:
            raise ValueError("TSD kbar must be finite and nonnegative")
        phi0 = self.require_converged_mean_flow().phi.ravel()
        M2 = self.mach ** 2
        B, fv = self._bc_rows(kbar, antisym=True)
        o = self._unsteady_ops() if kbar > 0 else self
        X = self._unsteady_x(phi0, self.mean_flow.switches, o, kbar)
        Kmat = sp.diags(fv.astype(float)) @ (X + self._linear_spatial(phi0, o) + sp.diags(M2 * kbar ** 2 * o.vol_b)) + B
        Kmat = Kmat.tocsr()
        Kmat.eliminate_zeros()
        return Kmat, fv

    def _eval_modes(self, h_funcs, x, y):
        H, HX = [], []
        for f in h_funcs:
            h, hx = f(x, y)
            H.append(np.broadcast_to(np.asarray(h, float), np.shape(x)))
            HX.append(np.broadcast_to(np.asarray(hx, float), np.shape(x)))
        return np.stack(H, -1), np.stack(HX, -1)

    def solve_normalwash(self, kbar: float, w: np.ndarray) -> np.ndarray:
        """Solve the antisymmetric problem for wing normalwash ``w/U``
        (nspan*nchord, nrhs) complex; returns phi (N, nrhs)."""
        Kmat, fv = self.unsteady_matrix(kbar)
        w = np.asarray(w, complex).reshape(self.nspan * self.nchord, -1)
        rhs = np.zeros((self.N, w.shape[1]), complex)
        idx = self.wing_idx.ravel()
        rhs[idx] = self.Vfac_z[idx, None] * w
        rhs *= fv[:, None]
        t0 = time.perf_counter()
        if self.viscous is not None:
            phi = self._viscous_unsteady(Kmat, fv, rhs, False, kbar)
        else:
            phi = self._solve(Kmat, rhs)
            self._check_unsteady_solution(Kmat, phi, rhs, kbar)
        if self.verbose:
            say(self.verbose, f"  TSD unsteady solve kbar={kbar:.4f}: {time.perf_counter() - t0:.2f} s "
                              f"({w.shape[1]} rhs)")
        return phi

    def _viscous_unsteady(self, matrix, fv, rhs, two, kbar):
        from .tsd_viscous import solve_unsteady
        solution = solve_unsteady(self, self._strips, matrix, fv, rhs, two)
        self._accept_unsteady(solution, self._strips.last_residual, kbar)
        return solution

    def _check_unsteady_solution(self, matrix, solution, rhs, kbar):
        """Residual check per RHS, so a large mode cannot hide a failed small one."""
        residual = np.linalg.norm(matrix @ solution - rhs, axis=0)
        self._accept_unsteady(solution, residual / np.maximum(np.linalg.norm(rhs, axis=0), 1e-300), kbar)

    def _accept_unsteady(self, solution, relative, kbar):
        self.last_linear_residual = float(np.max(relative))
        if not np.isfinite(solution).all() or not np.isfinite(relative).all() or np.any(relative > 1e-7):
            raise RuntimeError(f"TSD unsteady linear solve failed at kbar={kbar:g}: "
                               f"max relative RHS residual={self.last_linear_residual:.3e}")

    def _surface_phi(self, phi):
        """Upper-surface potential on z = 0 along wing+wake rows: (NU, nspan, nrhs)."""
        NU, NY, NZ = self.shape
        return phi.reshape(NU, NY, NZ, -1)[:, :self.nspan, 0, :]

    def dcp_from_phi(self, kbar, phi):
        """Pressure jump ``dCp = 4 (phi_x + i kbar phi)`` at the wing nodes,
        (nspan, nchord, nrhs)."""
        ps = self._surface_phi(phi)
        u = self.u
        i = np.arange(self.iw0, self.iw1 + 1)
        dphidu = (ps[i + 1] - ps[i - 1]) / (u[i + 1] - u[i - 1])[:, None, None]
        b = self.b[:self.nspan][None, :, None]
        dcp = 4 * (dphidu / b + 1j * kbar * ps[i])
        return np.transpose(dcp, (1, 0, 2))

    def phi_te(self, kbar, phi):
        """Trailing-edge upper potential per strip (nspan, nrhs): the last wing
        node value convected to the TE, ``phi_last exp(-i kbar b (u_te - u_last))``."""
        ps = self._surface_phi(phi)
        d = self.u_te - self.u[self.iw1]
        return ps[self.iw1] * np.exp(-1j * kbar * self.b[:self.nspan] * d)[:, None]

    def unsteady(self, k: float, bref: float, h_func, return_phi: bool = False):
        """Pressure jump for one mode (or a list of modes).

        ``h_func(x, y) -> (h, dh/dx)`` at physical wing points.  Returns
        ``dCp`` with shape (nspan, nchord) (or (nspan, nchord, nm) for a list).
        """
        if not np.isfinite(bref) or bref <= 0:
            raise ValueError("TSD bref must be finite and positive")
        single = callable(h_func)
        funcs = [h_func] if single else list(h_func)
        kbar = float(k) * self.Lref / bref
        H, HX = self._eval_modes(funcs, self.wing_x, self.wing_y[:, None] * np.ones(self.nchord))
        w = HX + 1j * (kbar / self.Lref) * H
        phi = self.solve_normalwash(kbar, w.reshape(-1, len(funcs)))
        dcp = self.dcp_from_phi(kbar, phi)
        out = dcp[..., 0] if single else dcp
        return (out, phi) if return_phi else out

    def unsteady_surfaces(self, k, bref, h_func):
        """Complex upper and lower surface Cp per unit motion, in native wing order."""
        jump = self.unsteady(k, bref, h_func)
        upper = getattr(self, "_upper_cp", None)
        if upper is None:
            upper = -0.5 * jump
        elif callable(h_func):
            upper = upper[..., 0]
        return upper, upper + jump

    def generalized_forces(self, k: float, bref: float, mode_funcs, gust: bool = False,
                           x_gust0: float | None = None, integration: str = "parts", *, resultants=False, induced=None):
        """GAF matrix ``Q`` (nm, nm) [+ gust column] and dCp (nspan, nchord, nm[+1]).

        ``Q_ij = int int h_i dCp_j dA`` over the half wing (physical units,
        same convention as :class:`flaap.aero.gaf.AeroModel`).
        """
        if not np.isfinite(bref) or bref <= 0:
            raise ValueError("TSD bref must be finite and positive")
        if integration not in ("parts", "direct"):
            raise ValueError("TSD integration must be 'parts' or 'direct'")
        funcs = list(mode_funcs)
        nm = len(funcs)
        kbar = float(k) * self.Lref / bref
        ns, nc = self.nspan, self.nchord
        Y = self.wing_y[:, None] * np.ones(nc)
        H, HX = self._eval_modes(funcs, self.wing_x, Y)          # (ns, nc, nm)
        W = HX + 1j * (kbar / self.Lref) * H
        cols = [W.reshape(-1, nm)]
        if gust:
            # default gust time origin: the most upstream point of the planform LE (as the DLM gust column and
            # the launcher, mesh corners min); wing_x.min() is half a cell aft of it (audit A3/U2)
            x0 = float(span_breaks(self.surface)[:, 1].min()) if x_gust0 is None else x_gust0
            cols.append((-np.exp(-1j * (kbar / self.Lref) * (self.wing_x - x0))).reshape(-1, 1))
        if induced is not None:
            # Additional normalwash excitations share the factorization with the
            # true modes. They are not displacement test functions in Q.
            extra = np.asarray(induced, complex)
            if extra.ndim != 2 or extra.shape[0] != ns*nc or not np.isfinite(extra).all():
                raise ValueError("Invalid induced normalwash on the TSD grid")
            cols.append(extra)
        phi = self.solve_normalwash(kbar, np.hstack(cols))
        dcp = self.dcp_from_phi(kbar, phi)                       # (ns, nc, nrhs)
        if resultants:
            # Three additional TEST functions only. No new excitation or solve.
            one = np.ones_like(Y)
            H = np.dstack((H, one, self.wing_x, Y))
            HX = np.dstack((HX, 0*one, one, 0*one))
        if integration == "direct":
            Qall = np.einsum("jmi,jmr->ir", H * self.wing_area[..., None], dcp)
        else:
            ps = self._surface_phi(phi)[self.iw0:self.iw1 + 1]          # (nc, ns, nrhs)
            Qall = self._integrate_jump(kbar, funcs, np.transpose(ps, (1, 0, 2)), self.phi_te(kbar, phi),
                                        wing=(H, HX), resultants=resultants).sum(0)
        outputs = Qall[:nm, :nm], Qall[:nm, nm] if gust else None, dcp
        return (*outputs, Qall[nm:]) if resultants else outputs

    def _integrate_jump(self, kbar, funcs, ps, pte, wing=None, resultants=False):
        """``int int h dCp dA`` per strip by parts, (ns, nm[+3], nrhs), from half the potential jump at the wing
        nodes ``ps`` (ns, nc, nrhs) and at the trailing edge ``pte`` (ns, nrhs).  ``wing``: the mode values and
        slopes at the wing nodes when they are known already."""
        ns, nc = self.nspan, self.nchord
        H, HX = self._eval_modes(funcs, self.wing_x, self.wing_y[:, None] * np.ones(nc)) if wing is None else wing
        Hte, HXte = self._eval_modes(funcs, self.te_x, self.wing_y)   # (ns, nm)
        if resultants:
            Hte = np.column_stack((Hte, np.ones(ns), self.te_x, self.wing_y))
            HXte = np.column_stack((HXte, np.zeros(ns), np.ones(ns), np.zeros(ns)))
        cell = self.cell_u
        dx = (self.b[:ns] * self.Lref)[:, None] * cell            # physical dx
        wts = np.ones(nc)
        wts[-1] = (self.u_te - (1.0 - cell[-1])) / cell[-1]          # cell cut at the TE
        if self.edge_quadrature:
            # Piecewise linear integrand from zero jump at LE to the
            # convected TE value. End nodes need unequal half intervals.
            tail = (self.u_te - self.u[self.iw1])/cell[-1]
            wts[0] = .5*(self.u[self.iw0+1]-self.u_le)/cell[0]
            wts[-1] = .5*(self.u[self.iw1]-self.u[self.iw1-1])/cell[-1] + .5*tail
        G = (HX - 1j * (kbar / self.Lref) * H) * (dx * wts)[..., None]  # (ns, nc, nm)
        per_strip = 4 * self.Lref * (Hte[:, :, None] * pte[:, None, :]
                         - np.einsum("jmi,jmr->jir", G, ps))         # (ns, nm, nrhs)
        if self.edge_quadrature:
            end = (HXte - 1j * (kbar/self.Lref)*Hte) * (.5*tail*dx[:, -1:])
            per_strip -= 4*self.Lref*end[:, :, None]*pte[:, None, :]
        return self.strip_width[:, None, None] * per_strip

    def cp_lower_upper(self, kbar, phi):
        """Unsteady upper-surface Cp1 = -dCp/2 at the wing nodes."""
        return -0.5 * self.dcp_from_phi(kbar, phi)


# ---------------------------------------------------------------- GAF table
def tsd_gaf_table(surface: Surface, mach: float, kvals, bref: float, mode_funcs,
                  names: Sequence[str] | None = None, thickness: Callable | None = None,
                  solver: TSDSolver | None = None, gust: bool = False,
                  x_gust0: float | None = None, keep_cp: bool = True,
                  verbose: bool = False, steady_options: dict | None = None, sections=None, resultants=False, **grid_kw):
    """Tabulate TSD generalized aerodynamic forces as a :class:`GAFTable`.

    The steady thickness mean flow is computed once (if ``thickness`` is
    given), then for each ``k`` one block elimination of the time-linearised
    operator serves all modes (multiple right-hand sides).  ``cp`` holds dCp on the TSD wing grid (nk, nspan*nchord, nm).
    """
    from .gaf import GAFTable
    kvals = np.atleast_1d(np.asarray(kvals, float))
    if (kvals.ndim != 1 or not kvals.size or not np.isfinite(kvals).all()
            or np.any(kvals < 0) or np.any(np.diff(kvals) <= 0)):
        raise ValueError("TSD kvals must be a nonempty, finite, strictly increasing nonnegative vector")
    if not np.isfinite(bref) or bref <= 0:
        raise ValueError("TSD bref must be finite and positive")
    funcs = list(mode_funcs)
    nm = len(funcs)
    names = list(names) if names is not None else [f"mode{i + 1}" for i in range(nm)]
    if not nm or len(names) != nm or len(set(names)) != nm:
        raise ValueError("TSD needs at least one mode and one unique name per mode function")
    if solver is None:
        solver = TSDSolver(surface, mach, thickness, verbose=verbose, sections=sections, **grid_kw)
    elif not np.isclose(solver.mach, mach, rtol=0, atol=1e-12):
        raise ValueError("TSD solver Mach number does not match the requested GAF table")
    elif not (span_breaks(solver.surface).shape == span_breaks(surface).shape
              and np.allclose(span_breaks(solver.surface), span_breaks(surface), rtol=1e-12, atol=1e-12)
              and np.allclose(np.r_[solver.surface.root_le[2], solver.surface.tip_le[2]],
                              np.r_[surface.root_le[2], surface.tip_le[2]], rtol=1e-12, atol=1e-12)):
        raise ValueError("TSD solver geometry does not match the requested GAF table surface")
    if solver._mean is None:
        t0 = time.perf_counter()
        st = solver.steady(verbose=verbose, **(steady_options or {}))
        if verbose:
            say(verbose, f"  TSD mean flow: {st.iterations} it, converged={st.converged}, "
                         f"supersonic pts={st.n_supersonic}, {time.perf_counter() - t0:.1f} s")
    solver.require_converged_mean_flow()
    nw = solver.nspan * solver.nchord
    Q = np.zeros((kvals.size, nm, nm), complex)
    Qg = np.zeros((kvals.size, nm), complex) if gust else None
    cp = np.zeros((kvals.size, nw, nm), complex) if keep_cp else None
    cpg = np.zeros((kvals.size, nw), complex) if (keep_cp and gust) else None
    upper = []
    integrated = []
    linear_residuals = []
    for i, k in enumerate(kvals):
        t0 = time.perf_counter()
        q, qg, dcp, *extra = solver.generalized_forces(k, bref, funcs, gust=gust, x_gust0=x_gust0,
                                                       resultants=resultants)
        if resultants:
            integrated.append(extra[0])
        linear_residuals.append(solver.last_linear_residual)
        if not all(np.isfinite(a).all() for a in (q, dcp) + ((qg,) if gust else ())):
            raise RuntimeError(f"TSD produced non-finite aerodynamic forces/pressures at k={k:g}")
        Q[i] = q
        if gust:
            Qg[i] = qg
        if keep_cp:
            up = getattr(solver, "_upper_cp", None)
            upper.append((-0.5*dcp if up is None else up).reshape(nw, -1))
            cp[i] = dcp[..., :nm].reshape(nw, nm)
            if gust:
                cpg[i] = dcp[..., nm].reshape(nw)
        if verbose:
            say(verbose, f"  TSD GAF k={k:.4f} done ({time.perf_counter() - t0:.1f} s)")
    tab = GAFTable(kvals, Q, Qg, mach, bref, names, cp, cpg)
    if resultants:
        tab.integrated = np.stack(integrated)
    if keep_cp:
        tab.tsd_cp_upper = np.stack(upper)
    tab.tsd_solver = solver
    tab.tsd_linear_residuals = np.asarray(linear_residuals)
    return tab
