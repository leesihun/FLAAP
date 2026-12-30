"""Generalized aerodynamic forces (port of ``calculation.f90``).

For a set of "aero modes" (structural modes splined to the boxes, rigid
body modes, control-surface rotations) the generalized aerodynamic force
matrix at reduced frequency ``k = w b / U`` is::

    W(k)   = dh/dx + i (k / b) h            (normalwash at 3/4-chord, w/U)
    dCp(k) = D(k)^-1 W(k)                   (box pressure jumps)
    Q(k)   = H_f^T diag(A) dCp(k)           (generalized forces / q)

so that the aerodynamic generalized force on mode ``i`` is ``q Q_ij eta_j``.
Gust: for a vertical gust ``w_g = W_g exp(i w (t - (x - x_0)/U))`` the
equivalent normalwash column is ``-cos(gamma) exp(-i k (x - x_0) / b)``
per unit ``W_g / U`` (exactly the Fortran ``gwash`` with the gust
reference at the trailing edge replaced by an arbitrary ``x_0``).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from scipy.interpolate import CubicSpline, PPoly

from ..geometry import AeroMesh
from .dlm import DLM, hold_plane_boxes, plane_boxes, still_plane_boxes


@dataclass
class AeroModes:
    """Mode shapes evaluated on the aero mesh."""

    h_c: np.ndarray       # (N,nm) normal displacement at collocation points
    hx_c: np.ndarray      # (N,nm) slope at collocation points
    h_f: np.ndarray       # (N,nm) normal displacement at force points
    names: list[str] = field(default_factory=list)

    @property
    def nm(self) -> int:
        return self.h_c.shape[1]

    def __add__(self, other: "AeroModes") -> "AeroModes":
        return AeroModes(np.hstack([self.h_c, other.h_c]), np.hstack([self.hx_c, other.hx_c]),
                         np.hstack([self.h_f, other.h_f]), self.names + other.names)

    def select(self, idx) -> "AeroModes":
        idx = list(np.atleast_1d(idx))
        return AeroModes(self.h_c[:, idx], self.hx_c[:, idx], self.h_f[:, idx],
                         [self.names[i] for i in idx] if self.names else [])

    @classmethod
    def from_spline(cls, spline, shapes, names=None):
        hc, hx, hf = spline.modal(shapes)
        nm = shapes.shape[-1]
        return cls(hc, hx, hf, list(names) if names else [f"mode{i + 1}" for i in range(nm)])


def rigid_aero_modes(mesh: AeroMesh, x_ref: float, kinds=("plunge", "pitch"), y_ref=0.0,
                     bref: float = 1.0) -> AeroModes:
    """Rigid / trim-parameter aero modes.

    * ``plunge``  h = 1 (up)
    * ``pitch``   h = -(x - x_ref) (nose up; at k = 0 identical to ``alpha``)
    * ``roll``    h = (y - y_ref) (right wing up)
    * ``alpha``   angle of attack without displacement, w/U = -1
    * ``pitch_rate``  non-dimensional q_hat = Q b_ref / U: w/U = -(x - x_ref) q_hat / b_ref
    * ``roll_rate``   non-dimensional p_hat = P b_ref / U: w/U = (y - y_ref) p_hat / b_ref

    Lateral-directional (they load only boxes whose normal has a y component, ``n_y != 0``: fins, dihedral,
    V-tails; a planar wing in the x-y plane gives exactly zero):

    * ``sway``    rigid translation +y (to the right), h = n_y
    * ``yaw``     rotation about the z axis (up) through ``x_ref``, right-handed about +z: positive = NOSE
      LEFT, h = (x - x_ref) n_y; at k = 0 identical to ``beta``
    * ``beta``    sideslip angle without displacement, positive = wind from the right (nose left of the
      relative wind, v = U beta along +y), w/U = n_y
    * ``yaw_rate``    non-dimensional r_hat = R b_ref / U (R in the sense of ``yaw``): w/U = (x - x_ref) n_y
      r_hat / b_ref

    Rate, ``alpha`` and ``beta`` modes have no displacement (``h = 0``), so their
    normalwash is independent of k (quasi-steady parameters for trim).
    """
    nz = mesh.normal[:, 2]
    ny = mesh.normal[:, 1]
    xc, yc, zc = mesh.colloc[:, 0], mesh.colloc[:, 1], mesh.colloc[:, 2]
    xf, yf, zf = mesh.force_point[:, 0], mesh.force_point[:, 1], mesh.force_point[:, 2]
    zero = np.zeros(mesh.n)
    cols = {"c": [], "x": [], "f": []}
    for k in kinds:
        if k == "plunge":
            hc, hx, hf = nz.copy(), zero, nz.copy()
        elif k == "pitch":
            hc, hx, hf = -(xc - x_ref) * nz, -nz, -(xf - x_ref) * nz
        elif k == "roll":
            hc = (yc - y_ref) * nz - zc * ny
            hx = zero
            hf = (yf - y_ref) * nz - zf * ny
        elif k == "alpha":
            hc, hx, hf = zero, -nz, zero
        elif k == "pitch_rate":
            hc, hx, hf = zero, -(xc - x_ref) * nz / bref, zero
        elif k == "roll_rate":
            hc, hx, hf = zero, ((yc - y_ref) * nz - zc * ny) / bref, zero
        elif k == "sway":
            hc, hx, hf = ny.copy(), zero, ny.copy()
        elif k == "yaw":
            hc, hx, hf = (xc - x_ref) * ny, ny.copy(), (xf - x_ref) * ny
        elif k == "beta":
            hc, hx, hf = zero, ny.copy(), zero
        elif k == "yaw_rate":
            hc, hx, hf = zero, (xc - x_ref) * ny / bref, zero
        else:
            raise ValueError(k)
        cols["c"].append(hc)
        cols["x"].append(hx)
        cols["f"].append(hf)
    return AeroModes(np.array(cols["c"]).T, np.array(cols["x"]).T, np.array(cols["f"]).T, list(kinds))


def jig_normalwash(mesh: AeroMesh):
    """Steady normalwash ``w/U`` (N,) of the jig shape (incidence + twist - mean-line slope), or None when the
    mesh is flat (``mesh.jig_slope`` absent or all zero).

    Same convention as the ``alpha`` column of :func:`rigid_aero_modes` (``w/U = -alpha n_z``), so the
    zero-incidence pressure of the jig shape is ``dcp0 = solve(D0, jig_normalwash(mesh))`` and the total
    steady normalwash is ``w = jig + alpha * w_alpha + ...``.  The slope is a rotation of each section about
    the surface's own span axis, so there is no cos(dihedral) factor: ``w/U = -jig_slope`` on a wing, a
    V-tail or a fin alike.  ``mesh.jig_slope`` is already the rotation along the box normal (the config's
    "LE up" angles times ``Surface.jig_sign``, -1 on a left wing drawn towards -y); on a fin built
    root-bottom (normal -y) positive "toe" = LE to the left acts like positive sideslip.  Body plates are
    flat (their slope is zero).  The slope is taken at the mesh's own control points: 3/4 of the box chord,
    or ``panel_control`` of a zona7 panel mesh (:func:`flaap.aero.supersonic_panel.panel_mesh` re-evaluates
    the mean-line slope there, :func:`flaap.geometry.jig_slope_at`)."""
    js = getattr(mesh, "jig_slope", None)
    if js is None:
        return None
    js = np.asarray(js, float)
    if js.shape != (mesh.n,) or not np.any(js):
        return None
    return -js


def control_aero_mode(mesh: AeroMesh, name: str, hinge_axis: str = "streamwise") -> AeroModes:
    """Rigid rotation of a control surface (TE down positive, 1 rad of the control input).

    Each box turns by ``gain`` x the input (``mesh.control_gain``; linked parts of one control, e.g.
    ruddervators or left/right ailerons, carry their own gain and sign).  ``hinge_axis``:

    * ``streamwise`` - the deflection is a rotation about a spanwise axis through the local hinge point,
      i.e. the streamwise slope of the surface is the deflection angle (classic DLM / AESURF practice);
    * ``hinge`` - rotation about the (swept) hinge line itself: the normal displacement is the
      distance normal to the hinge line, so slope and displacement scale with cos(hinge sweep).
    """
    xh = mesh.control[name]
    on = np.isfinite(xh)
    g = np.where(on, mesh.control_gain.get(name, on.astype(float)), 0.0)
    if hinge_axis == "hinge":
        g = g * np.where(on, mesh.control_cos_sweep.get(name, on.astype(float)), 0.0)
    elif hinge_axis != "streamwise":
        raise ValueError(f"control hinge_axis must be 'streamwise' or 'hinge', got {hinge_axis!r}")
    hc = np.where(on, -(mesh.colloc[:, 0] - np.nan_to_num(xh)), 0.0) * g
    hx = np.where(on, -1.0, 0.0) * g
    hf = np.where(on, -(mesh.force_point[:, 0] - np.nan_to_num(xh)), 0.0) * g
    # boxes straddling the hinge would need partial treatment; boxes are
    # assigned wholly by their centre (Nastran AESURF convention).
    return AeroModes(hc[:, None], hx[:, None], hf[:, None], [name])


def gaf_spline(k, Q) -> PPoly:
    """Cubic spline of tabulated generalized forces ``Q`` (first axis: ``k``) over the reduced frequency.

    A harmonic force obeys ``Q(-k) = conj Q(k)``.  With ``k[0] = 0`` the spline goes through the mirrored table as well, so
    the real part starts with zero slope and the imaginary part with zero curvature.  A plain cubic spline leaves a small
    slope of Re Q at 0; a free-flying model divides by ``k^2`` there, and the load factor of a held elevator came out up to
    5 % wrong.  Elements whose real part leaves its k = 0 value nearly in proportion to k (the lift deficiency of
    two-dimensional flow, a true kink at 0) keep the plain spline."""
    k = np.asarray(k, float)
    Q = np.asarray(Q)
    plain = CubicSpline(k, Q, axis=0)
    if k.size < 2 or k[0] != 0.0:
        return plain
    even = CubicSpline(np.r_[-k[:0:-1], k], np.concatenate([np.conj(Q[:0:-1]), Q]), axis=0)
    c = even.c[:, -(k.size - 1):]
    if k.size > 2:
        d1, d2 = (Q[1] - Q[0]).real, (Q[2] - Q[0]).real
        with np.errstate(all="ignore"):
            p = np.log(d1 / d2) / np.log(k[1] / k[2])
        kink = (d1 * d2 > 0) & np.isfinite(p) & (p < 1.5)
        c = np.where(kink, plain.c, c)
    return PPoly(c, k, extrapolate=True)


@dataclass
class GAFTable:
    """Tabulated GAFs ``Q(k)``, gust columns ``Qg(k)`` and pressures."""

    k: np.ndarray            # (nk,)
    Q: np.ndarray            # (nk,nm,nm)
    Qg: np.ndarray | None    # (nk,nm)
    mach: float
    bref: float
    names: list[str]
    cp: np.ndarray | None = None    # (nk,N,nm)  box dCp per unit mode amplitude
    cpg: np.ndarray | None = None   # (nk,N)
    sectional: bool = False         # two-dimensional sections (strip theory): Q ~ k ln k at k -> 0, no slope dQ/dk(0)

    # Below the first tabulated k0 > 0 the GAFs are extrapolated with the symmetry Q(-k) = conj Q(k) of a
    # real system: the real part even in k, the imaginary part odd (Im Q(k) = Im Q(k0) k / k0, zero at k = 0).
    # The real part is Re Q(k) = Re Q(k0) + d0 (|k|^p - k0^p) / (p k0^(p-1)), value and slope d0 = Re Q'(k0)
    # matched at k0, with a local power p per element from the slopes at the first two table points,
    # p = 1 + ln(d1/d0) / ln(k1/k0) clipped to [1, 2] (2 when the slopes differ in sign).  p -> 1 is the
    # 2-D lift-deficiency behaviour (Theodorsen F(k) ~ 1 - pi k / 2), p -> 2 the smooth 3-D finite-wing one.
    # Error of Re Q(0) for a table starting at k0 = 0.05 (core_fixes study, element alpha-alpha): 2-D
    # Theodorsen 0.7 % (clamp Q(k < k0) = Q(k0), the old behaviour: 8.6 %; even quadratic: 4.7 %); DLM
    # rectangular wings of aspect ratio 2 / 6 / 20: 0.01 / 0.2 / 0.5 %.  Above the last k the cubic is
    # extrapolated; the flutter solvers flag roots beyond the table (FlutterResult.k_valid,
    # flutter.tracking_warnings).
    LOW_K_WARN = 0.5             # interp below LOW_K_WARN * k0 raises one FlaapWarning per table ...
    LOW_K_FIRST = 0.01           # ... when k0 > LOW_K_FIRST (as preflight CFG-KLIST-002); k0 = 1e-4 stays silent

    def _splines(self):
        if not hasattr(self, "_spl"):
            self._spl = gaf_spline(self.k, self.Q)
            self._splg = None if self.Qg is None else gaf_spline(self.k, self.Qg)
            self._dspl = self._spl.derivative()
            self._dsplg = None if self._splg is None else self._splg.derivative()

    def _low_k(self, k: float, deriv: bool = False):
        """Extrapolation below k0 = k[0] > 0 (see the class comment); ``deriv``: dQ/dk instead."""
        k0, k1 = float(self.k[0]), float(self.k[1])
        out = []
        ak = abs(k)
        for spl, dspl in ((self._spl, self._dspl), (self._splg, self._dsplg)):
            if spl is None:
                out.append(None)
                continue
            q0, d0, d1 = spl(k0), dspl(k0).real, dspl(k1).real
            with np.errstate(all="ignore"):
                p = 1.0 + np.log(d1 / d0) / math.log(k1 / k0)
            p = np.where((d0 * d1 > 0) & np.isfinite(p), np.clip(p, 1.0, 2.0), 2.0)
            if deriv:
                out.append(d0 * (ak / k0) ** (p - 1.0) * math.copysign(1.0, k) + 1j * q0.imag / k0)
            else:
                out.append(q0.real + d0 * (ak ** p - k0 ** p) / (p * k0 ** (p - 1.0)) + 1j * q0.imag * (k / k0))
        if (not deriv and k0 > self.LOW_K_FIRST and abs(k) < self.LOW_K_WARN * k0
                and not getattr(self, "_warned_low", False)):
            self._warned_low = True
            from ..notices import warn
            warn(f"GAFs used at k = {abs(k):.3g}, below the first tabulated k = {k0:.4g}: extrapolated (real part "
                 "even in k with a local power law, imaginary part odd); include k = 0 in k_list for divergence and "
                 "low-frequency roots", stacklevel=3)
        return out

    def interp(self, k: float):
        """Cubic interpolation of Q (and Qg) at reduced frequency ``k``; below the first tabulated k > 0 the
        symmetric extrapolation of :meth:`_low_k`."""
        k = float(k)
        if self.k.size == 1:
            return self.Q[0], (None if self.Qg is None else self.Qg[0])
        self._splines()
        if k < self.k[0]:
            if self.k[0] > 0:
                Q, Qg = self._low_k(k)
                return Q, Qg
            k = float(self.k[0])
        Q = self._spl(k)
        Qg = None if self._splg is None else self._splg(k)
        return Q, Qg

    def derivative(self, k: float) -> np.ndarray:
        """``dQ/dk`` at reduced frequency ``k``: the derivative of the interpolant of :meth:`interp` (zero for a
        single-k table and below a first tabulated k = 0)."""
        k = float(k)
        if self.k.size == 1:
            return np.zeros_like(self.Q[0])
        self._splines()
        if k < self.k[0]:
            return self._low_k(k, deriv=True)[0] if self.k[0] > 0 else np.zeros_like(self.Q[0])
        return self._dspl(k)

    def subset(self, idx) -> "GAFTable":
        idx = list(np.atleast_1d(idx))
        return GAFTable(self.k, self.Q[:, idx][:, :, idx],
                        None if self.Qg is None else self.Qg[:, idx], self.mach, self.bref,
                        [self.names[i] for i in idx],
                        None if self.cp is None else self.cp[:, :, idx], self.cpg, self.sectional)

    def motion_only(self) -> "GAFTable":
        """The same table without gust column and pressures (for trial fits)."""
        return GAFTable(self.k, self.Q, None, self.mach, self.bref, list(self.names), sectional=self.sectional)

    def save(self, path: str):
        np.savez(path, k=self.k, Q=self.Q, Qg=self.Qg if self.Qg is not None else np.zeros(0),
                 mach=self.mach, bref=self.bref, names=np.array(self.names))

    @classmethod
    def load(cls, path: str) -> "GAFTable":
        d = np.load(path, allow_pickle=False)
        Qg = d["Qg"] if d["Qg"].size else None
        return cls(d["k"], d["Q"], Qg, float(d["mach"]), float(d["bref"]), list(d["names"]))

    def write_text(self, path: str):
        """Human-readable dump similar to the Fortran Q output."""
        with open(path, "w") as f:
            f.write(f"# FLAAP GAF table  M={self.mach}  bref={self.bref}  nm={len(self.names)}\n")
            f.write("# modes: " + " ".join(self.names) + "\n")
            for i, k in enumerate(self.k):
                f.write(f"k = {k:.6f}\n")
                for r in range(self.Q.shape[1]):
                    f.write(" ".join(f"{v.real:14.6e}{v.imag:+14.6e}j" for v in self.Q[i, r]) + "\n")
                if self.Qg is not None:
                    f.write("gust: " + " ".join(f"{v.real:14.6e}{v.imag:+14.6e}j" for v in self.Qg[i]) + "\n")


def gust_origin(mesh) -> float:
    """x of the gust reference point (the gust front is there at t = 0; every box sees the gust delayed by
    (x - x0) / U): ``mesh.gust_x0`` when the case sets it (config ``gust_x0``, or the deck's GUST X0), else the
    most upstream box corner."""
    x0 = getattr(mesh, "gust_x0", None)
    return float(mesh.corners[:, :, 0].min()) if x0 is None else float(x0)


class AeroModel:
    """DLM aerodynamics attached to a set of aero modes."""

    def __init__(self, mesh: AeroMesh, modes: AeroModes, mach: float, bref: float,
                 x_gust0: float | None = None, dlm: DLM | None = None,
                 aic_provider=None, twin=None):
        self.mesh = mesh
        self.modes = modes
        self.mach = mach
        self.bref = bref
        self.x_gust0 = gust_origin(mesh) if x_gust0 is None else x_gust0
        self.dlm = dlm if (dlm is not None or aic_provider is not None) else DLM(mesh, mach)
        # optional alternative aerodynamic operator: function k -> D(k) (e.g. TSD-corrected)
        self.aic_provider = aic_provider
        # optional: function symmetry -> (k -> D(k)) of the same boxes with another symmetry condition (default DLM)
        self._twin = twin
        # optional steady AIC correction (flaap.aero.aic_correction.AICCorrection): D(k) -> D_corr(k)
        self.correction = None
        if AeroModel.correction_factory is not None:   # set by flaap.launcher.aero_db around a zona7 table build
            self.correction = AeroModel.correction_factory(self)

    # model -> correction (or None) for every AeroModel built while it is set (None: no correction)
    correction_factory = None

    def aic(self, k: float) -> np.ndarray:
        D = self.computed_aic(k)
        if self.correction is not None:
            return self.correction.apply(D, k)
        return D

    def computed_aic(self, k: float) -> np.ndarray:
        """Influence matrix without the ``correction``."""
        return hold_plane_boxes(self.aic_provider(k) if self.aic_provider is not None else self.dlm.aic(k, self.bref),
                                self.mesh)

    def twin(self, symmetry: str):
        """``(mesh, k -> D(k))`` of the same boxes under another ``symmetry`` condition, without correction."""
        import copy
        m = copy.copy(self.mesh)
        m.symmetry = symmetry
        if self._twin is not None:
            f = self._twin(m)
        else:
            dlm = DLM(m, self.mach)
            f = lambda k: dlm.aic(k, self.bref)                                         # noqa: E731
        return m, lambda k: hold_plane_boxes(f(k), m)

    def _plain(self):
        """This model without its correction (the columns that ``correction.columns`` leaves out)."""
        import copy
        m = self.__dict__.get("_plain_model")
        if m is None:
            m = copy.copy(self)
            m.correction = m._lu0 = None
            self._plain_model = m
        return m

    def normalwash(self, k: float) -> np.ndarray:
        return still_plane_boxes(self.modes.hx_c + 1j * (k / self.bref) * self.modes.h_c, self.mesh)

    def gust_normalwash(self, k: float) -> np.ndarray:
        x = self.mesh.colloc[:, 0]
        g = getattr(self.mesh, "gust_dir", None)       # gust_direction other than vertical (flaap.gust_shapes)
        if g is not None:
            from ..gust_shapes import effective_direction
            ng = self.mesh.normal @ effective_direction(g, getattr(self.mesh, "symmetry", "none"))
            return still_plane_boxes(-ng * np.exp(-1j * (k / self.bref) * (x - self.x_gust0)), self.mesh)
        return -np.cos(self.mesh.gamma) * np.exp(-1j * (k / self.bref) * (x - self.x_gust0))

    def _check_finite(self, what: str, A, k: float):
        """Raise FloatingPointError naming the surfaces of the non-finite rows of ``A`` (N x ...) at ``k``."""
        bad = ~np.isfinite(A)
        if not bad.any():
            return
        rows = np.unique(np.nonzero(bad)[0])
        sid = getattr(self.mesh, "surface_id", None)
        names = [getattr(s, "name", f"surface{i + 1}") for i, s in enumerate(getattr(self.mesh, "surfaces", []))]
        where = sorted({names[int(sid[r])] if sid is not None and int(sid[r]) < len(names) else f"box {r}"
                        for r in rows})
        raise FloatingPointError(f"non-finite {what} at k = {k:g} (mach {self.mach:g}): {int(bad.sum())} entries "
                                 f"in the rows of {len(rows)} boxes on {', '.join(where)}; check the mesh "
                                 "(coplanar surfaces with a collocation point on another surface's box edge "
                                 "line, degenerate boxes)")

    #: reciprocal 1-norm condition number below which the influence matrix counts as singular (well-posed
    #: DLM / panel meshes stay far above it; a surface cancelled by its own mirror image gives ~1e-19)
    RCOND_MIN = 1e-13

    def _solve_checked(self, D, rhs, k: float):
        """``D^-1 rhs`` by LU, raising ``np.linalg.LinAlgError`` when ``D`` is numerically singular (LAPACK
        reciprocal condition estimate, O(N^2) after the factorisation), with the likely cause."""
        from scipy.linalg import get_lapack_funcs, lu_factor, lu_solve
        lu, piv = lu_factor(D, check_finite=False)
        gecon, = get_lapack_funcs(("gecon",), (lu,))
        rcond, _ = gecon(lu, float(np.abs(D).sum(axis=0).max()), norm="1")
        if rcond > self.RCOND_MIN:
            return lu_solve((lu, piv), rhs, check_finite=False)
        rows = np.abs(D).sum(axis=1)
        weak = np.nonzero(rows <= 1e-10 * rows.max())[0]
        sid = getattr(self.mesh, "surface_id", None)
        names = [getattr(s, "name", f"surface{i + 1}") for i, s in enumerate(getattr(self.mesh, "surfaces", []))]
        where = sorted({names[int(sid[r])] if sid is not None and int(sid[r]) < len(names) else f"box {r}"
                        for r in weak})
        sym = getattr(self.mesh, "symmetry", "none")
        if where:
            cause = (f"the rows of {len(weak)} boxes on {', '.join(where)} vanish: "
                     "these boxes induce no normalwash on themselves (degenerate or zero-area boxes, a surface "
                     "on its own mirror image)")
        else:
            cause = ("likely coincident or overlapping surfaces (two boxes at the same place), or a surface lying "
                     "on its own mirror image (y = 0 plane with symmetry " + str(sym) + ")")
        raise np.linalg.LinAlgError(f"singular aerodynamic influence matrix at k = {k:g} (mach {self.mach:g}): "
                                    f"reciprocal condition number {rcond:.1e}; {cause}")

    def solve(self, k: float, gust: bool = True):
        part = self.correction is not None and self.correction.columns is not None
        D = self.computed_aic(k) if part else self.aic(k)
        self._check_finite("aerodynamic influence matrix", D, k)
        W = self.normalwash(k)
        rhs = np.hstack([W, self.gust_normalwash(k)[:, None]]) if gust else W
        if part:                                        # corrected matrix for some columns only
            on = self.correction.corrected_columns(self.modes.names, rhs.shape[1])
            cp = np.empty(rhs.shape, complex)
            if on.any():
                cp[:, on] = self._solve_checked(self.correction.apply(D, k), rhs[:, on], k)
            if not on.all():
                cp[:, ~on] = self._plain()._solve_checked(D, rhs[:, ~on], k)
        else:
            cp = self._solve_checked(D, rhs, k)
        self._check_finite("pressures", cp, k)
        HA = self.modes.h_f * self.mesh.area[:, None]
        Qall = HA.T @ cp
        # half models (symmetry): generalized forces refer to the modelled half only
        if gust:
            return Qall[:, :-1], Qall[:, -1], cp[:, :-1], cp[:, -1]
        return Qall, None, cp, None

    def table(self, kvals, gust: bool = True, keep_cp: bool = True, verbose=False) -> GAFTable:
        kvals = np.atleast_1d(np.asarray(kvals, float))
        nm = self.modes.nm
        Q = np.zeros((kvals.size, nm, nm), complex)
        Qg = np.zeros((kvals.size, nm), complex) if gust else None
        cp = np.zeros((kvals.size, self.mesh.n, nm), complex) if keep_cp else None
        cpg = np.zeros((kvals.size, self.mesh.n), complex) if (keep_cp and gust) else None
        for i, k in enumerate(kvals):
            q, qg, c, cg = self.solve(k, gust)
            Q[i] = q
            if gust:
                Qg[i] = qg
            if keep_cp:
                cp[i] = c
                if gust:
                    cpg[i] = cg
            if verbose:
                print(f"  GAF k={k:.4f} done")
        tab = GAFTable(kvals, Q, Qg, self.mach, self.bref, list(self.modes.names), cp, cpg)
        note = centreline_cp_note(self.mesh)
        if note:
            tab.cp_note = note           # written into the cp.txt header (runner.write_cp)
        return tab


def _box_surfaces(mesh, rows) -> str:
    """Names of the surfaces the boxes ``rows`` belong to."""
    sid = getattr(mesh, "surface_id", None)
    names = [getattr(s, "name", f"surface{i + 1}") for i, s in enumerate(getattr(mesh, "surfaces", []))]
    return ", ".join(sorted({names[int(sid[r])] if sid is not None and int(sid[r]) < len(names) else "?" for r in rows}))


def centreline_cp_note(mesh) -> str | None:
    """cp.txt convention note for a half model with boxes in the symmetry plane y = 0 (a centreline fin).

    Such a box is its own mirror image: under ``antisymmetric`` the image doubles its influence, so the solved
    dCp is half the physical pressure jump while ``Q = H^T A dCp`` is the force on the modelled half (half the
    full-model value, as for every other box).  Under ``symmetric`` it carries nothing (:func:`dlm.plane_boxes`)."""
    still = plane_boxes(mesh)
    if still.size:
        return (f"{still.size} boxes ({_box_surfaces(mesh, still)}) lie in the symmetry plane y = 0: they carry no load "
                "in symmetric motion (dCp = 0).")
    if getattr(mesh, "symmetry", "none") != "antisymmetric":
        return None
    cy = np.abs(np.asarray(mesh.corners)[:, :, 1])
    scale = float(np.ptp(np.asarray(mesh.corners).reshape(-1, 3), axis=0).max()) or 1.0
    on = np.nonzero(cy.max(axis=1) <= 1e-9 * scale)[0]
    if on.size == 0:
        return None
    return (f"{on.size} boxes ({_box_surfaces(mesh, on)}) lie in the symmetry plane y = 0: in this antisymmetric half "
            "model each is its own mirror image and carries half of its load, so their dCp below is HALF the "
            "physical pressure jump (Q and loads refer to the modelled half).")


def default_k_list(kmax: float = 2.0, n: int = 16) -> np.ndarray:
    """Reduced frequencies clustered at low k (good for RFA and PK)."""
    t = np.linspace(0, 1, n)
    return kmax * t ** 1.6
