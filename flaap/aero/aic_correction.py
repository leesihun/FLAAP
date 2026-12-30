"""Steady correction (weighting) of the doublet-lattice aerodynamic influence matrix.

The DLM of FLAAP solves ``D(k) dCp = w`` (``w`` = normalwash / U on the box 3/4-chord points, ``dCp`` the
box pressure jumps).  Linear potential theory misses thickness, shocks and viscous effects; when a better
*steady* answer is known (wind-tunnel pressures, a CFD / TSD solution) the AIC can be corrected so that the
DLM reproduces it at k = 0, and the correction is carried to k > 0.  Three corrections are implemented, all
expressed as a modified influence matrix ``D_corr(k)`` (so every right-hand side - elastic modes, control
columns, the gust column and the jig normalwash - is treated by the same operator):

``pressure``  (post-multiplying the pressures, Giesing-Kalman-Rodden "premultiplying" correction; Nastran /
              OptiStruct ``WKK``, which "pre-multiplies the aerodynamic forces"): ``dCp_corr = W dCp``,
              i.e. ``D_corr(k) = D(k) W^-1``.  Every pressure, of every column and at every k, is scaled.
``downwash``  (weighting of the normalwash, Giesing-Kalman-Rodden "postmultiplying" correction; the
              diagonal ``WT`` of Silva, Mello & Azevedo): ``dCp_corr = D(k)^-1 W w``, i.e.
              ``D_corr(k) = W^-1 D(k)``.
``additive``  (Thormann's iSKEM idea / the additive steady correction of Dimitriadis et al.): only the k = 0
              part of the kernel is corrected and carried unchanged to every k,
              ``D_corr(k) = D(k) + (W^-1 - I) D(0)``.  At k = 0 it equals ``downwash``; for k > 0 only the
              steady increment is added, the frequency-dependent part of the kernel is the DLM one.

The diagonal factors ``W`` follow from a steady target for a unit pitch (alpha) of the planform (box
normalwash ``-cos(dihedral)``, nose-up positive), given either

* per box (``level box``): the target dCp per radian on every box.  ``pressure``: ``W_i = dCp_t,i /
  dCp_c,i``; ``downwash``/``additive``: ``W_i = (D0 dCp_t)_i / w_i`` (``dCp_c = D0^-1 w``).  Exact at k = 0
  unless a factor hits a limit.  Boxes whose computed pressure (or normalwash) is below ``tol`` x the largest
  one (trailing-edge boxes, fins in a symmetric alpha) are not corrected (factor 1) and counted;
* per strip (``level strip``): the sectional lift slope ``cl_alpha`` and the centre of pressure ``x_cp``
  (chord fraction) or ``cm_alpha`` (about the strip quarter chord) of every strip.  The box factors are the
  minimum weighted change ``W = I + diag(eps)`` that reproduces the strip lift and moment (Giesing, Kalman &
  Rodden 1976, eqs. 20-22 with the weights ``T_p = |A {1}|`` (eq. 23) / ``T_w = |{1}^T A|`` (eq. 34)); near-zero
  boxes need no special treatment because their columns carry no weight.  Factors outside
  ``[w_min, w_max]`` are set to the limit and the rest is solved again (eqs. 55-60), repeated until none
  violates; a limited solution no longer meets the target exactly (reported).

With bodies (``bodyN``) the matrix is that of the wing boxes in the presence of the bodies (``wing_operator`` of the
wing-body models: body unknowns eliminated) and the computed loading is that of wing and bodies at the same incidence,
so the target must be the loading of the wing with the body.  The bodies themselves are not corrected; they see the
corrected wing pressures.  Strips that lie in a body (``inside``), fully or partly, keep the factor 1.

Sources (read for this implementation): J. P. Giesing, T. P. Kalman, W. P. Rodden, NASA CR-144967 (1976)
pp. 4-23; W. Silva, O. Mello, J. Azevedo, COBEM2003-1607 p. 4 eqs. 15-17; G. Dimitriadis et al., J. Aircraft
2024 (doi 10.2514/1.C038024) p. 2 eqs. 11-12; M. Thormann, DLRK 2009 paper 121224 p. 2 eq. 5; Altair
OptiStruct DMI help (WKK / W2GJ / FA2J); N. Nguyen, J. Xiong, NASA 20205011495 p. 4 eq. 23 (e/c = cm_a/cl_a).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

METHODS = ("pressure", "downwash", "additive")
LEVELS = ("box", "strip")


# ----------------------------------------------------------------- geometry helpers
def alpha_normalwash(mesh) -> np.ndarray:
    """Box normalwash ``w/U`` of a unit nose-up pitch (1 rad) of the planform: ``-cos(dihedral)``."""
    return -np.cos(np.asarray(mesh.gamma, float))


#: motions a target loading may belong to besides a mode / control of the case, with the unit of its values
MOTIONS = {"pitch": "rad of angle of attack", "sideslip": "rad of sideslip"}


def motion_normalwash(mesh, motion: str, k: float = 0.0, bref: float = 1.0, x_ref: float = 0.0) -> np.ndarray:
    """``w/U`` (complex) of the harmonic unit pitch (nose up) or sideslip (wind from the right) of the wing about
    ``x = x_ref``; at k = 0 the unit angle of attack / sideslip angle."""
    from .gaf import rigid_aero_modes, still_plane_boxes
    if motion not in MOTIONS:
        raise ValueError(f"unknown motion {motion!r}")
    m = rigid_aero_modes(mesh, x_ref, kinds=("pitch" if motion == "pitch" else "yaw",))
    return still_plane_boxes(m.hx_c + 1j * (k / bref) * m.h_c, mesh)[:, 0]


def motion_symmetry(motion: str, symmetry: str) -> str:
    """Symmetry condition of a half model in which ``motion`` is to be solved: pitch loads both sides alike, sideslip
    with opposite signs, whatever condition the run has; a mode or control moves with the condition of the run."""
    if symmetry not in ("symmetric", "antisymmetric"):
        return symmetry
    return {"pitch": "symmetric", "sideslip": "antisymmetric"}.get(motion, symmetry)


def physical_jump(mesh, symmetry: str) -> np.ndarray:
    """(N,) physical dCp per solved dCp: 2 for the boxes in the symmetry plane of an antisymmetric half model (each is
    its own mirror image and carries half of its load, :func:`flaap.aero.gaf.centreline_cp_note`), else 1."""
    s = np.ones(mesh.n)
    if symmetry == "antisymmetric":
        c = np.asarray(mesh.corners, float)
        size = float(np.ptp(c.reshape(-1, 3), axis=0).max()) or 1.0
        s[np.abs(c[:, :, 1]).max(axis=1) <= 1e-9 * size] = 2.0
    return s


def strip_geometry(mesh) -> dict:
    """Per strip (mesh order of ``mesh.strips()``): boxes, surface (0-based), leading-edge x, chord, centre
    y / z, span fraction eta of its surface, area."""
    out = {"boxes": [], "surface": [], "x_le": [], "chord": [], "y": [], "z": [], "eta": [], "area": []}
    c = np.asarray(mesh.corners, float)
    for _s, idx in mesh.strips():
        le = 0.5 * (c[idx[0], 0] + c[idx[0], 1])
        te = 0.5 * (c[idx[-1], 3] + c[idx[-1], 2])
        sid = int(mesh.surface_id[idx[0]])
        sf = mesh.surfaces[sid] if sid < len(mesh.surfaces) else None
        if sf is not None:
            r = np.asarray(sf.root_le, float)
            t = np.asarray(sf.tip_le, float)
            d = np.array([0.0, t[1] - r[1], t[2] - r[2]])
            span = float(np.linalg.norm(d)) or 1.0
            eta = float(np.dot(le - r, d) / span ** 2)
        else:
            eta = np.nan
        out["boxes"].append(idx)
        out["surface"].append(sid)
        out["x_le"].append(float(le[0]))
        out["chord"].append(float(te[0] - le[0]))
        out["y"].append(float(le[1]))
        out["z"].append(float(le[2]))
        out["eta"].append(eta)
        out["area"].append(float(mesh.area[idx].sum()))
    for k in ("surface", "x_le", "chord", "y", "z", "eta", "area"):
        out[k] = np.asarray(out[k])
    return out


def strip_coefficients(mesh, dcp, geo=None):
    """Sectional ``cl`` and ``x_cp`` (chord fraction from the strip LE) of a box pressure vector ``dcp``
    (forces at the box 1/4-chord points, as the generalized forces).  ``cm`` about the strip quarter chord,
    nose-up positive: ``cm = cl (0.25 - x_cp)``."""
    geo = geo or strip_geometry(mesh)
    dcp = np.real(np.asarray(dcp))
    xf = mesh.force_point[:, 0]
    cl, xcp = [], []
    for j, idx in enumerate(geo["boxes"]):
        L = float(np.sum(mesh.area[idx] * dcp[idx]))
        cl.append(L / geo["area"][j])
        xcp.append((float(np.sum(mesh.area[idx] * dcp[idx] * xf[idx])) / L - geo["x_le"][j]) / geo["chord"][j]
                   if abs(L) > 0 else np.nan)
    cl = np.asarray(cl)
    xcp = np.asarray(xcp)
    return cl, xcp, cl * (0.25 - xcp)


# ----------------------------------------------------------------- targets
@dataclass
class CorrectionTarget:
    """Steady target of one Mach number, per radian of alpha (see the module docstring).

    ``box_dcp`` (N,) for ``level box``; or strip data: ``coord`` ('eta' | 'y'), ``surface`` (0-based, -1 =
    every surface), ``pos``, ``cl_alpha`` and ``x_cp`` (chord fraction; NaN = lift only)."""

    mach: float
    box_dcp: np.ndarray | None = None
    coord: str = "eta"
    surface: np.ndarray | None = None
    pos: np.ndarray | None = None
    cl_alpha: np.ndarray | None = None
    x_cp: np.ndarray | None = None
    source: str = "file"

    @property
    def level(self) -> str:
        return "box" if self.box_dcp is not None else "strip"

    def on_strips(self, mesh, geo=None):
        """(cl_alpha, x_cp) of the target interpolated linearly onto the DLM strips (constant beyond the ends;
        NaN for a strip on a surface without data)."""
        geo = geo or strip_geometry(mesh)
        ns = len(geo["boxes"])
        cl = np.full(ns, np.nan)
        xc = np.full(ns, np.nan)
        coord = np.abs(geo["y"]) if self.coord == "y" else geo["eta"]
        for sid in np.unique(geo["surface"]):
            on = geo["surface"] == sid
            sel = (self.surface == -1) | (self.surface == sid)
            if not np.any(sel):
                continue
            p = np.asarray(self.pos)[sel]
            o = np.argsort(p)
            p = p[o]
            cl[on] = np.interp(coord[on], p, np.asarray(self.cl_alpha)[sel][o])
            x = np.asarray(self.x_cp, float)[sel][o]
            ok = np.isfinite(x)
            if ok.any():
                xc[on] = np.interp(coord[on], p[ok], x[ok])
        return cl, xc


def _target_scale(vals: dict, path) -> float:
    """Factor from the values of a target file to values per unit of the motion (keys alpha_deg / amplitude)."""
    given = {k: float(vals[k]) for k in ("alpha_deg", "amplitude") if vals.get(k) not in (None, "")}
    if len(given) == 2:
        raise ValueError(f"{path}: give alpha_deg or amplitude, not both")
    for k, a in given.items():
        if a == 0:
            raise ValueError(f"{path}: {k} must be nonzero")
        return 1.0 / (np.radians(a) if k == "alpha_deg" else a)
    return 1.0


def _check_target_rows(path, table: str, mach, *keys) -> None:
    """Rows that would be left out or overwritten without a word: a Mach number that no case can have, and two rows for
    the same place (``keys``: columns that name it)."""
    mach = np.asarray(mach, float)
    bad = ~(np.isfinite(mach) & (mach >= 0.0))
    if bad.any():
        raise ValueError(f"{path}: table {table}: mach {mach[bad][0]:g} in row {int(np.flatnonzero(bad)[0]) + 1} is "
                         "not a Mach number (0 or above)")
    seen: dict[tuple, int] = {}
    for i, row in enumerate(zip(mach, *(np.asarray(c, float) for _, c in keys))):
        if row in seen:
            what = ", ".join(f"{n} {x:g}" for n, x in zip(["mach"] + [n for n, _ in keys], row))
            raise ValueError(f"{path}: table {table}: rows {seen[row] + 1} and {i + 1} are both for {what}; keep one")
        seen[row] = i


def read_targets(path, n_boxes: int | None = None) -> dict:
    """Read an AIC-correction target file (config grammar, ``kind aic_correction_target``) ->
    ``{mach: CorrectionTarget}``.

    Tables (one or both; a ``mach`` column selects the Mach set of each row)::

        table boxes            # per box, mesh order (1-based box number), dCp per rad of alpha
          mach  box  dcp_alpha
        end
        table strips           # per strip: span position, cl_alpha [1/rad], x_cp (chord fraction) or cm_alpha
          mach  surface  eta  cl_alpha  x_cp            # 'y' instead of 'eta': |y| of the strip
        end                                             # surface 0 = every surface (else 1-based number)

    ``cm_alpha`` (about the strip quarter chord, nose-up positive) may replace ``x_cp``:
    ``x_cp = 0.25 - cm_alpha / cl_alpha`` (aerodynamic-centre offset e/c = cm_a / cl_a).  ``alpha_deg a``
    (key) says the values are at ``a`` degrees and are divided by ``a`` in radians.

    For another motion than the pitch the same columns hold the loading of that motion per rad (sideslip, control) or
    per unit generalized coordinate (mode); ``amplitude q`` says the values are at the coordinate ``q``."""
    from ..io.results_txt import _col, check_rows, read_txt
    p = read_txt(path)
    vals, tabs = p["values"], p["tables"]
    check_rows(path, tabs)
    scale = _target_scale(vals, path)
    out: dict[float, CorrectionTarget] = {}
    if "boxes" in tabs:
        t = tabs["boxes"]
        m = np.asarray(_col(t, "mach"), float)
        b = np.asarray(_col(t, "box"), int)
        d = _col(t, "dcp_alpha") or _col(t, "dcp")
        if d is None or None in _col(t, "mach") or None in _col(t, "box"):
            raise ValueError(f"{path}: table boxes needs the columns mach, box, dcp_alpha")
        d = np.asarray(d, float) * scale
        _check_target_rows(path, "boxes", m, ("box", b))
        for mach in np.unique(m):
            sel = m == mach
            n = int(b[sel].max()) if n_boxes is None else int(n_boxes)
            if n_boxes is not None and (b[sel].min() < 1 or b[sel].max() > n_boxes):
                raise ValueError(f"{path}: box numbers must be 1 ... {n_boxes} (the aero mesh), got "
                                 f"{b[sel].min()} ... {b[sel].max()} at mach {mach:g}")
            if n_boxes is not None and np.unique(b[sel]).size != n_boxes:
                raise ValueError(f"{path}: mach {mach:g} gives {np.unique(b[sel]).size} distinct boxes; the aero "
                                 f"mesh has {n_boxes} (every box needs a target)")
            arr = np.full(n, np.nan)
            arr[b[sel] - 1] = d[sel]
            out[float(mach)] = CorrectionTarget(float(mach), box_dcp=arr)
    if "strips" in tabs:
        t = tabs["strips"]
        coord = "eta" if "eta" in t["columns"] else ("y" if "y" in t["columns"] else None)
        if coord is None or "cl_alpha" not in t["columns"] or "mach" not in t["columns"]:
            raise ValueError(f"{path}: table strips needs the columns mach, eta (or y), cl_alpha and x_cp or "
                             "cm_alpha")
        m = np.asarray(_col(t, "mach"), float)
        pos = np.asarray(_col(t, coord), float)
        cl = np.asarray(_col(t, "cl_alpha"), float) * scale
        srf = np.asarray(_col(t, "surface", [0] * len(m)), float).astype(int) - 1
        if "x_cp" in t["columns"]:
            xcp = np.asarray([np.nan if x is None else x for x in _col(t, "x_cp")], float)
        elif "cm_alpha" in t["columns"]:
            cm = np.asarray([np.nan if x is None else x for x in _col(t, "cm_alpha")], float) * scale
            with np.errstate(all="ignore"):
                xcp = 0.25 - cm / cl
        else:
            xcp = np.full(m.size, np.nan)
        _check_target_rows(path, "strips", m, ("surface", srf + 1), (coord, pos))
        for mach in np.unique(m):
            if float(mach) in out:
                raise ValueError(f"{path}: mach {mach:g} has both box and strip targets; give one")
            sel = m == mach
            out[float(mach)] = CorrectionTarget(float(mach), coord=coord, surface=srf[sel], pos=pos[sel],
                                                cl_alpha=cl[sel], x_cp=xcp[sel])
    if not out:
        raise ValueError(f"{path}: no 'table boxes' or 'table strips' found")
    return out


def target_for_mach(targets: dict, mach: float, path="") -> CorrectionTarget:
    for m, t in targets.items():
        if abs(m - mach) <= 1e-6:
            return t
    raise ValueError(f"aic_correction_file {path}: no target at mach {mach:g} (the file has mach "
                     f"{', '.join(f'{m:g}' for m in sorted(targets))})")


# ----------------------------------------------------------------- factors
def _min_change(S, dC, T, wmin, wmax):
    """Minimum ``sum T eps^2`` with ``S eps = dC`` and ``1 + eps`` in [wmin, wmax] (Giesing et al. eqs. 20-22,
    limits eqs. 55-60: violating factors are set to the limit, moved to the right-hand side and the rest
    solved again).  Returns (eps, mask of limited factors).

    A factor fixed that way is never released, so a target that jumps from strip to strip can drive one factor after
    the other to a limit and miss the target although factors inside the limits reach it.  When the target is missed,
    the bounded least-squares problem is solved instead (:func:`_bounded_change`) and the closer result is kept."""
    n = S.shape[1]
    eps = np.zeros(n)
    fixed = np.zeros(n, bool)
    T = np.maximum(np.asarray(T, float), 1e-300)
    for _ in range(n + 1):
        free = ~fixed
        rhs = dC - S[:, fixed] @ eps[fixed]
        St = S[:, free] / np.sqrt(T[free])[None, :]
        et = St.T @ np.linalg.lstsq(St @ St.T, rhs, rcond=1e-12)[0]
        eps[free] = et / np.sqrt(T[free])
        lo = free & (1.0 + eps < wmin)
        hi = free & (1.0 + eps > wmax)
        if not (lo.any() or hi.any()):
            break
        eps[lo] = wmin - 1.0
        eps[hi] = wmax - 1.0
        fixed |= lo | hi
        if fixed.all():
            break
    miss = np.linalg.norm(S @ eps - dC)
    if fixed.any() and miss > 1e-6 * max(np.linalg.norm(dC), 1e-300):
        e2 = _bounded_change(S, dC, T, wmin, wmax)
        if np.linalg.norm(S @ e2 - dC) < miss:
            return e2, (1.0 + e2 <= wmin * (1 + 1e-3)) | (1.0 + e2 >= wmax * (1 - 1e-3))
    return eps, fixed


def _bounded_change(S, dC, T, wmin, wmax):
    """Factors inside the limits that come closest to ``S eps = dC`` in the least-squares sense, with ``sum T eps^2``
    as a weak second goal (it picks the smallest change among equally close ones)."""
    from scipy.optimize import lsq_linear
    r = np.sqrt(np.maximum(T, 1e-9 * T.max()))
    A = S / r[None, :]                                # unknowns r * eps
    s = np.linalg.norm(A, 2)
    if not s > 0.0:
        return np.zeros(S.shape[1])
    n = S.shape[1]
    sol = lsq_linear(np.vstack([A / s, 1e-4 * np.eye(n)]), np.concatenate([dC / s, np.zeros(n)]),
                     bounds=((wmin - 1.0) * r, (wmax - 1.0) * r), method="trf", tol=1e-12, max_iter=200)
    return np.clip(sol.x / r, wmin - 1.0, wmax - 1.0)


@dataclass
class AICCorrection:
    """Diagonal AIC correction of one Mach number (see the module docstring)."""

    method: str
    factors: np.ndarray            # (N,) W (1 = uncorrected)
    D0: np.ndarray | None = None   # steady AIC (additive)
    mach: float = 0.0
    level: str = "box"
    limited: np.ndarray | None = None   # (N,) bool: factor set to a limit
    guarded: np.ndarray | None = None   # (N,) bool: box left uncorrected (near-zero pressure / normalwash)
    report: dict = field(default_factory=dict)
    columns: frozenset | None = None    # names of the columns (modes, controls, gust) corrected; None = all
    k_list: np.ndarray | None = None    # unsteady correction: target reduced frequencies (increasing)
    factors_k: np.ndarray | None = None  # (nk, N) complex W(k_i); None = steady (real ``factors`` at every k)

    def factors_at(self, k: float) -> np.ndarray:
        """W at ``k``: the steady factors, or W(k) of an unsteady correction - linear in k between the target
        frequencies (real and imaginary parts), held constant below the first and above the last one."""
        if self.factors_k is None:
            return self.factors
        kk = self.k_list
        if k <= kk[0]:
            return self.factors_k[0]
        if k >= kk[-1]:
            return self.factors_k[-1]
        i = int(np.searchsorted(kk, k))
        t = (k - kk[i - 1]) / (kk[i] - kk[i - 1])
        return (1.0 - t) * self.factors_k[i - 1] + t * self.factors_k[i]

    def apply(self, D: np.ndarray, k: float) -> np.ndarray:
        """``D_corr(k)`` from the DLM influence matrix ``D(k)`` (a new array; ``D`` is not modified)."""
        f = self.factors_at(k)
        if self.factors_k is not None and self.method == "additive":
            raise ValueError("the additive AIC correction is steady only (no unsteady target)")
        if self.method == "pressure":
            return D / f[None, :]
        if self.method == "downwash":
            return D / f[:, None]
        if self.method == "additive":
            return D + (1.0 / f - 1.0)[:, None] * self.D0
        raise ValueError(f"unknown AIC correction method {self.method!r}")

    def corrected_columns(self, names, ncol: int) -> np.ndarray:
        """(ncol,) True for the right-hand sides solved with the corrected matrix: those named in ``columns`` (the
        ones behind the modes ``names`` are the gust)."""
        if self.columns is None:
            return np.ones(ncol, bool)
        lab = [str(n) for n in names][:ncol]
        return np.array([n in self.columns for n in lab + ["gust"] * (ncol - len(lab))], bool)

    def solve(self, D: np.ndarray, rhs: np.ndarray, k: float, names) -> np.ndarray:
        """Pressures of the normalwash columns ``rhs``: corrected ones with ``D_corr``, the others with ``D``."""
        on = self.corrected_columns(names, rhs.shape[1])
        out = np.empty(rhs.shape, complex)
        if on.any():
            out[:, on] = np.linalg.solve(self.apply(D, k), rhs[:, on])
        if not on.all():
            out[:, ~on] = np.linalg.solve(D, rhs[:, ~on])
        return out

    @property
    def n_limited(self) -> int:
        return 0 if self.limited is None else int(self.limited.sum())


def _strips_inside(mesh, geo, inside):
    """(N,) True for every box of a strip with a box inside a body."""
    out = np.zeros(mesh.n, bool)
    if inside is not None:
        for idx in geo["boxes"]:
            out[idx] = np.asarray(inside, bool)[idx].any()
    return out


def _carried(D, p, inside):
    """Pressures ``p`` with the boxes inside a body following the others (their rows of ``D p = 0``)."""
    if inside is None or not np.any(inside):
        return p
    i = np.asarray(inside, bool)
    p = np.array(p)
    p[i] = -np.linalg.solve(D[np.ix_(i, i)], D[np.ix_(i, ~i)] @ p[~i])
    return p


def compute_correction(mesh, D0, target: CorrectionTarget, method: str = "pressure", *, wmin: float = 0.2,
                       wmax: float = 5.0, tol: float = 1e-3, pressure=None, inside=None, wash=None) -> AICCorrection:
    """Correction factors that make the steady DLM (``D0 = D(k=0)``, real) reproduce ``target``, the loading of the
    unit angle of attack or of the motion with the steady normalwash ``wash`` (N,).

    With bodies: ``pressure`` is the computed dCp per radian of wing and bodies together (instead of the wing alone)
    and ``inside`` marks the boxes inside a body."""
    if method not in METHODS:
        raise ValueError(f"aic_correction must be one of {', '.join(METHODS)} (got {method!r})")
    if not 0 < wmin < 1 < wmax:
        raise ValueError(f"AIC correction limits need 0 < min < 1 < max (got {wmin:g}, {wmax:g})")
    D0 = np.real(np.asarray(D0)).astype(float)
    n = D0.shape[0]
    if pressure is None:
        w = alpha_normalwash(mesh) if wash is None else np.real(np.asarray(wash)).astype(float)
        pc = np.linalg.solve(D0, w)                  # computed dCp per rad
    else:
        pc = np.real(np.asarray(pressure)).astype(float)
        w = D0 @ pc                                  # normalwash of the wing + the wash of the bodies
    geo = strip_geometry(mesh)
    inside_s = _strips_inside(mesh, geo, inside)
    guarded = inside_s.copy()
    if target.level == "box":
        pt = _carried(D0, np.asarray(target.box_dcp, float), inside)
        if pt.shape != (n,) or not np.isfinite(pt).all():
            raise ValueError(f"AIC correction box target: {n} finite box values needed (the aero mesh), got "
                             f"{np.count_nonzero(np.isfinite(pt))} of {pt.size}")
        if method == "pressure":
            guarded |= np.abs(pc) <= tol * np.abs(pc).max()
            with np.errstate(all="ignore"):
                f = np.where(guarded, 1.0, pt / pc)
        else:
            wt = D0 @ pt                              # normalwash that gives the target through the DLM
            guarded |= np.abs(w) <= tol * np.abs(w).max()
            with np.errstate(all="ignore"):
                f = np.where(guarded, 1.0, wt / w)
        limited = (f < wmin) | (f > wmax)
        f = np.clip(f, wmin, wmax)
    else:
        cl_t, xcp_t = target.on_strips(mesh, geo)
        rows, dC = [], []
        cl_c, xcp_c, _ = strip_coefficients(mesh, pc, geo)
        Lmax = np.nanmax(np.abs(cl_c)) if len(cl_c) else 0.0
        xf = mesh.force_point[:, 0]
        for j, idx in enumerate(geo["boxes"]):
            if inside_s[idx[0]] or not np.isfinite(cl_t[j]) or not abs(cl_c[j]) > tol * Lmax:
                guarded[idx] = True                   # no target / no computed lift (fin in alpha): not corrected
                continue
            A = geo["area"][j]
            c = geo["chord"][j]
            xq = geo["x_le"][j] + 0.25 * c
            r = np.zeros(n)
            r[idx] = mesh.area[idx] / A               # sectional cl row
            rows.append(r)
            dC.append(cl_t[j] - cl_c[j])
            if np.isfinite(xcp_t[j]):
                r = np.zeros(n)
                r[idx] = mesh.area[idx] * (xq - xf[idx]) / (A * c)     # sectional cm about c/4 row
                rows.append(r)
                dC.append(cl_t[j] * (0.25 - xcp_t[j]) - cl_c[j] * (0.25 - xcp_c[j]))
        if not rows:
            raise ValueError("AIC correction: no strip has both a target and a computed load of the motion")
        S = np.asarray(rows)
        dC = np.asarray(dC)
        if method == "pressure":
            Sx = S * pc[None, :]                       # Giesing eq. 9: S_p = S diag(dCp_t)
            T = np.abs(np.linalg.solve(D0, np.ones(n)))   # eq. 23: T_p = |A {1}|
        else:
            Ainv = np.linalg.inv(D0)
            Sx = S @ (Ainv * w[None, :])               # eq. 31: S_w = S A diag(w)
            T = np.abs(np.ones(n) @ Ainv)              # eq. 34: T_w = |{1}^T A|
        free = ~guarded
        eps = np.zeros(n)
        lim = np.zeros(n, bool)
        e_f, l_f = _min_change(Sx[:, free], dC, T[free], wmin, wmax)
        eps[free] = e_f
        lim[free] = l_f
        f = 1.0 + eps
        limited = lim
    corr = AICCorrection(method, f, D0 if method == "additive" else None, float(target.mach), target.level,
                         limited, guarded)
    corr.report = correction_report(mesh, D0, corr, target, geo, pc, inside)
    return corr


def correction_report(mesh, D0, corr: AICCorrection, target: CorrectionTarget, geo=None, pc=None, inside=None) -> dict:
    """Per-strip and per-box tables of a correction (computed, target and corrected steady pressures)."""
    geo = geo or strip_geometry(mesh)
    if pc is None:
        pc = np.linalg.solve(D0, alpha_normalwash(mesh))
    w = D0 @ pc
    Dc = np.real(corr.apply(np.asarray(D0, float), 0.0))
    pk = _carried(D0, np.linalg.solve(Dc, w), inside)
    out_s = ~_strips_inside(mesh, geo, inside)             # strips outside the bodies: the lift sums of the report
    cl_c, xcp_c, _ = strip_coefficients(mesh, pc, geo)
    cl_k, xcp_k, _ = strip_coefficients(mesh, pk, geo)
    if target.level == "box":
        cl_t, xcp_t, _ = strip_coefficients(mesh, target.box_dcp, geo)
    else:
        cl_t, xcp_t = target.on_strips(mesh, geo)
    for j, idx in enumerate(geo["boxes"]):
        if not out_s[idx[0]]:
            cl_t[j] = xcp_t[j] = np.nan
    fmin = [float(corr.factors[i].min()) for i in geo["boxes"]]
    fmax = [float(corr.factors[i].max()) for i in geo["boxes"]]
    nlim = [int(corr.limited[i].sum()) for i in geo["boxes"]]
    strips = {"strip": np.arange(1, len(geo["boxes"]) + 1), "surface": geo["surface"] + 1, "eta": geo["eta"],
              "y": geo["y"], "cl_dlm": cl_c, "cl_target": cl_t, "cl_corrected": cl_k, "xcp_dlm": xcp_c,
              "xcp_target": xcp_t, "xcp_corrected": xcp_k, "w_min": np.asarray(fmin), "w_max": np.asarray(fmax),
              "n_limited": np.asarray(nlim)}
    boxes = {"box": np.arange(1, mesh.n + 1), "strip": np.asarray(mesh.strip_id) + 1,
             "x": mesh.colloc[:, 0], "y": mesh.colloc[:, 1], "dcp_dlm": pc, "dcp_corrected": pk,
             "factor": corr.factors, "limited": corr.limited.astype(int), "guarded": corr.guarded.astype(int)}
    if target.level == "box":
        boxes["dcp_target"] = np.asarray(target.box_dcp, float)
    S = mesh.area * out_s
    CL = lambda p: float(np.sum(S * np.where(out_s, p, 0.0)) / S.sum())                         # noqa: E731
    summ = {"method": corr.method, "level": corr.level, "mach": corr.mach, "source": target.source,
            "boxes": int(mesh.n), "limited": corr.n_limited, "guarded": int(corr.guarded.sum()),
            "factor_min": float(corr.factors.min()), "factor_max": float(corr.factors.max()),
            "CLalpha_dlm": CL(pc), "CLalpha_corrected": CL(pk),
            "CLalpha_target": CL(target.box_dcp) if target.level == "box" else
            float(np.nansum(cl_t * geo["area"]) / geo["area"][np.isfinite(cl_t)].sum())}
    return {"summary": summ, "strips": strips, "boxes": boxes}


def write_report(path, reports: list):
    """``aic_correction.txt``: one summary + strip and box tables per Mach number."""
    from ..io.results_txt import TxtDoc
    doc = TxtDoc("aic_correction", "steady AIC correction factors")
    units = {str(r["summary"].get("values_per", "radian of alpha")) for r in reports}
    doc.comment("factor W per box: pressure dCp_corr = W dCp; downwash / additive w_corr = W w (k = 0); "
                f"values per {' / '.join(sorted(units))}")
    for i, r in enumerate(reports, 1):
        for k, v in r["summary"].items():
            doc.tree([f"set{i}", k], v)
        for name, tab in r.items():                  # strips, boxes (+ frequencies of an unsteady correction)
            if name != "summary":
                doc.table(f"{name}.{i}", tab)
    doc.write(path)


# ----------------------------------------------------------------- TSD target
def _solved_flow(surface, mach, thickness, grid, steady, log):
    """TSD solver with its converged mean flow.  Where the Murman switch does not converge (near Mach 1) the flow is
    solved again with the Engquist-Osher flux."""
    from ..errors import UnconvergedFlow
    from .tsd import TSDSolver
    grid = dict(grid or {})
    for scheme in dict.fromkeys((grid.pop("flux_scheme", "murman"), "eo")):
        solver = TSDSolver(surface, mach, thickness, verbose=False, flux_scheme=scheme, **grid)
        solver.steady(**(steady or {}))
        try:
            solver.require_converged_mean_flow()
            return solver
        except UnconvergedFlow as exc:
            if scheme == "eo":
                raise UnconvergedFlow(
                    f"The transonic flow that gives the correction factors did not converge at M = {mach:g}. Use a thinner "
                    "section, a lower Mach number or another grid.", field_name="aic_correction_tsd_grid") from exc
            log(f"TSD target at M = {mach:g}: not converged with the Murman switch, solved again with the Engquist-Osher flux")


def tsd_strip_target(surface, mach: float, bref: float, thickness=None, grid: dict | None = None,
                     steady: dict | None = None, log=print) -> CorrectionTarget:
    """Steady strip target from FLAAP's TSD solver (:mod:`flaap.aero.tsd`): the thickness mean flow at
    ``mach``, then the time-linearised response at k = 0 to a unit nose-up pitch ``h = -(x - x_ref)`` of the
    planform.  Sectional lift and pitching moment of every TSD span station come from the solver's own
    generalized-force integration (integration by parts over the chord, Kutta jump at the TE), with weighting
    functions that are nonzero on that station only."""
    solver = _solved_flow(surface, mach, thickness, grid, steady, log)
    ys = np.asarray(solver.wing_y, float)
    r = np.asarray(surface.root_le, float)
    t = np.asarray(surface.tip_le, float)
    span = float(t[1] - r[1])
    eta = (ys - r[1]) / span
    x_le = r[0] + eta * (t[0] - r[0])
    chord = surface.root_chord + eta * (surface.tip_chord - surface.root_chord)
    xq = x_le + 0.25 * chord

    def alpha(x, y):
        return -(np.asarray(x) - 0.0), -np.ones_like(np.asarray(x, float))

    def station(j, moment):
        def f(x, y):
            on = np.isclose(np.asarray(y, float), ys[j], rtol=0, atol=1e-9 * max(abs(span), 1.0))
            if moment:
                return np.where(on, -(np.asarray(x) - xq[j]), 0.0), np.where(on, -1.0, 0.0)
            return on.astype(float), np.zeros(np.shape(x))
        return f
    funcs = [alpha] + [station(j, False) for j in range(ys.size)] + [station(j, True) for j in range(ys.size)]
    Q, _, _ = solver.generalized_forces(0.0, bref, funcs)
    Q = np.real(Q)
    ns = ys.size
    lift = Q[1:1 + ns, 0] / solver.strip_width            # sectional lift / q per rad: integral dCp dx
    mom = Q[1 + ns:, 0] / solver.strip_width              # nose-up moment about x_q / q per rad
    cl = lift / chord
    cm = mom / chord ** 2
    with np.errstate(all="ignore"):
        xcp = 0.25 - cm / cl
    log(f"  TSD steady target at M = {mach:g}: {ns} span stations, cl_alpha {cl.min():.3f} ... {cl.max():.3f} "
        f"/rad, x_cp {np.nanmin(xcp):.3f} ... {np.nanmax(xcp):.3f} c")
    tgt = CorrectionTarget(float(mach), coord="eta", surface=np.full(ns, -1), pos=eta, cl_alpha=cl, x_cp=xcp,
                           source="tsd")
    tgt.tsd = {"eta": eta, "cl_alpha": cl, "x_cp": xcp}
    return tgt


# ----------------------------------------------------------------- unsteady target: complex W(k)
# FLAAP's own generalisation of the minimum-change factors to a k-dependent complex target.  Giesing, Kalman &
# Rodden (1976) fit real factors to a steady target (real factors cannot change the phase of the unsteady
# loading); here, at each target reduced frequency k_i, complex box factors W(k_i) = 1 + eps are fitted to the
# complex target loading of the harmonic unit pitch h = -(x - x_p) e^{i omega t} (normalwash
# w/U = -cos(dihedral) (1 + i k (x - x_p) / b)), with the uncorrected D(k_i) of the case:
#   box level   pressure  W_j = dCp_t,j / dCp_c,j          downwash  W_j = (D(k) dCp_t)_j / w_j
#   strip level the complex minimum-norm change  min sum T_j |eps_j|^2  subject to  S_x eps = C_t - C_c  (sectional
#               cl and cm about c/4 of every strip), eps = T^-1 S_x^H (S_x T^-1 S_x^H)^-1 dC; S_x as in the steady
#               fit with dCp_c(k) and w(k), the weights T from D(0) (Giesing eqs. 23 / 34).
# Limits: a factor with |W| outside [w_min, w_max] is set to the limit with its phase kept (a real factor is
# clipped as in the steady fit) and the rest solved again.  At k = 0 the fit is the steady one.  Between the
# k_i, W(k) is linear in k (real and imaginary parts), constant below the first and above the last k_i
# (AICCorrection.factors_at).
@dataclass
class UnsteadyTarget:
    """Unsteady target of one Mach number: loading of the harmonic unit pitch about ``x = pitch_x`` (per rad)
    at the reduced frequencies ``k`` (k = omega bref / U, increasing).  ``box_dcp`` (nk, N) complex for a box
    target; or strip data ``coord``, ``surface`` (0-based, -1 = every surface), ``pos`` and complex ``cl`` /
    ``cm`` (nk, n_rows) (cm about the strip quarter chord, nose-up positive; NaN = lift only)."""

    mach: float
    k: np.ndarray
    pitch_x: float = 0.0
    box_dcp: np.ndarray | None = None
    coord: str = "eta"
    surface: np.ndarray | None = None
    pos: np.ndarray | None = None
    cl: np.ndarray | None = None
    cm: np.ndarray | None = None
    source: str = "file"

    @property
    def level(self) -> str:
        return "box" if self.box_dcp is not None else "strip"

    def on_strips(self, mesh, geo=None):
        """(cl, cm) (nk, n_strips) complex, linear in the span position (real and imaginary parts, constant
        beyond the ends); NaN on a surface without data."""
        geo = geo or strip_geometry(mesh)
        nk, ns = len(self.k), len(geo["boxes"])
        cl = np.full((nk, ns), np.nan + 0j)
        cm = np.full((nk, ns), np.nan + 0j)
        coord = np.abs(geo["y"]) if self.coord == "y" else geo["eta"]
        for sid in np.unique(geo["surface"]):
            on = geo["surface"] == sid
            sel = (self.surface == -1) | (self.surface == sid)
            if not np.any(sel):
                continue
            o = np.argsort(np.asarray(self.pos)[sel])
            p = np.asarray(self.pos)[sel][o]
            for i in range(nk):
                c = np.asarray(self.cl)[i, sel][o]
                cl[i, on] = np.interp(coord[on], p, c.real) + 1j * np.interp(coord[on], p, c.imag)
                m = np.asarray(self.cm)[i, sel][o]
                ok = np.isfinite(m)
                if ok.any():
                    cm[i, on] = (np.interp(coord[on], p[ok], m[ok].real)
                                 + 1j * np.interp(coord[on], p[ok], m[ok].imag))
        return cl, cm


def read_unsteady_targets(path, n_boxes: int | None = None) -> dict:
    """Unsteady tables of an AIC-correction target file -> ``{mach: UnsteadyTarget}``::

        pitch_axis_x 0.0       # x of the pitch axis of the target motion (default 0)
        table boxes_unsteady   # dCp per rad of the harmonic pitch, per box (1-based, mesh order) and k
          mach  k  box  dcp_re  dcp_im
        end
        table strips_unsteady  # sectional cl and cm (about c/4, nose-up) per rad, complex; cm columns optional
          mach  k  surface  eta  cl_re  cl_im  cm_re  cm_im     # 'y' instead of 'eta': |y| of the strip
        end

    Every k of a Mach number needs the same rows; ``alpha_deg`` / ``amplitude`` scale as in :func:`read_targets`."""
    from ..io.results_txt import _col, check_rows, read_txt
    p = read_txt(path)
    vals, tabs = p["values"], p["tables"]
    check_rows(path, tabs)
    scale = _target_scale(vals, path)
    xp = float(vals.get("pitch_axis_x", 0.0) or 0.0)

    def num(t, name, need=True):
        c = _col(t, name)
        if c is None or (need and None in c):
            if need:
                raise ValueError(f"{path}: table {t.get('name', '')} needs the column {name}")
            return None
        return np.asarray([np.nan if x is None else x for x in c], float)

    def cplx(t, a, b, need=True):
        re, im = num(t, a, need), num(t, b, need)
        if re is None or im is None:
            return None
        return (re + 1j * im) * scale
    out: dict[float, UnsteadyTarget] = {}
    if "boxes_unsteady" in tabs:
        t = tabs["boxes_unsteady"]
        m, kk = num(t, "mach"), num(t, "k")
        b = num(t, "box").astype(int)
        d = cplx(t, "dcp_re", "dcp_im")
        _check_target_rows(path, "boxes_unsteady", m, ("k", kk), ("box", b))
        for mach in np.unique(m):
            ks = np.unique(kk[m == mach])
            n = int(b[m == mach].max()) if n_boxes is None else int(n_boxes)
            arr = np.full((ks.size, n), np.nan + 0j)
            for i, k in enumerate(ks):
                sel = (m == mach) & (kk == k)
                if b[sel].min() < 1 or b[sel].max() > n or np.unique(b[sel]).size != n or sel.sum() != n:
                    raise ValueError(f"{path}: table boxes_unsteady at mach {mach:g}, k {k:g}: boxes 1 ... {n} "
                                     "needed, one row each (the aero mesh)")
                arr[i, b[sel] - 1] = d[sel]
            out[float(mach)] = UnsteadyTarget(float(mach), ks, xp, box_dcp=arr)
    if "strips_unsteady" in tabs:
        t = tabs["strips_unsteady"]
        coord = "eta" if "eta" in t["columns"] else ("y" if "y" in t["columns"] else None)
        if coord is None:
            raise ValueError(f"{path}: table strips_unsteady needs the columns mach, k, eta (or y), cl_re, cl_im")
        m, kk, pos = num(t, "mach"), num(t, "k"), num(t, coord)
        srf = np.asarray(_col(t, "surface", [0] * len(m)), float).astype(int) - 1
        cl = cplx(t, "cl_re", "cl_im")
        cm = cplx(t, "cm_re", "cm_im", need=False) if "cm_re" in t["columns"] else None
        cm = np.full(m.size, np.nan + 0j) if cm is None else cm
        _check_target_rows(path, "strips_unsteady", m, ("k", kk), ("surface", srf + 1), (coord, pos))
        for mach in np.unique(m):
            if float(mach) in out:
                raise ValueError(f"{path}: mach {mach:g} has both box and strip unsteady targets; give one")
            ks = np.unique(kk[m == mach])
            rows = [np.flatnonzero((m == mach) & (kk == k)) for k in ks]
            r0 = rows[0]
            for r in rows[1:]:
                if r.size != r0.size or not (np.array_equal(pos[r], pos[r0]) and np.array_equal(srf[r], srf[r0])):
                    raise ValueError(f"{path}: table strips_unsteady at mach {mach:g}: every k needs the same "
                                     "surface / span rows")
            out[float(mach)] = UnsteadyTarget(float(mach), ks, xp, coord=coord, surface=srf[r0], pos=pos[r0],
                                              cl=np.array([cl[r] for r in rows]), cm=np.array([cm[r] for r in rows]))
    if not out:
        raise ValueError(f"{path}: no 'table boxes_unsteady' or 'table strips_unsteady' found (aic_correction_"
                         "unsteady linear needs the unsteady target)")
    return out


def unsteady_target_for_mach(targets: dict, mach: float, path="") -> UnsteadyTarget:
    for m, t in targets.items():
        if abs(m - mach) <= 1e-6:
            return t
    raise ValueError(f"aic_correction_file {path}: no unsteady target at mach {mach:g} (the file has mach "
                     f"{', '.join(f'{m:g}' for m in sorted(targets))})")


def unsteady_box_to_strips(mesh, target: UnsteadyTarget) -> UnsteadyTarget:
    """Strip form of an unsteady box target: complex sectional cl and cm (about c/4) of its dCp on the strips
    of ``mesh`` (as the strip fit of a steady box target)."""
    geo = strip_geometry(mesh)
    xf = mesh.force_point[:, 0]
    d = np.asarray(target.box_dcp)
    cl = np.zeros((d.shape[0], len(geo["boxes"])), complex)
    cm = np.zeros_like(cl)
    for j, idx in enumerate(geo["boxes"]):
        A, c = geo["area"][j], geo["chord"][j]
        cl[:, j] = d[:, idx] @ mesh.area[idx] / A
        cm[:, j] = d[:, idx] @ (mesh.area[idx] * (geo["x_le"][j] + 0.25 * c - xf[idx])) / (A * c)
    return UnsteadyTarget(target.mach, np.asarray(target.k, float), target.pitch_x, coord="eta",
                          surface=geo["surface"], pos=geo["eta"], cl=cl, cm=cm, source=target.source)


def pitch_normalwash(mesh, k: float, bref: float, pitch_x: float = 0.0) -> np.ndarray:
    """``w/U`` of the harmonic unit nose-up pitch about ``x = pitch_x``: ``-cos(dihedral) (1 + i k (x - x_p) /
    b)`` at the box control points (:func:`alpha_normalwash` at k = 0)."""
    x = np.asarray(mesh.colloc, float)[:, 0]
    return -np.cos(np.asarray(mesh.gamma, float)) * (1.0 + 1j * (k / bref) * (x - pitch_x))


def _limit_c(f, wmin, wmax):
    """Factors limited to wmin <= |W| <= wmax (phase kept; a real factor clipped as in the steady fit).
    Returns (limited factors, mask)."""
    f = np.asarray(f, complex)
    a = np.abs(f)
    lim = (a < wmin) | (a > wmax)
    real = np.abs(f.imag) <= 1e-12 * np.maximum(a, 1e-300)
    out = np.where(real, np.clip(f.real, wmin, wmax) + 0j,
                   np.clip(a, wmin, wmax) * f / np.where(a > 0, a, 1.0))
    real_lim = real & ((f.real < wmin) | (f.real > wmax))
    lim = np.where(real, real_lim, lim)
    return np.where(lim, out, f), lim


def _min_change_c(S, dC, T, wmin, wmax):
    """Complex :func:`_min_change`: minimum ``sum T |eps|^2`` with ``S eps = dC``; factors outside the limits
    (:func:`_limit_c`) are fixed at the limit and the rest solved again."""
    n = S.shape[1]
    eps = np.zeros(n, complex)
    fixed = np.zeros(n, bool)
    T = np.maximum(np.asarray(T, float), 1e-300)
    for _ in range(n + 1):
        free = ~fixed
        rhs = dC - S[:, fixed] @ eps[fixed]
        St = S[:, free] / np.sqrt(T[free])[None, :]
        et = St.conj().T @ np.linalg.lstsq(St @ St.conj().T, rhs, rcond=1e-12)[0]
        eps[free] = et / np.sqrt(T[free])
        fl, lm = _limit_c(1.0 + eps, wmin, wmax)
        lm &= free
        if not lm.any():
            break
        eps[lm] = fl[lm] - 1.0
        fixed |= lm
        if fixed.all():
            break
    return eps, fixed


def compute_unsteady_correction(mesh, aic, target: UnsteadyTarget, method: str = "pressure", bref: float = 1.0,
                                *, wmin: float = 0.2, wmax: float = 5.0, tol: float = 1e-3, pressure=None,
                                inside=None, wash=None) -> AICCorrection:
    """Complex factors W(k_i) at the target frequencies (see the comment above); ``aic(k)`` gives the
    uncorrected influence matrix D(k) of the case (DLM or zona7).  ``wash(k, x_p)`` is the normalwash of the motion of
    the target (default: the pitch about x_p).  With bodies: ``pressure(k, x_p)`` is the computed dCp of the motion of
    wing and bodies together, ``inside`` marks the boxes inside a body."""
    if wash is None:
        wash = lambda k, xp: pitch_normalwash(mesh, k, bref, xp)                        # noqa: E731
    if method not in ("pressure", "downwash"):
        raise ValueError(f"the unsteady AIC correction needs aic_correction pressure or downwash (got {method!r}; "
                         "additive corrects D(0) only)")
    if not 0 < wmin < 1 < wmax:
        raise ValueError(f"AIC correction limits need 0 < min < 1 < max (got {wmin:g}, {wmax:g})")
    ks = np.asarray(target.k, float)
    if ks.ndim != 1 or ks.size == 0 or np.any(np.diff(ks) <= 0) or ks[0] < 0:
        raise ValueError("unsteady AIC correction: the target k must be increasing and >= 0")
    n = mesh.n
    geo = strip_geometry(mesh)
    D0 = np.real(np.asarray(aic(0.0))).astype(float)
    pc0 = np.real(np.linalg.solve(D0, wash(0.0, target.pitch_x)) if pressure is None else pressure(0.0, target.pitch_x))
    xf = mesh.force_point[:, 0]
    inside_s = _strips_inside(mesh, geo, inside)
    guarded = inside_s.copy()
    limited = np.zeros(n, bool)
    F = np.ones((ks.size, n), complex)
    if target.level == "box":
        bt = np.asarray(target.box_dcp)
        if bt.shape != (ks.size, n) or not np.isfinite(bt).all():
            raise ValueError(f"unsteady AIC correction box target: {ks.size} x {n} finite values needed "
                             "(k x boxes of the aero mesh)")
    else:
        cl_t, cm_t = target.on_strips(mesh, geo)
        rows, tgt_rows = [], []
        cl0 = np.array([float(np.sum(mesh.area[i] * pc0[i])) / geo["area"][j] for j, i in enumerate(geo["boxes"])])
        Lmax = np.nanmax(np.abs(cl0)) if cl0.size else 0.0
        for j, idx in enumerate(geo["boxes"]):
            if inside_s[idx[0]]:
                cl_t[:, j] = np.nan
            if not np.all(np.isfinite(cl_t[:, j])) or not abs(cl0[j]) > tol * Lmax:
                guarded[idx] = True                   # no target / no computed lift: not corrected
                continue
            A, c = geo["area"][j], geo["chord"][j]
            r = np.zeros(n)
            r[idx] = mesh.area[idx] / A               # sectional cl row
            rows.append(r)
            tgt_rows.append((j, "cl"))
            if np.all(np.isfinite(cm_t[:, j])):
                r = np.zeros(n)
                r[idx] = mesh.area[idx] * (geo["x_le"][j] + 0.25 * c - xf[idx]) / (A * c)   # cm about c/4 row
                rows.append(r)
                tgt_rows.append((j, "cm"))
        if not rows:
            raise ValueError("AIC correction: no strip has both a target and a computed lift")
        S = np.asarray(rows)
        T = np.abs(np.linalg.solve(D0, np.ones(n))) if method == "pressure" else np.abs(np.ones(n) @ np.linalg.inv(D0))
    freq = {"k": ks, "CL_dlm_re": [], "CL_dlm_im": [], "CL_target_re": [], "CL_target_im": [],
            "CL_corrected_re": [], "CL_corrected_im": [], "W_abs_min": [], "W_abs_max": [],
            "W_phase_min_deg": [], "W_phase_max_deg": []}
    Sa = mesh.area * ~inside_s
    Sa = Sa / Sa.sum()
    for i, k in enumerate(ks):
        D = np.asarray(aic(float(k)))
        if pressure is None:
            w = wash(float(k), target.pitch_x)
            pc = np.linalg.solve(D, w)
        else:
            pc = pressure(float(k), target.pitch_x)
            w = D @ pc
        if target.level == "box":
            pt = _carried(D, bt[i], inside)
            if method == "pressure":
                g = np.abs(pc) <= tol * np.abs(pc).max()
                with np.errstate(all="ignore"):
                    f = np.where(g, 1.0, pt / pc)
            else:
                g = np.abs(w) <= tol * np.abs(w).max()
                with np.errstate(all="ignore"):
                    f = np.where(g, 1.0, (D @ pt) / w)
            guarded |= g
            f, lim = _limit_c(f, wmin, wmax)
            tl = complex(np.sum(Sa * pt))
        else:
            Ct = np.array([cl_t[i, j] if q == "cl" else cm_t[i, j] for j, q in tgt_rows])
            dC = Ct - S @ pc
            Sx = S * pc[None, :] if method == "pressure" else S @ (np.linalg.inv(D) * w[None, :])
            free = ~guarded
            eps = np.zeros(n, complex)
            lim = np.zeros(n, bool)
            e_f, l_f = _min_change_c(Sx[:, free], dC, T[free], wmin, wmax)
            eps[free] = e_f
            lim[free] = l_f
            f = 1.0 + eps
            okc = np.isfinite(cl_t[i])
            tl = complex(np.sum(cl_t[i][okc] * geo["area"][okc]) / geo["area"][okc].sum())
        F[i] = f
        limited |= lim
        Dc = D / f[None, :] if method == "pressure" else D / f[:, None]
        pk = np.linalg.solve(Dc, w)
        cd, ck = complex(np.sum(Sa * pc)), complex(np.sum(Sa * pk))
        ph = np.degrees(np.angle(f))
        for key, val in (("CL_dlm_re", cd.real), ("CL_dlm_im", cd.imag), ("CL_target_re", tl.real),
                         ("CL_target_im", tl.imag), ("CL_corrected_re", ck.real), ("CL_corrected_im", ck.imag),
                         ("W_abs_min", np.abs(f).min()), ("W_abs_max", np.abs(f).max()),
                         ("W_phase_min_deg", ph.min()), ("W_phase_max_deg", ph.max())):
            freq[key].append(float(val))
    corr = AICCorrection(method, F[0], None, float(target.mach), target.level, limited, guarded, k_list=ks.copy(),
                         factors_k=F)
    boxes = {"box": np.arange(1, n + 1), "strip": np.asarray(mesh.strip_id) + 1, "x": mesh.colloc[:, 0],
             "y": mesh.colloc[:, 1], "limited": limited.astype(int), "guarded": guarded.astype(int)}
    for i in range(ks.size):
        boxes[f"W_re_k{i + 1}"] = F[i].real
        boxes[f"W_im_k{i + 1}"] = F[i].imag
    corr.report = {"summary": {"method": method, "level": target.level, "mach": float(target.mach),
                               "source": target.source, "unsteady": "linear", "pitch_axis_x": float(target.pitch_x),
                               "k_list": [float(x) for x in ks], "boxes": int(n), "limited": int(limited.sum()),
                               "guarded": int(guarded.sum()), "factor_min": float(np.abs(F).min()),
                               "factor_max": float(np.abs(F).max()), "CLalpha_dlm": freq["CL_dlm_re"][0],
                               "CLalpha_target": freq["CL_target_re"][0],
                               "CLalpha_corrected": freq["CL_corrected_re"][0]},
                   "frequencies": {k_: np.asarray(v_, float) for k_, v_ in freq.items()}, "boxes": boxes}
    return corr


def tsd_unsteady_strip_target(surface, mach: float, bref: float, k_list, thickness=None, grid: dict | None = None,
                              steady: dict | None = None, log=print) -> UnsteadyTarget:
    """Unsteady strip target from FLAAP's TSD solver: the thickness mean flow at ``mach`` (computed once), then
    the time-linearised harmonic response at each k of ``k_list`` to the unit pitch ``h = -x`` (axis x = 0) of
    the planform; complex sectional cl and cm (about c/4) of every TSD span station from the solver's own
    generalized-force integration (:func:`tsd_strip_target` is the k = 0 case)."""
    solver = _solved_flow(surface, mach, thickness, grid, steady, log)
    ys = np.asarray(solver.wing_y, float)
    r = np.asarray(surface.root_le, float)
    t = np.asarray(surface.tip_le, float)
    span = float(t[1] - r[1])
    eta = (ys - r[1]) / span
    chord = surface.root_chord + eta * (surface.tip_chord - surface.root_chord)
    xq = r[0] + eta * (t[0] - r[0]) + 0.25 * chord

    def pitch(x, y):
        return -np.asarray(x, float), -np.ones_like(np.asarray(x, float))

    def station(j, moment):
        def f(x, y):
            on = np.isclose(np.asarray(y, float), ys[j], rtol=0, atol=1e-9 * max(abs(span), 1.0))
            if moment:
                return np.where(on, -(np.asarray(x) - xq[j]), 0.0), np.where(on, -1.0, 0.0)
            return on.astype(float), np.zeros(np.shape(x))
        return f
    ns = ys.size
    funcs = [pitch] + [station(j, False) for j in range(ns)] + [station(j, True) for j in range(ns)]
    ks = np.asarray(sorted(float(k) for k in k_list))
    cl = np.zeros((ks.size, ns), complex)
    cm = np.zeros((ks.size, ns), complex)
    for i, k in enumerate(ks):
        Q = np.asarray(solver.generalized_forces(float(k), bref, funcs)[0])
        cl[i] = Q[1:1 + ns, 0] / solver.strip_width / chord
        cm[i] = Q[1 + ns:, 0] / solver.strip_width / chord ** 2
        log(f"  TSD unsteady target at M = {mach:g}, k = {k:g}: |cl| {np.abs(cl[i]).min():.3f} ... "
            f"{np.abs(cl[i]).max():.3f} /rad, phase {np.degrees(np.angle(cl[i])).min():.1f} ... "
            f"{np.degrees(np.angle(cl[i])).max():.1f} deg")
    tgt = UnsteadyTarget(float(mach), ks, 0.0, coord="eta", surface=np.full(ns, -1), pos=eta, cl=cl, cm=cm,
                         source="tsd")
    tgt.tsd = {"eta": eta, "cl": cl, "cm": cm}
    return tgt
