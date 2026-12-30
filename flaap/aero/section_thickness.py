"""Section thickness of the lifting surfaces for the supersonic methods (``aero_method zona7`` / ``piston``).

The linear supersonic methods (ZONA51-type panels, Mach box, first-order piston theory) see a flat plate.  The
thickness of the section changes the local pressure - normalwash relation at second and third order in the
surface slope; this module gives the per-box streamwise half-thickness slope ``Y'`` and the local factors that
carry it into the GAFs.

Sections (``thickness_section`` / ``thickness_sectionN``; t = total thickness / chord, xi = x / c streamwise)
----------------------------------------------------------------------------------------------------------
* ``flat`` / ``none``      no thickness (the linear methods unchanged, bit for bit)
* ``nacaMPXX``             NACA 4-digit thickness XX % (closed trailing edge; the camber digits are not used)
* ``naca65a004``           NACA 65A004 (tabulated ordinates, :func:`flaap.aero.tsd.naca65a004`)
* ``biconvex, T``          parabolic arc ``t = 4 T xi (1 - xi)``
* ``wedge, T [, xm]``      double wedge, ridge at ``xm`` (default 0.5)
* ``bevel, T, Lf [, La]``  flat plate of thickness T with sharp bevelled edges of streamwise length Lf (front)
  and La (aft, default Lf), chord fractions: ``t = T min(1, xi / Lf, (1 - xi) / La)``
* a file of x/c z/c        closed contour (Selig order): ``t = z_upper - z_lower``

The box slope is the secant ``Y' = (t(xi_aft) - t(xi_front)) / (2 (xi_aft - xi_front))`` over the box chord
(the box mean of the slope, also across a slope jump), evaluated per strip with the root / tip section blended
linearly in eta.

Theory
------
Zona7 + thickness (:func:`zona7_thickness_factor`).  Steady second-order (Busemann) 2-D theory in the form of
Van Dyke, NACA Rep. 1183 (1954), eq. 48b (p. 617), upper surface ``Cp = (2/beta) Y' + C2 Y'^2`` with
``C2 = (M^2 N - 2) / beta^2``, ``N = (gamma + 1) M^2 / (2 beta^2)`` (p. 625).  Linearising about the mean
thickness flow (upper slope ``Y' - alpha``, lower ``Y' + alpha``) gives the perturbation pressure jump of a
symmetric section (eq. 56, p. 618, theta terms)::

    dCp = (4 / beta) [1 + C2 beta Y'] w'               (w' = local normalwash per U)

so the thickness multiplies the local linear pressure by ``F = 1 + C2 beta Y'``.  The panel pressures of
ZONA7 are scaled box by box, ``dCp_box = F_box dCp_zona7`` (the stripwise application of the 2-D thickness
correction to the linear 3-D loading, Van Dyke p. 624).  A third-order term from piston theory (below) is
added, ``(gamma + 1)/4 M_n beta_n (Y'^2 + alpha^2)``, so that F tends to the piston factor at high Mach number
(C2 beta -> (gamma + 1) M / 2).  Sweep: simple sweep theory - the 2-D relation is applied in the plane normal
to the local constant-chord-fraction line (sweep Lambda of the box), ``M_n = M cos(Lambda)``,
``Y'_n = Y' / cos(Lambda)``, ``alpha_n = alpha / cos(Lambda)``; where ``M_n <= 1`` (subsonic normal Mach
number: no attached-shock 2-D flow) the box keeps F = 1 and the boxes are counted.  ``thickness_sweep
streamwise`` uses M and the streamwise slope instead (Van Dyke's stripwise form).

Unsteady thickness terms (:func:`zona7_rate_factor`).  The theta-dot part of eq. 56 holds, besides the
quasi-steady term ``F (4/beta)(x - b) theta-dot / U`` that the local factor F gives, the thickness terms
``-4 [2 M^2 (N - 1) Y + (2 - M^2)(M^2 N - 1) x Y'] / beta^4`` that F alone gets wrong (F on the whole linear
pressure: -88 % of the thickness theta-dot lift at M 1.5, -44 % at M 2, -16 % at M 3 for a 4 % biconvex arc).
Splitting the linear pressure into its steady-operator part ``D(0)^-1 w(k)`` (local in supersonic 2-D flow) and
the unsteady remainder ``(D(k)^-1 - D(0)^-1) w(k)`` (``-4 x/beta^3 theta-dot / U`` in 2-D), the factor of the
remainder that reproduces eq. 56 exactly is ``H = 1 + M^2 (N - 1)(2 Y/x + Y') / beta`` (x from the leading
edge; Y half-thickness)::

    dCp = H D(k)^-1 w(k) + (F - H) D(0)^-1 w(k)          (k = 0: F D(0)^-1 w)

(:func:`flaap.aero.supersonic_panel.zona7_gaf_table` ``thickness_rate_factor``).  Exact to second order in
thickness and first order in k in 2-D (plunge is unaffected: its remainder has no thickness term); in 3-D the
same box-by-box (stripwise) application as F, with the normal-plane values under ``thickness_sweep normal``.

Piston theory + thickness (:func:`flaap.aero.supersonic.piston_theory_table`, ``order=3``).  Runyan & Morgan,
NASA TN D-942 (1961), eq. 7 (p. 5): ``Cp = 2 [w/(M V) + (gamma+1)/4 (w/V)^2 + (gamma+1)/12 M (w/V)^3]`` with w
the vertical velocity of the surface point.  Mean upper / lower slopes ``Y' -+ alpha``, linearised in the
motion::

    dCp = (4 / M) [1 + (gamma+1)/2 M Y' + (gamma+1)/4 M^2 (Y'^2 + alpha^2)] w'

Mean incidence enters at third order only (it cancels between the surfaces at second order).  The piston
relation is local in w / V: written in the plane normal to a sweep line (M_n, w / V_n) and referred back to the
free-stream dynamic pressure every term is unchanged, so piston theory needs the streamwise slope and the free
stream Mach number, with no sweep correction.

Van Dyke coefficients and their sweep correction (``piston_coefficients``, :func:`piston_coefficients`), the
MSC Nastran CAERO5 options NTHRY 1 / 2 (MSC Nastran 2023.1 Quick Reference Guide, CAERO5 remark 4, p. 1304;
Aeroelastic Analysis User's Guide pp. 26, 119: the point-pressure coefficients modified to agree with Van Dyke
through second order and to account for sweep).  Writing eq. 7 as ``Cp = (2/M) [C1 l + C2 M l^2 + C3 M^2 l^3]``
(``l = w/V``) the piston values are ``C1 = 1, C2 = (gamma+1)/4, C3 = (gamma+1)/12``; CAERO5 remark 4 gives::

    C1 = M / (M^2 - sec^2 L)^(1/2)
    C2 = [M^4 (gamma + 1) - 4 sec^2 L (M^2 - sec^2 L)] / [4 (M^2 - sec^2 L)^2]

(sec L = 0: piston; sec L = 1: Van Dyke / Busemann 2-D, ``2 C2 = busemann_c2``; L = leading-edge sweep, here
the box sweep of :func:`box_tan_sweep`; C3 keeps the piston value).  Linearised as above::

    dCp = (4 / M) [C1 + 2 M C2 Y' + 3 M^2 C3 (Y'^2 + alpha^2)] w'

With sec L the relation is the 2-D Van Dyke one in the plane normal to the sweep line referred back to the
free stream (the bracket over C1 equals the ``normal`` zona7 factor F).  It needs a supersonic normal Mach
number, ``M cos L > 1`` (Nastran: NTHRY 2 cannot be used with a subsonic leading edge).

Limits: attached shock and small slopes (the series in Y'; ``max_second_order`` = max |C2 beta Y'| should stay
well below 1 - near M = 1 C2 grows like 1 / beta^4 and the series fails as the shock approaches detachment);
low frequency for the zona7 thickness terms (eq. 56 is first order in k; H is applied at every k) and
for piston theory (its thickness factor is quasi-steady: no Y / x Y' theta-dot terms, exact at high M);
inviscid.
"""
from __future__ import annotations

import re
from pathlib import Path
from typing import Callable

import numpy as np

GAMMA_AIR = 1.4

__all__ = ["section", "section_tokens", "split_tip", "box_thickness_slope", "box_le_slope", "box_tan_sweep",
           "check_normal_mach", "busemann_c2", "zona7_thickness_factor", "zona7_rate_factor", "piston_coefficients",
           "piston_thickness_factor"]
PISTON_COEFFICIENTS = ("piston", "van_dyke", "van_dyke_sweep")


def section_tokens(value) -> list[str]:
    """Config value (str or list) -> list of string tokens (commas / blanks separate)."""
    items = value if isinstance(value, (list, tuple)) else [value]
    out = []
    for it in items:
        out += [p for p in re.split(r"[,\s]+", str(it).strip()) if p]
    return out


def split_tip(fields) -> list:
    """Fields after the surface name of ``thickness_sectionN`` -> [root spec] or [root spec, tip spec] (the
    word ``tip`` separates them)."""
    tok = section_tokens(list(fields))
    low = [t.lower() for t in tok]
    if "tip" not in low:
        if not tok:
            raise ValueError("give the section")
        return [tok]
    i = low.index("tip")
    if i == 0 or i == len(tok) - 1 or low.count("tip") > 1:
        raise ValueError("give 'root section, tip, tip section'")
    return [tok[:i], tok[i + 1:]]


def _double_wedge(tc, xm=0.5):
    def t(xi):
        xi = np.clip(np.asarray(xi, float), 0.0, 1.0)
        return tc * np.minimum(xi / xm, (1.0 - xi) / (1.0 - xm))
    return t


def _bevel(tc, lf, la):
    def t(xi):
        xi = np.clip(np.asarray(xi, float), 0.0, 1.0)
        return tc * np.minimum(1.0, np.minimum(xi / lf, (1.0 - xi) / la))
    return t


def _contour(path: str):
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
                continue
    a = np.asarray(rows, float)
    if a.shape[0] < 5:
        raise ValueError(f"section file {path!r}: need a closed contour of at least 5 rows 'x/c z/c'")
    d = np.diff(a[:, 0])
    if not (np.any(d < 0) and np.any(d > 0)):
        raise ValueError(f"section file {path!r} is a mean line (x runs one way): the thickness needs the closed "
                         "contour (upper surface TE -> LE, lower surface LE -> TE)")
    i = int(np.argmin(a[:, 0]))
    up, lo = a[:i + 1][::-1], a[i:]
    up, lo = up[np.argsort(up[:, 0], kind="stable")], lo[np.argsort(lo[:, 0], kind="stable")]
    x0, x1 = float(a[:, 0].min()), float(a[:, 0].max())
    c = x1 - x0
    xs = np.union1d(up[:, 0], lo[:, 0])
    th = (np.interp(xs, up[:, 0], up[:, 1]) - np.interp(xs, lo[:, 0], lo[:, 1])) / c
    xs = (xs - x0) / c
    if np.any(th < -1e-9):
        raise ValueError(f"section file {path!r}: the lower surface lies above the upper one somewhere "
                         "(give the contour upper surface first, Selig order)")

    def t(xi):
        return np.interp(np.clip(np.asarray(xi, float), 0.0, 1.0), xs, np.maximum(th, 0.0))
    return t


def section(value, base=None) -> Callable | None:
    """Total thickness ``t(xi)`` (fraction of the chord) of a section spec (module docstring), or None for a
    flat section.  ``base``: directory for a relative file name."""
    tok = section_tokens(value)
    if not tok or tok[0].lower() in ("flat", "none", "0"):
        if len(tok) > 1:
            raise ValueError(f"section {tok[0]!r} takes no values")
        return None
    kind = tok[0].lower()
    nums = []
    for x in tok[1:]:
        try:
            nums.append(float(x))
        except ValueError:
            raise ValueError(f"section {kind}: {x!r} is not a number") from None

    def need(lo, hi, what):
        if not lo <= len(nums) <= hi:
            raise ValueError(f"section {kind} needs {what}")

    if kind == "naca65a004":
        need(0, 0, "no values")
        from .tsd import naca65a004
        return naca65a004()
    if kind.startswith("naca") and kind[4:].isdigit():
        need(0, 0, "no values (the thickness is in the code)")
        if len(kind) != 8:
            raise ValueError(f"section {kind}: give a NACA 4-digit code nacaMPXX (or naca65a004)")
        tc = int(kind[6:8]) / 100.0
        if tc == 0.0:
            return None
        from .tsd import naca4_thickness
        return naca4_thickness(tc)
    if kind in ("biconvex", "wedge", "bevel"):
        if kind == "biconvex":
            need(1, 1, "the thickness ratio T")
        elif kind == "wedge":
            need(1, 2, "the thickness ratio T [, ridge chord fraction]")
        else:
            need(2, 3, "the thickness ratio T, the front bevel length [, the aft bevel length] (chord fractions)")
        tc = nums[0]
        if not 0.0 <= tc < 0.3:
            raise ValueError(f"section {kind}: thickness ratio {tc:g} outside [0, 0.3) (a fraction, 4 % = 0.04)")
        if tc == 0.0:
            return None
        if kind == "biconvex":
            from .tsd import parabolic_arc
            return parabolic_arc(tc)
        if kind == "wedge":
            xm = nums[1] if len(nums) > 1 else 0.5
            if not 0.0 < xm < 1.0:
                raise ValueError(f"section wedge: ridge position {xm:g} outside (0, 1)")
            return _double_wedge(tc, xm)
        lf = nums[1]
        la = nums[2] if len(nums) > 2 else lf
        if not (0.0 < lf <= 1.0 and 0.0 < la <= 1.0 and lf + la <= 1.0 + 1e-12):
            raise ValueError(f"section bevel: bevel lengths {lf:g}, {la:g} must be in (0, 1] with sum <= 1")
        return _bevel(tc, lf, la)
    if nums:
        raise ValueError(f"unknown section {tok[0]!r}: flat | nacaMPXX | naca65a004 | biconvex, T | wedge, T | "
                         "bevel, T, Lf [, La] | file of x/c z/c (closed contour)")
    p = Path(tok[0])
    if not p.is_absolute() and base is not None:
        p = Path(base) / p
    if not p.is_file():
        raise ValueError(f"unknown section {tok[0]!r}: flat | nacaMPXX | naca65a004 | biconvex, T | wedge, T | "
                         "bevel, T, Lf [, La] | file of x/c z/c (closed contour; no such file)")
    return _contour(str(p))


def box_thickness_slope(mesh, sections) -> np.ndarray:
    """Per box of ``mesh`` (built by :func:`flaap.geometry.build_mesh`): streamwise half-thickness slope
    ``Y'`` (secant over the box chord).  ``sections``: one entry per ``mesh.surfaces``, None (flat) or
    ``(t_root, t_tip)`` thickness callables (blended linearly in eta)."""
    from ..geometry import _box_xi_eta
    if sum(s.nspan * s.nchord for s in mesh.surfaces) != mesh.n:
        raise ValueError("section thickness: the mesh was not built from its surfaces (box count differs)")
    out = np.zeros(mesh.n)
    b = 0
    for s, sec in zip(mesh.surfaces, sections):
        n = s.nspan * s.nchord
        if sec is not None:
            x0, eta = _box_xi_eta(s, 0.0)
            x1, _ = _box_xi_eta(s, 1.0)
            x0, x1 = np.broadcast_arrays(x0, x1, eta)[:2]
            eta = np.broadcast_to(eta, x0.shape)
            dx = np.where(x1 > x0, x1 - x0, 1.0)
            sl = [(np.asarray(f(x1), float) - np.asarray(f(x0), float)) / (2.0 * dx) if f is not None
                  else np.zeros(x0.shape) for f in sec]
            out[b:b + n] = ((1.0 - eta) * sl[0] + eta * sl[1]).ravel()
        b += n
    return out


def box_le_slope(mesh, sections) -> np.ndarray:
    """Per box of ``mesh``: ``Y / xi`` at the box mid-chord, half-thickness over the chord distance from the
    leading edge (both chord fractions; the mean slope of the upper surface from the leading edge to the box),
    blended in eta like :func:`box_thickness_slope`.  It carries Van Dyke's ``2 M^2 (N - 1) Y`` theta-dot term
    into :func:`zona7_rate_factor`."""
    from ..geometry import _box_xi_eta
    if sum(s.nspan * s.nchord for s in mesh.surfaces) != mesh.n:
        raise ValueError("section thickness: the mesh was not built from its surfaces (box count differs)")
    out = np.zeros(mesh.n)
    b = 0
    for s, sec in zip(mesh.surfaces, sections):
        n = s.nspan * s.nchord
        if sec is not None:
            xm, eta = _box_xi_eta(s, 0.5)
            xm, eta = np.broadcast_arrays(xm, eta)
            sl = [0.5 * np.asarray(f(xm), float) / np.maximum(xm, 1e-12) if f is not None else np.zeros(xm.shape)
                  for f in sec]
            out[b:b + n] = ((1.0 - eta) * sl[0] + eta * sl[1]).ravel()
        b += n
    return out


def box_tan_sweep(mesh) -> np.ndarray:
    """Per box: tan of the sweep of the local constant-chord-fraction line (mean of the box's front and aft
    edges, measured in the plane of the box)."""
    c = np.asarray(mesh.corners, float)

    def tan(e):
        return e[:, 0] / np.maximum(np.hypot(e[:, 1], e[:, 2]), 1e-300)
    return 0.5 * (tan(c[:, 1] - c[:, 0]) + tan(c[:, 2] - c[:, 3]))


def check_normal_mach(mesh, mach: float, tan_sweep=None, what: str = "piston_coefficients van_dyke_sweep"):
    """Raise ValueError when a box has a subsonic normal Mach number, ``M cos(sweep) <= 1`` (sweep of the box's
    constant-chord-fraction line, :func:`box_tan_sweep`, in the plane of the box), naming each such surface, its
    number of boxes and largest sweep, and the Mach number ``sec(sweep)`` above which it becomes valid."""
    t = box_tan_sweep(mesh) if tan_sweep is None else np.broadcast_to(np.asarray(tan_sweep, float), (mesh.n,))
    s2 = 1.0 + t * t
    bad = mach * mach - s2 <= 1e-9
    if not np.any(bad):
        return
    sid = np.asarray(getattr(mesh, "surface_id", np.zeros(mesh.n, int)))
    names = [getattr(s, "name", f"surface{i + 1}") for i, s in enumerate(getattr(mesh, "surfaces", []))]
    parts = []
    for i in np.unique(sid[bad]):
        sel = bad & (sid == i)
        name = names[int(i)] if int(i) < len(names) else f"surface {int(i) + 1}"
        parts.append(f"{name}: {int(sel.sum())} of {int((sid == i).sum())} boxes, sweep up to "
                     f"{np.degrees(np.arctan(np.abs(t[sel]).max())):.1f} deg, valid for M > "
                     f"{float(np.sqrt(s2[sid == i].max())):.4g}")
    raise ValueError(f"{what} at M = {mach:g}: M cos(sweep) <= 1 (subsonic normal Mach number) on "
                     f"{int(bad.sum())} box(es) - {'; '.join(parts)}. The Van Dyke sweep correction needs a "
                     "supersonic normal Mach number on every box (Nastran: NTHRY 2 cannot be used with a subsonic "
                     "leading edge); use piston_coefficients van_dyke or piston, or a higher Mach number")


def busemann_c2(mach, gamma: float = GAMMA_AIR):
    """Second-order coefficient of Busemann's 2-D theory, ``Cp = (2/beta) d + C2 d^2`` (Van Dyke, NACA Rep. 1183,
    eq. 48b and p. 625): ``C2 = (M^2 N - 2) / beta^2``, ``N = (gamma + 1) M^2 / (2 beta^2)``."""
    m2 = np.asarray(mach, float) ** 2
    b2 = m2 - 1.0
    return (m2 * (0.5 * (gamma + 1.0) * m2 / b2) - 2.0) / b2


def zona7_thickness_factor(mach: float, slope, tan_sweep=0.0, alpha: float = 0.0, gamma: float = GAMMA_AIR,
                           sweep: str = "normal"):
    """Per-box pressure factor F of zona7 + thickness (module docstring) and a dict of diagnostics:
    ``n_subsonic_normal`` (boxes left at F = 1 because M_n <= 1), ``min_normal_mach``, ``max_second_order``
    (max |C2 beta Y'| in the normal plane), ``F_min`` / ``F_max``.  ``slope``: streamwise Y' per box;
    ``alpha`` [rad]: mean incidence (third-order term)."""
    ys = np.asarray(slope, float)
    tl = np.broadcast_to(np.asarray(tan_sweep, float), ys.shape)
    if sweep == "streamwise":
        cosl = np.ones_like(ys)
    elif sweep == "normal":
        cosl = 1.0 / np.sqrt(1.0 + tl * tl)
    else:
        raise ValueError("thickness sweep must be 'normal' or 'streamwise'")
    mn = mach * cosl
    ok = mn > 1.0 + 1e-9
    F = np.ones_like(ys)
    if np.any(ok):
        m, c = mn[ok], cosl[ok]
        bn = np.sqrt(m * m - 1.0)
        yn, an = ys[ok] / c, alpha / c
        F[ok] = 1.0 + busemann_c2(m, gamma) * bn * yn + 0.25 * (gamma + 1.0) * m * bn * (yn * yn + an * an)
        so = float(np.max(np.abs(busemann_c2(m, gamma) * bn * yn)))
    else:
        so = 0.0
    info = {"n_subsonic_normal": int(np.count_nonzero(~ok & (ys != 0.0))), "min_normal_mach": float(mn.min()),
            "max_second_order": so, "F_min": float(F.min()), "F_max": float(F.max())}
    return F, info


def zona7_rate_factor(mach: float, slope, le_slope, tan_sweep=0.0, gamma: float = GAMMA_AIR,
                      sweep: str = "normal"):
    """Per-box factor H of the unsteady part of the zona7 + thickness pressure (module docstring, "Unsteady
    thickness terms"): ``H = 1 + M^2 (N - 1) (2 Y/xi + Y') / beta`` with ``Y/xi`` from :func:`box_le_slope`
    and ``Y'`` the streamwise half-thickness slope; in the plane normal to the box sweep (``sweep normal``)
    with ``M_n``, ``beta_n`` and both slopes divided by ``cos(Lambda)``.  H = 1 where ``M_n <= 1``."""
    ys = np.asarray(slope, float)
    yl = np.broadcast_to(np.asarray(le_slope, float), ys.shape)
    tl = np.broadcast_to(np.asarray(tan_sweep, float), ys.shape)
    if sweep == "streamwise":
        cosl = np.ones_like(ys)
    elif sweep == "normal":
        cosl = 1.0 / np.sqrt(1.0 + tl * tl)
    else:
        raise ValueError("thickness sweep must be 'normal' or 'streamwise'")
    mn = mach * cosl
    ok = mn > 1.0 + 1e-9
    H = np.ones_like(ys)
    if np.any(ok):
        m2 = mn[ok] ** 2
        bn = np.sqrt(m2 - 1.0)
        N = 0.5 * (gamma + 1.0) * m2 / (bn * bn)
        H[ok] = 1.0 + m2 * (N - 1.0) * (2.0 * yl[ok] + ys[ok]) / (bn * cosl[ok])
    return H


def piston_coefficients(mach: float, kind: str = "piston", tan_sweep=0.0, gamma: float = GAMMA_AIR):
    """Point-pressure coefficients ``(C1, C2, C3)`` (arrays shaped like ``tan_sweep``) of
    ``Cp = (2/M) [C1 l + C2 M l^2 + C3 M^2 l^3]`` (module docstring): ``piston`` (TN D-942 eq. 7),
    ``van_dyke`` (CAERO5 remark 4 with sec L = 1, Nastran NTHRY 1) or ``van_dyke_sweep`` (sec^2 L = 1 + tan^2 L,
    NTHRY 2).  Raises ValueError where ``M^2 <= sec^2 L`` (subsonic normal Mach number)."""
    t = np.asarray(tan_sweep, float)
    c3 = np.full(t.shape, (gamma + 1.0) / 12.0)
    if kind == "piston":
        return np.ones(t.shape), np.full(t.shape, 0.25 * (gamma + 1.0)), c3
    if kind == "van_dyke":
        s2 = np.ones(t.shape)
    elif kind == "van_dyke_sweep":
        s2 = 1.0 + t * t
    else:
        raise ValueError(f"piston coefficients must be one of {', '.join(PISTON_COEFFICIENTS)} (got {kind!r})")
    d = mach * mach - s2
    if np.any(d <= 1e-9):
        raise ValueError(f"piston coefficients {kind}: M cos(sweep) <= 1 on {int(np.count_nonzero(d <= 1e-9))} "
                         f"box(es) (M = {mach:g}, max sweep {np.degrees(np.arctan(np.abs(t).max())):.1f} deg; valid "
                         f"for M > sec(max sweep) = {float(np.sqrt(s2.max())):.4g}): the Van Dyke coefficients need a "
                         "supersonic normal Mach number (Nastran: NTHRY 2 cannot be used with a subsonic leading "
                         "edge); use piston")
    m2 = mach * mach
    return mach / np.sqrt(d), (m2 * m2 * (gamma + 1.0) - 4.0 * s2 * d) / (4.0 * d * d), c3


def piston_thickness_factor(mach: float, slope, alpha: float = 0.0, gamma: float = GAMMA_AIR,
                            coefficients: str = "piston", tan_sweep=0.0, slope_sq=None):
    """Third-order piston-theory factor (TN D-942 eq. 7 linearised about the mean slopes ``Y' -+ alpha``),
    ``dCp = (4/M) * factor * w'``: ``1 + (gamma+1)/2 M Y' + (gamma+1)/4 M^2 (Y'^2 + alpha^2)``.  With
    ``coefficients`` van_dyke / van_dyke_sweep: ``C1 + 2 M C2 Y' + 3 M^2 C3 (Y'^2 + alpha^2)``
    (:func:`piston_coefficients`; C1 = 1 for piston).  ``alpha`` may be given per box.  ``slope_sq``: box mean of
    ``Y'^2`` when it is known apart from the box mean of ``Y'`` (CAERO5 thickness integrals I4 .. I6)."""
    y = np.asarray(slope, float)
    y2 = y * y if slope_sq is None else np.asarray(slope_sq, float)
    if coefficients == "piston":
        return 1.0 + 0.5 * (gamma + 1.0) * mach * y + 0.25 * (gamma + 1.0) * mach * mach * (y2 + alpha * alpha)
    c1, c2, c3 = piston_coefficients(mach, coefficients, np.broadcast_to(np.asarray(tan_sweep, float), y.shape),
                                     gamma)
    return c1 + 2.0 * mach * c2 * y + 3.0 * mach * mach * c3 * (y2 + alpha * alpha)
