"""Wing sections for the transonic small-disturbance (TSD) mean flow: section files and spanwise lofting.

The TSD solvers (:class:`flaap.aero.tsd.TSDSolver`, :class:`flaap.aero.tsd_lifting.LiftingTSDSolver`) need, at every
wing node, the slope of the thickness and of the camber line: the wall condition is
``dz_u/dx = t'/2 + z_c' - alpha`` on the upper and ``-dz_l/dx = t'/2 - z_c' + alpha`` on the lower surface (thin-wing
boundary condition on the mean plane).  This module supplies them for

* **analytic sections** - the names of ``tsd_thickness`` / ``tsd_camber`` (``flat``, ``naca65a004``, ``nacaMPXX``,
  ``biconvexXX``); ``nacaMPXX`` gives camber *and* thickness, the thickness callables are those of
  :mod:`flaap.aero.tsd`, the camber line that of :func:`flaap.aero.tsd_lifting.naca4_camber`;
* **section coordinate files** (:func:`read_section_file`) - the two common text layouts, decided from the data and
  not from the file name:

  - *one loop* ("Selig"): trailing edge -> upper surface -> leading edge -> lower surface -> trailing edge
    (x falls to the leading edge, then rises);
  - *two blocks* ("Lednicer"): upper surface leading edge -> trailing edge, then lower surface leading edge ->
    trailing edge (x rises in each block; a blank line between the blocks and a header ``n_upper n_lower`` are
    accepted, but the split is taken from the data when it is absent).

  Optional first line = name (any text), optional point-count line.  Which surface is the upper one is decided from
  the geometry (the one with the larger mean ordinate), so a loop written the other way round still gives positive
  thickness.  Anything else (3 columns, text inside the data, x neither falling-then-rising nor two rising blocks, a
  trailing edge upstream of the leading edge, fewer than 5 points per surface, a lower surface above the upper
  one) is refused with a sentence that names the file, says what was expected and what was found, with the line.
* **spanwise lofting** (:class:`SectionField`): stations ``(eta_i, section_i)`` with ``eta`` = span fraction of the
  surface (0 root, 1 tip).  Between stations the surface ordinates ``z_u(xi)``, ``z_l(xi)`` are interpolated
  linearly in ``eta`` at the same chord fraction (straight lofting), which is the same as linear blending of the
  thickness and of the camber.

Normalisation and incidence
---------------------------
The leading edge is the point farthest from the trailing-edge midpoint; the chord line leading edge -> trailing-edge
midpoint is mapped to ``xi in [0, 1]``, ``zeta`` is measured normal to it, both divided by the chord length.  A file
whose chord line is inclined carries an incidence.  It is removed (the section is rotated back) and kept in
``Section.removed_incidence_deg``: **positive nose up**, i.e. a trailing edge lower than the leading edge (rotation
``r_y`` positive nose-up, as everywhere in FLAAP; ``tests/test_tsd_sections.py`` pins the sign with a rotated
NACA 0012).  The route reports it ("section file X: chord line inclined by a deg, removed; enter it as twist /
incidence") and writes it to ``results.txt``: it does not enter the TSD solution, enter it through ``incidenceN`` /
``twistN``.

Interpolation and the leading edge
----------------------------------
Each surface is interpolated by a cubic spline in ``s = sqrt(xi)`` (the round leading edge makes ``z ~ s`` smooth,
whereas ``z(xi)`` has a square-root singularity), and the slopes are ``dz/dxi = (dz/ds) / (2 s)``.  The slope of
the thickness therefore tends to infinity like ``1/s`` at the blunt leading edge, exactly as for the analytic NACA
thickness (:func:`flaap.aero.tsd.naca4_thickness` clips ``xi`` at 1e-12 in its slope).  The slope is evaluated only
at the wing nodes of the solver, ``xi = (u - u_le) / (u_te - u_le)`` with ``u = (m + 1/2)/nchord`` and
``u_le = -0.85/nchord``, so the smallest chord fraction is about 1.35/nchord (0.056 for 24 chordwise nodes; smaller
by the factor ``le_refine`` when the solver refines the grid at the leading edge) and the
singularity is never sampled.  The same clip at ``xi = 1e-8`` is used here.  The trailing edge keeps the finite
thickness the file gives (the ordinates are not closed).  A spline goes through the data points: a file with noisy
ordinates gives a noisy slope (the solvers average it over each cell, next section), give smooth coordinates
(60 - 100 points per side, cosine spacing).

Averaged slopes of section files
--------------------------------
The TSD solvers take the slopes of a section *file* averaged over the chordwise cell of each wing node
(``SectionField.thickness_slope(xi, eta, h)``, ``h`` = cell width in ``xi``).  The average is taken in
``s = sqrt(xi)``, where the spline is smooth: ``dz/dxi = (z((s+w)^2) - z((s-w)^2)) / (2 w) / (2 s)`` with
``w = min(h / (4 s), s/2, 1 - s)`` (one cell in ``xi``; the window shrinks to the point slope at the trailing edge).
Coordinates sliced from a CAD surface or mesh are piecewise linear; the spline through their kinks has a wavy
slope, and sampling that slope at the nodes aliased it: the CRM wing (JAXA sections sliced from the model surface)
gave a thin-airfoil zero-lift angle of -0.3 / 4.0 / 1.2 / 5.3 deg at 20 / 40 / 80 / 160 chordwise nodes and a
lifting-TSD CL that changed by 30 - 50 % between 40 and 80 nodes.  Averaging in ``xi`` instead of ``s`` raised the
slope of a round leading edge (``1/sqrt(xi)``) at the first nodes, and a cell average that is cut at the trailing
edge converged slowly, because the solver places the leading edge 0.85 cell ahead of the first node and the
trailing edge 0.85 into the last cell for the point slope.  Analytic sections are smooth and keep the point slope
(unchanged results).

Limits: the sections enter as slopes of a thin wing (no grid deformation), inviscid.
"""
from __future__ import annotations

import hashlib
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Sequence

import numpy as np
from scipy.interpolate import CubicSpline

__all__ = ["SectionError", "SectionListError", "Section", "SectionField", "read_section_file", "load_section", "is_analytic_name",
           "analytic_section", "parse_sections_spec", "from_deck", "panel_field", "section_hash", "XI_MIN"]

XI_MIN = 1e-8                                       # slope clip near the leading edge (see module notes)
_FLAT = ("flat", "none", "0")
_XI_FP = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, 65)))        # chord fractions of the fingerprint
_XI_TC = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, 801)))       # chord fractions of the t/c maximum


class SectionError(ValueError):
    """A section file or a section specification that cannot be used (the message is a sentence for the user)."""


class SectionListError(SectionError):
    """The list of span stations of a :class:`SectionField` is wrong (not the content of a section file)."""


def _check_etas(eta) -> None:
    eta = np.asarray(eta, float)
    if not eta.size:
        raise SectionListError("Give at least one section.")
    if eta.size > 1:
        if not np.all(np.isfinite(eta)) or np.any(np.diff(eta) <= 0):
            raise SectionListError("The span fractions of the sections must increase strictly, e.g. 0 0.4 1.")
        if abs(eta[0]) > 1e-12 or abs(eta[-1] - 1.0) > 1e-12:
            raise SectionListError(f"The span fractions must run from 0 (root) to 1 (tip); found {eta[0]:g} "
                                   f"... {eta[-1]:g}.")


# ------------------------------------------------------------------ one section
@dataclass
class Section:
    """One wing section: ``thickness(xi)`` total thickness / chord and ``camber(xi)`` mean line / chord (callables
    with ``.slope``: ``thickness.slope = d(t/2)/dxi`` like :mod:`flaap.aero.tsd`, ``camber.slope = dz_c/dxi``; None =
    no thickness / no camber)."""
    name: str
    thickness: Callable | None = None
    camber: Callable | None = None
    source: str = ""                                 # file path or analytic name
    removed_incidence_deg: float = 0.0               # positive nose up (module notes)
    is_file: bool = False

    @property
    def tc_max(self) -> float:
        """Largest thickness / chord."""
        return 0.0 if self.thickness is None else float(np.max(self.thickness(_XI_TC)))

    @property
    def camber_max(self) -> float:
        """Largest absolute camber / chord."""
        return 0.0 if self.camber is None else float(np.max(np.abs(self.camber(_XI_TC))))

    def fingerprint(self) -> bytes:
        """Bytes that change when the shape changes (thickness and camber sampled on a fixed chord grid)."""
        t = np.zeros_like(_XI_FP) if self.thickness is None else np.asarray(self.thickness(_XI_FP), float)
        c = np.zeros_like(_XI_FP) if self.camber is None else np.asarray(self.camber(_XI_FP), float)
        return np.round(np.r_[t, c], 9).tobytes()


def _fn(f: Callable, df: Callable, clip=(0.0, 1.0)) -> Callable:
    f.slope = df
    return f


def _slope_of(section: "Section", f: Callable | None, h, scale: float) -> Callable | None:
    """Slope function of ``f`` (thickness: ``scale`` 1/2, camber: 1) for :class:`SectionField`: the point slope, or
    for a section file with a cell width ``h`` the slope averaged over the cell in ``s = sqrt(xi)`` (module notes,
    "Averaged slopes of section files")."""
    if f is None:
        return None
    if h is None or not section.is_file:
        return f.slope
    h = np.asarray(h, float)            # one width, or one per chordwise node

    def window(xi):
        s = np.sqrt(np.clip(np.asarray(xi, float), XI_MIN, 1.0))
        w = np.maximum(np.minimum(np.minimum(0.25 * h / s, 0.5 * s), 1.0 - s), 1e-9)
        dz = np.asarray(f((s + w) ** 2), float) - np.asarray(f((s - w) ** 2), float)
        return scale * dz / (2.0 * w) / (2.0 * s)
    return window


# ------------------------------------------------------------------ analytic names
_NACA4 = re.compile(r"naca(\d)(\d)(\d\d)$")
_NAME = re.compile(r"(flat|none|0|naca65a004|naca\d+|biconvex[0-9.]*)$")


def is_analytic_name(name) -> bool:
    """True for the section names ``tsd_thickness`` / ``tsd_camber`` have always accepted (so that a file name is
    anything else): flat | none | 0 | naca65a004 | naca<digits> | biconvex<number>."""
    return _NAME.match(str(name).strip().lower()) is not None


def analytic_section(name: str) -> Section:
    """Section of an analytic name: ``flat``, ``naca65a004`` (thickness), ``nacaMPXX`` (NACA 4-digit camber line
    M, P and thickness XX), ``biconvexXX`` (parabolic arc, XX %)."""
    from .tsd import naca4_thickness, naca65a004, parabolic_arc
    from .tsd_lifting import naca4_camber
    low = str(name).strip().lower()
    if low in _FLAT:
        return Section(low, None, None, source=low)
    if low == "naca65a004":
        return Section(low, naca65a004(), None, source=low)
    m = _NACA4.match(low)
    if m:
        mc, pc, tc = int(m.group(1)) / 100.0, int(m.group(2)) / 10.0, int(m.group(3)) / 100.0
        if mc > 0 and pc == 0:
            raise SectionError(f"Section {name!r}: a camber without a camber position (second digit 0).")
        return Section(low, naca4_thickness(tc) if tc > 0 else None, naca4_camber(mc, pc) if mc > 0 else None,
                       source=low)
    if low.startswith("biconvex"):
        try:
            tc = float(low[8:]) / 100.0
        except ValueError:
            raise SectionError(f"Section {name!r}: give the thickness in percent after 'biconvex', e.g. "
                               "biconvex4.") from None
        return Section(low, parabolic_arc(tc) if tc > 0 else None, None, source=low)
    raise SectionError(f"Unknown section {name!r}: give flat, naca65a004, a NACA 4-digit name such as naca2412, "
                       "biconvexXX or the path of a section coordinate file.")


# ------------------------------------------------------------------ section files
def _numbers(tokens):
    try:
        return [float(t) for t in tokens]
    except ValueError:
        return None


def _read_rows(path: Path):
    """-> (name, counts or None, points (n, 2), their line numbers)."""
    try:
        text = path.read_text(encoding="utf-8-sig", errors="replace")
    except OSError as e:
        raise SectionError(f"Section file {path.name}: cannot be read ({e.strerror or e}).") from None
    name, counts, pts, lines = None, None, [], []
    for ln, raw in enumerate(text.splitlines(), 1):
        line = raw.strip()
        if not line or line[0] in "#%":
            continue
        tok = line.replace(",", " ").replace(";", " ").split()
        num = _numbers(tok)
        if num is None:
            if pts or counts is not None or name is not None:
                raise SectionError(f"Section file {path.name}, line {ln}: expected two numbers 'x z' per line, "
                                   f"found text {line[:40]!r}.")
            name = line
            continue
        if not pts and counts is None and all(x == int(x) and x >= 5 for x in num) and len(num) in (1, 2):
            counts = [int(x) for x in num]                  # point-count header ("61" or "61. 61.")
            continue
        if len(num) != 2:
            raise SectionError(f"Section file {path.name}, line {ln}: expected two numbers 'x z' per line, found "
                               f"{len(num)}.")
        if not np.isfinite(num).all():
            raise SectionError(f"Section file {path.name}, line {ln}: a coordinate is not finite.")
        pts.append(num)
        lines.append(ln)
    if len(pts) < 10:
        raise SectionError(f"Section file {path.name}: expected at least 10 coordinate lines 'x z' (a loop or two "
                           f"blocks), found {len(pts)}.")
    if counts is not None:
        want = counts[0] if len(counts) == 1 else counts[0] + counts[1]
        if want != len(pts):
            raise SectionError(f"Section file {path.name}: the point-count line says {want} points, found "
                               f"{len(pts)} coordinate lines.")
    return name, counts, np.asarray(pts, float), np.asarray(lines)


def _layout(path: Path, P, lines, counts):
    """-> ('loop', None) | ('blocks', n_first_block), decided from the data."""
    x = P[:, 0]
    n = x.size
    rng = float(x.max() - x.min())
    if rng <= 0:
        raise SectionError(f"Section file {path.name}: all x are equal, no chord.")
    tol = 1e-9 * rng
    dx = np.diff(x)
    if counts is not None and len(counts) == 2:
        return "blocks", counts[0]
    i = int(np.argmin(dx))
    if dx[i] < -0.3 * rng and np.all(dx[:i] >= -tol) and np.all(dx[i + 1:] >= -tol):
        return "blocks", i + 1
    j = int(np.argmin(x))
    if 0 < j < n - 1 and np.all(dx[:j] <= tol) and np.all(dx[j:] >= -tol):
        return "loop", None
    bad = np.nonzero((dx[:j] > tol) if 0 < j < n - 1 else (dx < -tol))[0]
    where = f", first reversal at line {int(lines[bad[0] + 1])}" if bad.size else ""
    raise SectionError(f"Section file {path.name}: expected one loop (trailing edge -> upper surface -> leading edge "
                       f"-> lower surface -> trailing edge, x falls then rises) or two blocks (upper then lower "
                       f"surface, each leading edge -> trailing edge, x rising); found an x sequence that is "
                       f"neither{where}.")


def read_section_file(path, name: str | None = None) -> Section:
    """Read a section coordinate file (module docstring) into a :class:`Section` with a normalised chord line
    (``xi`` in [0, 1]), the incidence of an inclined chord line removed and kept in ``removed_incidence_deg``."""
    p = Path(path)
    if not p.is_file():
        raise SectionError(f"Section file {p.name}: not found ({p}).")
    hdr, counts, P, lines = _read_rows(p)
    kind, nfirst = _layout(p, P, lines, counts)
    n = len(P)
    if kind == "loop":
        te = 0.5 * (P[0] + P[-1])
    else:
        if not 5 <= nfirst <= n - 5:
            raise SectionError(f"Section file {p.name}: the two blocks need at least 5 points each, found "
                               f"{nfirst} and {n - nfirst}.")
        te = 0.5 * (P[nfirst - 1] + P[-1])
    d = np.hypot(*(P - te).T)
    ile = int(np.argmax(d))
    le = P[ile]
    c = te - le
    chord = float(np.hypot(*c))
    if chord <= 0 or c[0] <= 0:
        raise SectionError(f"Section file {p.name}: the trailing edge (mid-point of the end points) lies "
                           "upstream of the leading edge (the farthest point from it); expected a section with "
                           "x running from the leading edge to the trailing edge.")
    ch = c / chord
    nrm = np.array([-ch[1], ch[0]])
    Q = P - le
    xi = (Q @ ch) / chord
    ze = (Q @ nrm) / chord
    angle = float(np.degrees(np.arctan2(-c[1], c[0]))) + 0.0   # positive nose up: TE lower than LE
    if kind == "loop":
        if not 0 < ile < n - 1:
            raise SectionError(f"Section file {p.name}: the leading edge (farthest point from the trailing edge) "
                               "is an end point of the loop; expected it inside, between the two surfaces.")
        first, second = (xi[:ile + 1], ze[:ile + 1]), (xi[ile:], ze[ile:])
    else:
        for blk, label in ((0, "first"), (nfirst, "second")):
            if np.hypot(*(P[blk] - le)) > 0.02 * chord:
                raise SectionError(f"Section file {p.name}, line {int(lines[blk])}: the {label} block does not "
                                   "start at the leading edge (the farthest point from the trailing edge); "
                                   "expected both blocks to run from the leading edge to the trailing edge.")
        first, second = (xi[:nfirst], ze[:nfirst]), (xi[nfirst:], ze[nfirst:])

    def surface(a, what):
        o = np.argsort(a[0], kind="stable")
        x_, z_ = np.clip(a[0][o], 0.0, 1.0), a[1][o]
        keep = np.r_[True, np.diff(x_) > 1e-10]
        x_, z_ = x_[keep], z_[keep]
        if x_.size < 5:
            raise SectionError(f"Section file {p.name}: the {what} surface has {x_.size} distinct chord positions, "
                               "expected at least 5.")
        return x_, z_

    a1, a2 = surface(first, "first"), surface(second, "second")
    grid = np.linspace(0.02, 0.98, 97)
    if np.mean(np.interp(grid, *a1) - np.interp(grid, *a2)) < 0:
        a1, a2 = a2, a1                                       # the loop / block order was lower first
    (xu, zu), (xl, zl) = a1, a2
    su, sl = np.sqrt(xu), np.sqrt(xl)
    Su, Sl = CubicSpline(su, zu), CubicSpline(sl, zl)
    dSu, dSl = Su.derivative(), Sl.derivative()
    su_rng, sl_rng = (su[0], su[-1]), (sl[0], sl[-1])

    def sv(S, rng, x_):
        s = np.clip(np.sqrt(np.clip(np.asarray(x_, float), 0.0, 1.0)), *rng)
        return S(s)

    def sd(dS, rng, x_):
        s = np.clip(np.sqrt(np.clip(np.asarray(x_, float), XI_MIN, 1.0)), max(rng[0], np.sqrt(XI_MIN)), rng[1])
        return dS(s) / (2.0 * s)

    def zu_(x_): return sv(Su, su_rng, x_)
    def zl_(x_): return sv(Sl, sl_rng, x_)
    def dzu_(x_): return sd(dSu, su_rng, x_)
    def dzl_(x_): return sd(dSl, sl_rng, x_)

    tf = _fn(lambda x_: zu_(x_) - zl_(x_), lambda x_: 0.5 * (dzu_(x_) - dzl_(x_)))
    cf = _fn(lambda x_: 0.5 * (zu_(x_) + zl_(x_)), lambda x_: 0.5 * (dzu_(x_) + dzl_(x_)))
    tmin = float(np.min(tf(_XI_TC)))
    if tmin < -1e-3:
        raise SectionError(f"Section file {p.name}: the lower surface lies above the upper one (thickness "
                           f"{tmin:.4f} of the chord somewhere); expected an upper surface above the lower.")
    cam = None if float(np.max(np.abs(cf(_XI_TC)))) < 1e-9 else cf
    return Section(name or hdr or p.stem, tf, cam, source=str(p), removed_incidence_deg=angle, is_file=True)


def load_section(spec, base_dir=None) -> Section:
    """Section of ``spec``: an analytic name or a section file (relative to ``base_dir``)."""
    s = str(spec).strip()
    if is_analytic_name(s):
        return analytic_section(s)
    p = Path(s)
    if not p.is_absolute() and base_dir is not None:
        p = Path(base_dir) / p
    if not p.is_file():
        raise SectionError(f"Section {s!r}: neither a section name (flat, naca65a004, a NACA 4-digit name such as "
                           f"naca2412, biconvexXX) nor an existing section coordinate file ({p}).")
    return read_section_file(p, name=Path(s).name)


# ------------------------------------------------------------------ spanwise field
class SectionField:
    """Sections along the span, ``stations = [(eta_i, Section_i)]``, ``eta`` = span fraction (0 root, 1 tip).

    ``eta`` strictly increasing, first 0 and last 1; a single station = the same section on the whole span.
    Between stations ``z_u(xi)`` and ``z_l(xi)`` are interpolated linearly in ``eta`` at the same chord fraction
    (straight lofting), i.e. thickness and camber are blended linearly.  All methods take ``xi`` (chord fraction)
    and ``eta`` broadcastable arrays, e.g. the solver's ``(nspan, nchord)`` node arrays and ``(nspan, 1)``; ``eta``
    outside [0, 1] takes the end section."""

    def __init__(self, stations: Sequence[tuple[float, Section]]):
        st = [(float(e), s) for e, s in stations]
        eta = np.array([e for e, _ in st])
        _check_etas(eta)
        self.eta = eta
        self.sections = [s for _, s in st]

    @classmethod
    def uniform(cls, section: Section) -> "SectionField":
        return cls([(0.0, section)])

    # -- state
    @property
    def has_thickness(self) -> bool:
        return any(s.thickness is not None for s in self.sections)

    @property
    def has_camber(self) -> bool:
        return any(s.camber is not None for s in self.sections)

    def _blend(self, xi, eta, get):
        xi = np.asarray(xi, float)
        eta = np.asarray(eta, float)
        out = np.zeros(np.broadcast(xi, eta).shape)
        n = len(self.sections)
        for i, s in enumerate(self.sections):
            f = get(s)
            if f is None:
                continue
            if n == 1:
                w = np.ones_like(eta)
            else:
                e = np.zeros(n)
                e[i] = 1.0
                w = np.interp(eta, self.eta, e)
            if not np.any(w):
                continue
            out = out + w * np.asarray(f(xi), float)
        return out

    # -- shape
    def thickness(self, xi, eta):
        """Total thickness / chord ``t(xi, eta)``."""
        return self._blend(xi, eta, lambda s: s.thickness)

    def camber(self, xi, eta):
        """Camber line / chord ``z_c(xi, eta)``."""
        return self._blend(xi, eta, lambda s: s.camber)

    def thickness_slope(self, xi, eta, h=None):
        """``d(t/2)/dxi`` (the upper-surface slope of the thickness; the quantity of ``TSDSolver._thickness_slope``).
        ``h`` = chordwise cell width of the nodes ``xi``: a section *file* then gives the slope averaged over the
        cell (module notes, "Cell-averaged slopes"); analytic sections keep the point slope."""
        return self._blend(xi, eta, lambda s: _slope_of(s, s.thickness, h, 0.5))

    def camber_slope(self, xi, eta, h=None):
        """``dz_c/dxi`` (``h`` as in :meth:`thickness_slope`)."""
        return self._blend(xi, eta, lambda s: _slope_of(s, s.camber, h, 1.0))

    def tc_max(self, eta) -> np.ndarray:
        """Largest thickness / chord at span fraction ``eta`` (scalar or array)."""
        e = np.atleast_1d(np.asarray(eta, float))
        out = np.array([float(np.max(self.thickness(_XI_TC, x))) for x in e])
        return out if np.ndim(eta) else float(out[0])

    # -- reporting / identity
    def rows(self) -> list[dict]:
        """One row per station for the results file: eta, source, t/c max, camber max, removed incidence."""
        return [{"eta": float(e), "section": s.name, "source": s.source, "tc_max": s.tc_max,
                 "camber_max": s.camber_max, "removed_incidence_deg": s.removed_incidence_deg}
                for e, s in zip(self.eta, self.sections)]

    @property
    def tc_max_all(self) -> float:
        return max(s.tc_max for s in self.sections)

    def fingerprint(self) -> str:
        h = hashlib.sha256(b"section-field")
        h.update(np.round(self.eta, 12).tobytes())
        if any(s.is_file for s in self.sections):
            h.update(b"cell-averaged file slopes")    # tables stored with the point-sampled file slopes are refused
        for s in self.sections:
            h.update(s.fingerprint())
        return h.hexdigest()[:16]


def from_deck(value) -> bool:
    """True for the word ``deck``: the sections come from the PAFOIL7 cards of the ZAERO deck in ``aero_deck``."""
    return [t.lower() for t in _tokens(value)] == ["deck"] if value is not None else False


def panel_field(surface, sections: dict) -> SectionField:
    """Sections along ``surface`` from the ``(root, tip)`` pairs of its panels (``sections[name]``; a panel that is not
    listed is flat).  Where the section changes at a kink, two stations next to each other keep the step."""
    panels = getattr(surface, "panels", None) or [surface]
    if len(panels) > 1:
        yb = np.asarray(surface.breaks, float)[:, 0]
        eta = (yb - yb[0]) / (yb[-1] - yb[0])
    else:
        eta = np.array([0.0, 1.0])
    flat, st = Section("flat", source="flat"), []
    for k, p in enumerate(panels):
        root, tip = sections.get(p.name, (flat, flat))
        if not st:
            st.append((0.0, root))
        elif st[-1][1].fingerprint() != root.fingerprint():
            st.append((float(eta[k]) + 1e-6, root))
        st.append((1.0 if k == len(panels) - 1 else float(eta[k + 1]), tip))
    return SectionField(st)


def parse_sections_spec(tokens, base_dir=None) -> SectionField:
    """Config value of ``tsd_sections`` (list or string: ``eta section eta section ...``) -> :class:`SectionField`.
    ``section`` = analytic name or file path (relative to ``base_dir``)."""
    tok = _tokens(tokens)
    if len(tok) < 2 or len(tok) % 2:
        raise SectionListError("Give the sections as pairs 'span fraction, section' (an even number of entries), e.g. "
                           "0 root.dat 1 tip.dat; found " + (f"{len(tok)} entries." if tok else "nothing."))
    etas = []
    for i in range(0, len(tok), 2):
        try:
            etas.append(float(tok[i]))
        except ValueError:
            raise SectionListError(f"Entry {i + 1} of the sections, {tok[i]!r}, is not a span fraction; the pairs "
                                   "are 'span fraction, section'.") from None
    _check_etas(etas)                                         # before any file is read
    return SectionField(list(zip(etas, [load_section(tok[i + 1], base_dir) for i in range(0, len(tok), 2)])))


def _tokens(value):
    items = value if isinstance(value, (list, tuple)) else [value]
    out = []
    for it in items:
        out += [p for p in re.split(r"[,\s]+", str(it).strip()) if p]
    return out


def section_hash(thickness=None, camber=None, sections: SectionField | None = None) -> str:
    """Identity of the section set a TSD result was computed with (stored GAF tables / table cache): changes with
    any change of the thickness, camber or section field shape."""
    h = hashlib.sha256(b"tsd-sections")
    if sections is not None:
        h.update(sections.fingerprint().encode())
    for f in (thickness, camber):
        h.update(b"|")
        if f is not None:
            h.update(np.round(np.asarray(f(_XI_FP), float), 9).tobytes())
    return h.hexdigest()[:16]
