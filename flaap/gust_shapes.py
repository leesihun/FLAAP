"""Discrete gust profiles, gust direction and turbulence spectrum choice of the ``gust`` route.

Profiles (``gust_shape``; the gust velocity ``w_g`` along the gust direction at the gust reference ``x_0``,
``s = V t`` the distance flown since the gust front reached ``x_0``, ``U`` the design gust velocity, ``H`` the
gust gradient)::

    1-cos  w = U/2 (1 - cos(pi s / H))            0 <= s <= 2H     (default; 14 CFR 25.341(a))
    sharp  w = U                                  s >= 0           (sharp-edged step, Kuessner)
    ramp   w = U s / H  for s <= H,  U after      s >= 0           (linear rise over H, then constant)
    sine   w = U sin(pi s / H)                    0 <= s <= 2 H N  (N = gust_ncycles full cycles, wavelength 2H)
    table  w = U f(t) or U f(s)                   (gust_profile_file, linear between the points, 0 outside;
                                                  after the last row the last value with 'after hold' in the file)

``w_g`` and ``dw_g/dt`` drive the inputs ``wg`` / ``wg_dot`` of the state space; the state-space simulation is
exact for inputs linear between the samples (:meth:`flaap.timedomain.StateSpace.simulate`).  The sharp-edged
step has an impulsive ``dw_g/dt = U delta(t)``: it is applied as the initial state ``x(0+) = B_wgdot U`` with
``w_g = U`` from ``t = 0`` (the impulse of the ``D`` feed-through at t = 0 itself is not represented).

Direction (``gust_direction``): the gust velocity vector is ``w_g g`` with the unit vector ``g`` (vertical =
+z, default; lateral = +y; or three components).  The gust normalwash of each box is ``-(n . g)`` per unit
``w_g / V`` with the box's own normal ``n`` (``AeroMesh.normal``), delayed by ``exp(-i k (x - x_0) / b)`` with
the box's own collocation ``x`` (:meth:`flaap.aero.gaf.AeroModel.gust_normalwash`): a vertical gust on a
dihedral wing gives ``-cos(gamma)`` (the former expression, unchanged), a lateral gust on a fin ``+1``.  With a
half model the symmetric part of ``g`` (x, z) acts under ``symmetry symmetric`` and the antisymmetric part (y)
under ``symmetry antisymmetric``; the other part is dropped (it excites only the other symmetry).

Spectrum (``gust_psd``): ``vonkarman`` (default; 14 CFR 25.341(b)(2), Federal Register equation image
https://img.federalregister.gov/ER11DE14.026/ER11DE14.026_original_size.png: Phi(Omega) = L/pi (1 + 8/3
(1.339 Omega L)^2) / [1 + (1.339 Omega L)^2]^(11/6), Omega in rad per unit length; A-bar = sqrt(int_0^inf
|H(Omega)|^2 Phi(Omega) dOmega), image ER11DE14.025) or ``dryden`` (MIL-F-8785C vertical form sigma^2 L/(pi V)
(1 + 3 (L w / V)^2) / [1 + (L w / V)^2]^2, as tabulated in the MathWorks Aerospace Blockset page "Dryden Wind
Turbulence Model (Continuous)" for MIL-F-8785C; the MIL-HDBK-1797 column there is the same function with its
scale length L_1797 = L / 2).  Both are :func:`flaap.gust.von_karman_psd` / :func:`flaap.gust.dryden_psd`, one
sided, per rad/s, integrating to sigma^2; ``turbulence_length`` is L of the chosen spectrum.

Tabulated spectrum (``gust_psd table`` / ``deck``, :class:`PsdTable`): the one-sided PSD of the gust velocity
``S(f)`` [(m/s)^2/Hz] against the frequency f [Hz], as a Nastran RANDPS + TABRND1 defines it: ``table`` from
``gust_psd_table`` (f1, S1, f2, S2, ...) or ``gust_psd_file``; ``deck`` from the RANDPS / TABRND1 of the
``aero_deck`` (:func:`read_deck_psd`, deck units converted).  ``gust_psd_interp`` linear (default, as TABRND1
with linear axes) or loglog (straight lines in log f - log S; a segment that touches f = 0 or S = 0 stays
linear).  Zero outside the tabulated frequency range (no extrapolation).  The statistics take the table scaled
to unit variance (``A_bar`` = output RMS per 1 m/s of gust RMS, as for von Karman) and the route reports the
output RMS for the table as given (``rms`` = ``A_bar`` times the table's own RMS ``gust_psd_rms``).
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

def _w(key: str) -> str:
    """The words of setting ``key`` (launcher words_spec) for messages."""
    from .launcher.words_spec import label
    return label(key)


def _or(items) -> str:
    items = [str(i) for i in items]
    return ", ".join(items[:-1]) + " or " + items[-1] if len(items) > 1 else "".join(items)


GUST_SHAPES = ("1-cos", "sharp", "ramp", "sine", "table")
UVLM_SHAPES = ("sharp", "1-cos")
GUST_PSDS = ("vonkarman", "dryden", "table", "deck")
PSD_INTERPS = ("linear", "loglog")
#: tabulated spectrum of the running gust route (:func:`setup_gust`; gust_psd table / deck), else None
ACTIVE_PSD = None
DIRECTIONS = {"vertical": (0.0, 0.0, 1.0), "lateral": (0.0, 1.0, 0.0)}


def _cell_slope(wfun, t):
    """dw/dt of a piecewise-linear ``wfun`` averaged over the sample cell [t - dt/2, t + dt/2].

    The state-space simulation interpolates the input ``wg_dot`` linearly between the samples; for a profile with
    slope discontinuities (ramp, table) the point value at a corner sample would make the integral of ``wg_dot``
    differ from the rise of ``wg`` by O(dt) (half a sample of the slope per corner).  The cell average makes the
    trapezoid integral of the samples equal the rise of ``wg`` exactly."""
    t = np.asarray(t, float)
    if t.size < 2:
        return np.zeros_like(t)
    h = float(t[1] - t[0])
    return (wfun(t + 0.5 * h) - wfun(t - 0.5 * h)) / h


@dataclass
class GustProfile:
    """One discrete gust shape; ``__call__(t, V, H, U)`` -> ``(w_g, dw_g/dt, jump)``."""

    shape: str = "1-cos"
    ncycles: float = 1.0
    table: tuple | None = None          # (abscissa 'time' | 'distance', s (n,), w (n,))
    source: str = ""
    hold: bool = False                  # table: keep the last value after the last row (else 0)

    @property
    def single(self) -> bool:
        """No gradient sweep: the step has no length, the table its own one."""
        return self.shape in ("sharp", "table")

    @property
    def label(self) -> str:
        return {"1-cos": "1-cos gust", "sharp": "sharp-edged gust", "ramp": "ramp gust",
                "sine": f"{self.ncycles:g}-cycle sine gust", "table": f"tabulated gust ({self.source})"}[self.shape]

    def title(self, H: float, Uds: float) -> str:
        """Plot / time-history title: the gust kind, the gradient H only where the shape has one (the sharp-edged
        step has no length, so no ``H = 0.0 m``) and the peak velocity."""
        if self.shape == "sharp":
            return f"{self.label} (step), U_ds = {Uds:.2f} m/s"
        return f"{self.label} H = {H:.1f} m, U_ds = {Uds:.2f} m/s"

    def length(self, V: float, H: float) -> float:
        """Distance [m] over which the profile varies (after it the gust is constant or zero)."""
        if self.shape == "1-cos":
            return 2.0 * H
        if self.shape == "ramp":
            return H
        if self.shape == "sine":
            return 2.0 * H * self.ncycles
        if self.shape == "table":
            kind, s, _ = self.table
            return float(s[-1]) * (V if kind == "time" else 1.0)
        return 0.0

    def gradient(self, V: float) -> float:
        """The single 'gradient' H of a step / table run (2H = the length of the profile)."""
        return 0.5 * self.length(V, 0.0)

    def __call__(self, t, V: float, H: float, U: float, t0: float = 0.0):
        t = np.asarray(t, float)
        s = V * (t - t0)
        jump = 0.0
        if self.shape == "1-cos":
            on = (s >= 0) & (s <= 2 * H)
            w = np.where(on, 0.5 * U * (1 - np.cos(np.pi * s / H)), 0.0)
            wd = np.where(on, 0.5 * U * np.pi * V / H * np.sin(np.pi * s / H), 0.0)
        elif self.shape == "sharp":
            w = np.where(s >= 0, U, 0.0)
            wd = np.zeros_like(s)
            jump = float(U)
        elif self.shape == "ramp":
            def wr(tt):
                ss_ = V * (tt - t0)
                return np.where(ss_ >= 0, U * np.minimum(ss_ / H, 1.0), 0.0)
            w = wr(t)
            wd = _cell_slope(wr, t)
        elif self.shape == "sine":
            on = (s >= 0) & (s <= 2 * H * self.ncycles)
            w = np.where(on, U * np.sin(np.pi * s / H), 0.0)
            wd = np.where(on, U * np.pi * V / H * np.cos(np.pi * s / H), 0.0)
        elif self.shape == "table":
            kind, sa, wa = self.table
            end = float(wa[-1]) if self.hold else 0.0
            x = (t - t0) if kind == "time" else s
            w = U * np.interp(x, sa, wa, left=0.0, right=end)
            fac = V if kind == "distance" else 1.0
            lo = float(wa[0]) if (sa[0] <= 0.0 and wa[0] != 0.0) else 0.0      # a jump at t = 0 is the x0 jump below

            def wt(tt):
                xx = (tt - t0) if kind == "time" else V * (tt - t0)
                return U * np.interp(xx, sa, wa, left=lo, right=end)
            wd = _cell_slope(wt, t)
            if lo != 0.0:                               # the table starts with a jump at t = 0
                jump = float(U * wa[0])
        else:
            raise ValueError(f"{_w('gust_shape')} {self.shape!r} is not known: use {_or(GUST_SHAPES)}")
        return w, wd, jump


def read_profile_file(path) -> tuple:
    """``gust_profile_file`` in the config grammar: ``abscissa time | distance`` (optional; else from the first
    column name: t / time -> time [s], s / x / distance -> distance [m]) and one ``table`` whose first two
    columns are the abscissa and the gust velocity (scaled by gust_velocity, default 1 = the table in m/s).

    Two consecutive rows with the same abscissa are a jump (as in a Nastran TABLED1): it enters the simulation
    through the cell-averaged dw/dt (:func:`_cell_slope`), i.e. as a ramp over the one time step that holds it.

    ``after hold | zero`` (default zero): the gust velocity after the last row, the last value or 0.  Returns
    ``(kind, s, w, hold)``."""
    from .io.results_txt import parse_txt
    p = Path(path)
    d = parse_txt(p.read_text(encoding="utf-8"))
    if not d["tables"]:
        raise ValueError(f"{_w('gust_profile_file')} {p}: it holds no table block (a table ... end block)")
    tab = next(iter(d["tables"].values()))
    cols = [str(c).lower() for c in tab["columns"]]
    rows = [r for r in tab["rows"] if len(r) >= 2]
    if len(cols) < 2 or len(rows) < 2:
        raise ValueError(f"{_w('gust_profile_file')} {p}: the table needs two columns (abscissa, velocity) and at least 2 rows")
    kind = str(d["values"].get("abscissa", "")).lower()
    if not kind:
        c0 = cols[0].split("[")[0].strip()
        kind = "time" if c0 in ("t", "time") else "distance" if c0 in ("s", "x", "distance") else ""
    if kind not in ("time", "distance"):
        raise ValueError(f"{_w('gust_profile_file')} {p}: say whether the first column is time or distance (a line "
                         "'abscissa time' or 'abscissa distance' in the file, or name the first column t / time or "
                         "s / x / distance)")
    after = str(d["values"].get("after", "zero")).lower()
    if after not in ("zero", "hold"):
        raise ValueError(f"{_w('gust_profile_file')} {p}: 'after {after}' is not known: use zero or hold")
    for n, r in enumerate(rows, 1):
        bad = [x for x in r[:2] if isinstance(x, str) or x is None]
        if bad:
            raise ValueError(f"{_w('gust_profile_file')} {p}: row {n} of the table has {bad[0]!r}, not a number")
    s = np.array([float(r[0]) for r in rows])
    w = np.array([float(r[1]) for r in rows])
    ds = np.diff(s)
    rep = (ds[1:] == 0) & (ds[:-1] == 0)
    if np.any(ds < 0) or s[0] < 0 or ds[0] == 0 or ds[-1] == 0 or rep.any():
        raise ValueError(f"{_w('gust_profile_file')} {p}: the first column must start at 0 or later and increase "
                         "(two rows with the same value make a jump; not three, and not at the first or last row)")
    if s[0] > 0 and w[0] != 0.0:
        raise ValueError(f"{_w('gust_profile_file')} {p}: the table starts at {s[0]:g} with a gust velocity of "
                         f"{w[0]:g}: start at 0 (a jump at time 0 is applied as a step) or with a gust velocity of 0")
    return kind, s, w, after == "hold"


def profile_from_values(v: dict, base=None) -> GustProfile:
    shape = str(v.get("gust_shape", "1-cos")).lower()
    if shape not in GUST_SHAPES:
        raise ValueError(f"{_w('gust_shape')} {shape!r} is not known: use {_or(GUST_SHAPES)}")
    tab, src, hold = None, "", False
    if shape == "table":
        f = v.get("gust_profile_file")
        if not f:
            raise ValueError(f"The gust shape 'table' needs a {_w('gust_profile_file').lower()}")
        p = Path(f)
        if not p.is_absolute() and base is not None:
            p = Path(base) / p
        *tab, hold = read_profile_file(p)
        tab, src = tuple(tab), p.name
    return GustProfile(shape, float(v.get("gust_ncycles", 1.0)), tab, src, hold)


def direction_from_values(v: dict):
    """Unit gust direction (3,) or None for the default vertical gust."""
    d = v.get("gust_direction")
    if d in (None, "", "vertical"):
        return None
    if isinstance(d, str) and d.lower() in DIRECTIONS:
        g = np.array(DIRECTIONS[d.lower()], float)
    else:
        try:
            g = np.array([float(x) for x in (d if isinstance(d, (list, tuple)) else str(d).split(","))], float)
        except ValueError:
            raise ValueError(f"{_w('gust_direction')} {d!r}: use vertical, lateral, or three numbers gx, gy, gz") from None
        if g.size != 3 or not np.linalg.norm(g) > 0:
            raise ValueError(f"{_w('gust_direction')} {d!r}: give three numbers gx, gy, gz, not all zero")
    g = g / np.linalg.norm(g)
    return None if np.array_equal(g, np.array([0.0, 0.0, 1.0])) else g


def effective_direction(g, symmetry: str):
    """The part of ``g`` a half model with ``symmetry`` represents (x, z symmetric; y antisymmetric)."""
    g = np.asarray(g, float).copy()
    if symmetry == "symmetric":
        g[1] = 0.0
    elif symmetry == "antisymmetric":
        g[0] = g[2] = 0.0
    return g


_AEROMODEL_METHODS = ("auto", "dlm", "zona6", "sonic", "zona7")


def setup_gust(out, v: dict, case, base=None) -> GustProfile:
    """Gust route set-up before the GAF table: the gust direction on the aero mesh (``mesh.gust_dir``, read by
    :meth:`flaap.aero.gaf.AeroModel.gust_normalwash`) and the discrete profile; both into the summary."""
    from . import gust as G
    g = direction_from_values(v)
    sym = getattr(case.mesh, "symmetry", "none")
    if g is not None:
        am = str(v.get("aero_method", "dlm"))
        if am not in _AEROMODEL_METHODS:
            raise ValueError(f"{_w('gust_direction')} {v.get('gust_direction')!r} needs the aerodynamic method dlm, "
                             f"zona6, sonic or zona7 (the {am} gust column is vertical only)")
        if any(v.get(k) for k in ("gaf_file", "qhh_file")):
            raise ValueError(f"A {_w('gust_direction').lower()} other than vertical cannot reuse the gust column of a "
                             "stored GAF table or QHH file (it was built for one direction): remove the file or "
                             "recompute it")
        ge = effective_direction(g, sym)
        if not np.linalg.norm(ge) > 1e-12:
            raise ValueError(f"{_w('gust_direction')} {v.get('gust_direction')!r} has no part that the {sym} half "
                             "model represents (a lateral gust needs an antisymmetric or full model; a vertical or "
                             "longitudinal gust a symmetric or full model)")
        case.mesh.gust_dir = g
        out.log(f"gust direction g = ({g[0]:.4g}, {g[1]:.4g}, {g[2]:.4g}); box normalwash -(n . g) exp(-i k (x - x0)/b)"
                + (f"; symmetry {sym}: part ({ge[0]:.4g}, {ge[1]:.4g}, {ge[2]:.4g}) is represented"
                   if not np.allclose(ge, g) else ""))
        out.summary["gust_direction"] = [float(x) for x in g]
    else:
        out.summary["gust_direction"] = "vertical"
    prof = profile_from_values(v, base)
    if v.get("mode") == "discrete" and prof.shape == "sharp" and v.get("gust_velocity") is None:
        raise ValueError(f"The sharp-edged gust needs a {_w('gust_velocity').lower()} (the CS-25 U_ds(H) law is for "
                         "the 1-cos gust)")
    if not prof.ncycles > 0:
        raise ValueError(f"{_w('gust_ncycles')} {prof.ncycles:g}: must be above 0")
    G.ACTIVE_PROFILE = None if (prof.shape == "1-cos" or v.get("mode") != "discrete") else prof
    if v.get("mode") == "discrete":
        out.summary["gust_shape"] = prof.shape
        if prof.shape != "1-cos":
            out.log(f"gust_shape {prof.shape}: {prof.label}"
                    + ("" if prof.shape in ("sharp", "table") or v.get("gust_velocity") is not None else
                       "; amplitude from the CS-25 U_ds(H) law of the 1-cos gust (give gust_velocity to fix it)"))
        if prof.shape == "table" and not prof.hold and prof.table[2][-1] != 0.0:
            out.log(f"  warning: the gust table {prof.source} ends with a gust velocity factor of {prof.table[2][-1]:g} and the gust "
                    "then drops to 0 within one time step: this acts as a second sharp gust and can set the peak "
                    "response. Write 'after hold' in the file to keep the last value, or end the table at 0")
    global ACTIVE_PSD
    ACTIVE_PSD = None
    if v.get("mode") == "continuous":
        out.summary["gust_psd"] = str(v.get("gust_psd", "vonkarman"))
        tb = psd_from_values(v, base, out.log)
        if tb is not None:
            ACTIVE_PSD = tb
            f0, f1 = tb.f_range
            out.summary["gust_psd_source"] = tb.source
            out.summary["gust_psd_interp"] = tb.interp
            out.summary["gust_psd_rms"] = float(tb.rms)
            out.summary["gust_psd_range_hz"] = [f0, f1]
            out.log(f"gust_psd {v.get('gust_psd')}: {tb.source}, {tb.f.size} points {f0:g} .. {f1:g} Hz, "
                    f"{tb.interp} interpolation, zero outside; gust RMS sqrt(int S df) = {tb.rms:.6g} m/s")
    return prof


def gust_gradients(prof: GustProfile, Hs, V: float):
    """The gradient sweep for ``prof``: unchanged, or one entry for a step / table."""
    if prof.single:
        return np.array([prof.gradient(V)])
    return Hs


def amplitude(prof: GustProfile, uds, v: dict):
    """U(H) for ``prof``: the table is scaled by gust_velocity (default 1: the table is in m/s)."""
    if prof.shape == "table":
        s = float(v.get("gust_velocity", 1.0) or 1.0)
        return lambda H: s                                                   # noqa: E731
    return uds


# ----------------------------------------------------------------------------- tabulated gust PSD
def _interp_lin_extrap(x, y, f):
    """Linear interpolation of (x, y) at ``f`` with the end segments extended (Nastran TABLED1)."""
    x, y, f = np.asarray(x, float), np.asarray(y, float), np.asarray(f, float)
    if x.size == 1:
        return np.full_like(f, y[0])
    out = np.interp(f, x, y)
    lo, hi = f < x[0], f > x[-1]
    if lo.any() and x[1] > x[0]:
        out[lo] = y[0] + (f[lo] - x[0]) * (y[1] - y[0]) / (x[1] - x[0])
    if hi.any() and x[-1] > x[-2]:
        out[hi] = y[-1] + (f[hi] - x[-1]) * (y[-1] - y[-2]) / (x[-1] - x[-2])
    return out


@dataclass
class PsdTable:
    """One-sided gust-velocity PSD ``S(f)`` [(m/s)^2/Hz] at frequencies ``f`` [Hz] (``gust_psd table`` /
    ``deck``).  ``interp`` linear | loglog between the points, zero outside ``[f[0], f[-1]]``.  ``factor``
    (deck only): ``|A C(f)|^2`` of the deck's frequency-dependent load table (RLOAD1 / RLOAD2), multiplied in.
    ``freqs``: frequency lines of the deck's FREQ / FREQ1 / FREQ2 set [Hz] (None: not given)."""

    f: np.ndarray
    S: np.ndarray
    interp: str = "linear"
    source: str = ""
    factor: object = None
    freqs: np.ndarray | None = None
    notes: tuple = ()

    def __post_init__(self):
        self.f = np.asarray(self.f, float)
        self.S = np.asarray(self.S, float)
        if self.interp not in PSD_INTERPS:
            raise ValueError(f"{_w('gust_psd_interp')} {self.interp!r}: use {_or(PSD_INTERPS)}")
        _check_psd_points(self.f, self.S, self.source or "gust PSD table")

    def __call__(self, fq):
        """``S(fq)`` [(m/s)^2/Hz]."""
        fq = np.asarray(fq, float)
        f, S = self.f, self.S
        out = np.interp(fq, f, S)
        if self.interp == "loglog":
            j = np.clip(np.searchsorted(f, fq, side="right") - 1, 0, f.size - 2)
            f0, f1, s0, s1 = f[j], f[j + 1], S[j], S[j + 1]
            ok = (f0 > 0) & (s0 > 0) & (s1 > 0) & (f1 > f0) & (fq > 0)
            with np.errstate(all="ignore"):
                ll = s0 * np.exp(np.log(s1 / s0) * np.log(fq / f0) / np.log(f1 / f0))
            out = np.where(ok, ll, out)
        out = np.where((fq < f[0]) | (fq > f[-1]), 0.0, out)
        if self.factor is not None:
            out = out * self.factor(fq)
        return out

    def _grid(self) -> np.ndarray:
        """Dense frequency grid over the table range with every break point (for the variance)."""
        pts = [np.linspace(a, b, 257) for a, b in zip(self.f[:-1], self.f[1:]) if b > a]
        extra = getattr(self.factor, "breaks", None)
        if extra is not None:
            e = np.asarray(extra, float)
            pts.append(e[(e >= self.f[0]) & (e <= self.f[-1])])
        return np.unique(np.concatenate(pts))

    @property
    def variance(self) -> float:
        """``int S df`` over the table [(m/s)^2] (trapezoid on a dense grid that holds every break point: exact for
        the linear table)."""
        if not hasattr(self, "_var"):
            from scipy.integrate import trapezoid
            if self.factor is None:                      # exact per segment: trapezoid or power law
                f0, f1, s0, s1 = self.f[:-1], self.f[1:], self.S[:-1], self.S[1:]
                seg = 0.5 * (s0 + s1) * (f1 - f0)
                if self.interp == "loglog":
                    ok = (f0 > 0) & (s0 > 0) & (s1 > 0)
                    with np.errstate(all="ignore"):
                        p = np.log(s1 / s0) / np.log(f1 / f0)
                        pw = np.where(np.abs(p + 1) > 1e-12,
                                      s0 * f0 / (p + 1) * ((f1 / f0) ** (p + 1) - 1), s0 * f0 * np.log(f1 / f0))
                    seg = np.where(ok, pw, seg)
                self._var = float(np.sum(seg))
            else:
                g = self._grid()
                self._var = float(trapezoid(self(g), g))
        return self._var

    @property
    def rms(self) -> float:
        """RMS gust velocity of the table [m/s]."""
        return float(np.sqrt(max(self.variance, 0.0)))

    @property
    def f_range(self) -> tuple:
        return float(self.f[0]), float(self.f[-1])

    def psd_omega(self, omega, V=None, sigma: float = 1.0, L=None):
        """The table as a one-sided PSD per rad/s scaled to the variance ``sigma^2``: ``sigma^2 S(omega / 2 pi) /
        (2 pi) / variance`` (the signature of :func:`flaap.gust.von_karman_psd`; ``V`` and ``L`` unused)."""
        om = np.asarray(omega, float)
        var = self.variance
        if not var > 0:
            raise ValueError(f"{self.source or 'gust PSD table'}: the spectrum integrates to zero")
        return sigma ** 2 * self(om / (2 * np.pi)) / (2 * np.pi) / var


def _check_psd_points(f, S, where: str):
    if f.ndim != 1 or f.size != S.size or f.size < 2:
        raise ValueError(f"{where}: give at least two points (frequency [Hz], PSD [(m/s)^2/Hz])")
    if not (np.all(np.isfinite(f)) and np.all(np.isfinite(S))):
        raise ValueError(f"{where}: the frequencies and PSD values must be numbers")
    if f[0] < 0 or np.any(np.diff(f) <= 0):
        raise ValueError(f"{where}: the frequencies must start at 0 or above and increase")
    if np.any(S < 0) or not np.any(S > 0):
        raise ValueError(f"{where}: the PSD values must be 0 or above, and not all 0")


def psd_table_from_list(vals, interp: str = "linear", source: str = "gust_psd_table") -> PsdTable:
    """``gust_psd_table`` (f1, S1, f2, S2, ...) -> :class:`PsdTable`."""
    vals = vals if isinstance(vals, (list, tuple)) else str(vals).replace(",", " ").split()
    try:
        x = np.array([float(a) for a in vals], float)
    except (TypeError, ValueError):
        raise ValueError(f"{_w('gust_psd_table')}: give numbers, pairs of frequency [Hz] and PSD "
                         "[(m/s)^2/Hz]") from None
    if x.size % 2:
        raise ValueError(f"{_w('gust_psd_table')}: {x.size} numbers; give pairs of frequency [Hz] and PSD")
    return PsdTable(x[0::2], x[1::2], interp, source)


def read_psd_file(path, interp: str = "linear") -> PsdTable:
    """``gust_psd_file``: a ``table ... end`` block in the config grammar (first column f [Hz], second the PSD
    [(m/s)^2/Hz]) or plain lines of two numbers (``%`` / ``#`` comments).  A line ``interp loglog`` in the file
    sets the interpolation (else ``interp``)."""
    from .io.results_txt import parse_txt
    p = Path(path)
    txt = p.read_text(encoding="utf-8")
    rows = None
    try:
        d = parse_txt(txt)
        if d["tables"]:
            tab = next(iter(d["tables"].values()))
            rows = [(r + [None])[:2] for r in tab["rows"] if r]
        interp = str(d["values"].get("interp", interp)).lower()
    except Exception:                                                       # noqa: BLE001  plain text
        d = None
    if rows is None:
        rows = []
        for n, ln in enumerate(txt.splitlines(), 1):
            s = ln.split("#")[0].strip()
            if not s or s.startswith("%"):
                continue
            parts = s.replace(",", " ").split()
            try:
                rows.append([float(parts[0]), float(parts[1])])
            except (IndexError, ValueError):
                if rows and parts[0].lower() != "interp":     # text above the numbers is a heading
                    raise ValueError(f"{_w('gust_psd_file')} {p.name}, line {n}: {s!r} is not a pair of numbers") from None
    try:
        a = np.array([[float(r[0]), float(r[1])] for r in rows], float).reshape(-1, 2)
    except (TypeError, ValueError):
        raise ValueError(f"{_w('gust_psd_file')} {p.name}: the first two columns must be numbers") from None
    return PsdTable(a[:, 0], a[:, 1], interp, p.name)


# --- Nastran deck: RANDPS / TABRND1 (+ GUST, RLOAD1 / RLOAD2, TABLED1, DAREA, FREQ / FREQ1 / FREQ2)
_CASE_RE = r"^\s*{}\w*\s*=\s*(\d+)"


def _case_sid(pre, name: str):
    import re
    rx = re.compile(_CASE_RE.format(name), re.I)
    for ln in pre:
        m = rx.match(ln)
        if m:
            return int(m.group(1))
    return None


def _pairs(fields):
    """(x, y) pairs of a TABLEDi / TABRND1 data list up to ENDT."""
    from .io.nastran import _f
    xs, ys = [], []
    for i in range(0, len(fields) - 1, 2):
        a, b = str(fields[i]).strip(), str(fields[i + 1]).strip()
        if a.upper().startswith("ENDT") or b.upper().startswith("ENDT"):
            break
        if a == "" and b == "":
            continue
        if a.upper() == "SKIP" or b.upper() == "SKIP":
            continue
        xs.append(_f(a))
        ys.append(_f(b))
    return np.array(xs, float), np.array(ys, float)


def read_deck_psd(path, length_scale: float = 1.0, velocity=None, log=None) -> PsdTable:
    """Gust PSD of a Nastran random-response deck as NASTRAN defines it, in SI.

    The RANDPS of the case control's ``RANDOM`` set (one auto spectrum ``J = K``; ``S = (X + iY) G(f)``, G the
    TABRND1 ``TID``) applied to the gust load of the case control's ``GUST`` set: the gust velocity per unit load
    is ``WG V`` (GUST card), shaped by the RLOAD1 ``|C(f) + i D(f)|`` (TABLED1 ``TC``/``TD``) or RLOAD2 ``|B(f)|``
    (TABLED1 ``TB``) of the GUST's DLOAD and the DAREA scale ``A``, so::

        S_wg(f) = |X + iY| G(f) (WG V)^2 |A C(f)|^2  [(deck length / s)^2 / Hz]  x length_scale^2  ->  (m/s)^2/Hz

    TABRND1 with ``LOG`` on both axes is interpolated log-log, else linearly; TABLED1 linearly with the end
    segments extended.  ``freqs``: the frequency lines of the case control's ``FREQ`` set (FREQ, FREQ1, FREQ2),
    on which NASTRAN computes and integrates the response.  TABDMP1 / SDAMP are reported in ``notes`` only (give
    ``structural_damping_g``)."""
    from .io.nastran import _f
    from .io.nastran_fe import _deck_lines, _tokenize
    say = log if log is not None else (lambda s: None)
    p = Path(path)
    missing: list = []
    pre, bulk, _ = _deck_lines(str(p), missing)
    cards: dict = {}
    for name, data, _h in _tokenize(bulk):
        cards.setdefault(name, []).append(data)
    where = f"{_w('aero_deck')} {p.name}"
    notes = []

    def i0(s):
        s = str(s).strip()
        return int(float(s)) if s else 0

    rp = cards.get("RANDPS", [])
    if not rp:
        raise ValueError(f"{where}: gust_psd deck needs a RANDPS card (and its TABRND1); the deck has none")
    rsid = _case_sid(pre, "RANDOM")
    sel = [d for d in rp if rsid is None or i0(d[0]) == rsid]
    sel = [d for d in sel if i0(d[1]) == i0(d[2])]
    if len(sel) != 1:
        raise ValueError(f"{where}: {len(sel)} auto-spectrum RANDPS cards (J = K)"
                         + (f" in the RANDOM set {rsid}" if rsid is not None else "")
                         + "; FLAAP reads exactly one (one gust load, no cross spectra)")
    d = sel[0]
    X, Y, tid = _f(d[3] or "0"), _f(d[4] or "0"), i0(d[5])
    tab = [t for t in cards.get("TABRND1", []) if i0(t[0]) == tid]
    if not tab:
        raise ValueError(f"{where}: the TABRND1 {tid} of RANDPS {i0(d[0])} is not in the deck")
    t = tab[0]
    xaxis, yaxis = str(t[1]).strip().upper(), str(t[2]).strip().upper()
    fx, gy = _pairs(t[8:])
    interp = "loglog" if (xaxis == "LOG" and yaxis == "LOG") else "linear"
    if (xaxis == "LOG") != (yaxis == "LOG"):
        notes.append(f"TABRND1 {tid}: axes {xaxis or 'LINEAR'} / {yaxis or 'LINEAR'} read as linear")
    amp = abs(complex(X, Y))
    # gust load: GUST WG V and the RLOAD of its DLOAD
    gsid = _case_sid(pre, "GUST")
    gc = [c for c in cards.get("GUST", []) if gsid is None or i0(c[0]) == gsid]
    factor, breaks = None, None
    if len(gc) == 1:
        c = gc[0]
        dload, WG, X0, Vg = i0(c[1]), _f(c[2] or "0"), _f(c[3] or "0"), _f(c[4] or "0")
        scale = WG * Vg
        notes.append(f"GUST {i0(c[0])}: WG = {WG:g}, V = {Vg:g} -> gust velocity {scale:.6g} deck length/s per "
                     f"unit load; X0 = {X0:g} (not taken over: the gust route has its own gust reference)")
        if velocity is not None and Vg > 0 and abs(Vg * length_scale / float(velocity) - 1.0) > 5e-3:
            notes.append(f"GUST V = {Vg * length_scale:.6g} m/s differs from velocity {float(velocity):.6g} m/s "
                         "(the PSD uses WG V of the card)")
        rl1 = [r for r in cards.get("RLOAD1", []) if i0(r[0]) == dload]
        rl2 = [r for r in cards.get("RLOAD2", []) if i0(r[0]) == dload]
        tabled = {i0(x[0]): _pairs(x[8:]) for x in cards.get("TABLED1", [])}
        A = 1.0
        if len(rl1) + len(rl2) != 1:
            raise ValueError(f"{where}: GUST {i0(c[0])} needs one RLOAD1 / RLOAD2 with SID {dload} (DLOAD "
                             "combinations are not read)")
        r = (rl1 or rl2)[0]
        da = [x for x in cards.get("DAREA", []) if i0(x[0]) == i0(r[1])]
        if len(da) == 1 and not str(da[0][4]).strip():
            A = _f(da[0][3] or "1")
        elif da:
            notes.append(f"DAREA {i0(r[1])}: more than one entry, scale A = 1 taken")
        if rl1:
            tc, td = i0(r[4]), i0(r[5])
            if tc and tc not in tabled or td and td not in tabled:
                raise ValueError(f"{where}: the TABLED1 {tc if tc not in tabled else td} of RLOAD1 {dload} is "
                                 "not in the deck (only TABLED1 is read)")

            def _mag(fq, tc=tc, td=td):
                cr = _interp_lin_extrap(*tabled[tc], fq) if tc else 0.0 * fq
                ci = _interp_lin_extrap(*tabled[td], fq) if td else 0.0 * fq
                return np.abs(cr + 1j * ci)
            used = [x for x in (tc, td) if x]
        else:
            tb = i0(r[4])
            if tb not in tabled:
                raise ValueError(f"{where}: the TABLED1 {tb} of RLOAD2 {dload} is not in the deck (only TABLED1 "
                                 "is read)")

            def _mag(fq, tb=tb):
                return np.abs(_interp_lin_extrap(*tabled[tb], fq))
            used = [tb]
        breaks = np.unique(np.concatenate([tabled[u][0] for u in used])) if used else None

        def factor(fq, _m=_mag, A=A):
            return (A * _m(np.asarray(fq, float))) ** 2
        factor.breaks = breaks
        notes.append(f"{'RLOAD1' if rl1 else 'RLOAD2'} {dload}: |A C(f)|^2 with A = {A:g}, TABLED1 "
                     f"{', '.join(str(u) for u in used)}")
    elif not gc:
        scale = 1.0
        notes.append("no GUST card: the RANDPS spectrum is taken as the gust-velocity PSD itself")
    else:
        raise ValueError(f"{where}: {len(gc)} GUST cards and no case control GUST = n to choose one")
    S = gy * amp * (scale * length_scale) ** 2
    # frequency lines
    fsid = _case_sid(pre, "FREQ")
    fl = []
    for name in ("FREQ", "FREQ1", "FREQ2"):
        for c in cards.get(name, []):
            if fsid is not None and i0(c[0]) != fsid:
                continue
            if name == "FREQ":
                fl += [_f(x) for x in c[1:] if str(x).strip()]
            elif name == "FREQ1":
                f1, df, nd = _f(c[1]), _f(c[2]), i0(c[3]) or 1
                fl += list(f1 + df * np.arange(nd + 1))
            else:
                f1, f2, nf = _f(c[1]), _f(c[2]), i0(c[3]) or 1
                fl += list(f1 * (f2 / f1) ** (np.arange(nf + 1) / nf))
    freqs = np.unique(np.array(fl, float)) if fl else None
    if freqs is not None:
        notes.append(f"FREQ set {fsid if fsid is not None else '(all)'}: {freqs.size} lines {freqs[0]:g} .. "
                     f"{freqs[-1]:g} Hz")
    for c in cards.get("TABDMP1", []):
        typ = str(c[1]).strip().upper() or "G"
        gp = _pairs(c[8:])
        notes.append(f"TABDMP1 {i0(c[0])} type {typ}: {', '.join(f'{a:g} Hz {b:g}' for a, b in zip(*gp))} "
                     "- not applied: give structural_damping_g (complex stiffness)")
    src = f"{p.name} RANDPS {i0(d[0])} / TABRND1 {tid}"
    for n in notes:
        say(f"  gust_psd deck: {n}")
    return PsdTable(fx, S, interp, src, factor, freqs, tuple(notes))


def psd_from_values(v: dict, base=None, log=None):
    """The :class:`PsdTable` of ``gust_psd table`` / ``deck`` (None for vonkarman / dryden)."""
    kind = str(v.get("gust_psd", "vonkarman")).lower()
    interp = str(v.get("gust_psd_interp", "linear")).lower()

    def _p(key):
        q = Path(str(v[key]))
        return q if q.is_absolute() or base is None else Path(base) / q
    if kind == "table":
        if v.get("gust_psd_table") not in (None, "", []):
            if v.get("gust_psd_file"):
                raise ValueError(f"Give either {_w('gust_psd_table').lower()} or {_w('gust_psd_file').lower()}, "
                                 "not both")
            return psd_table_from_list(v["gust_psd_table"], interp)
        if v.get("gust_psd_file"):
            return read_psd_file(_p("gust_psd_file"), interp)
        raise ValueError(f"gust_psd table needs a {_w('gust_psd_table').lower()} (f1, S1, f2, S2, ...) or a "
                         f"{_w('gust_psd_file').lower()}")
    if kind == "deck":
        key = "aero_deck" if v.get("aero_deck") else "structure_file" if v.get("structure_file") else None
        if key is None:
            raise ValueError("gust_psd deck reads RANDPS / TABRND1 from the aero_deck (Nastran deck): give aero_deck")
        tb = read_deck_psd(_p(key), float(v.get("length_scale", 1.0)), v.get("velocity"), log)
        if v.get("gust_psd_interp") is not None:
            tb.interp = interp
        return tb
    return None


# ----------------------------------------------------------------------------- structural outputs
MOTION_DOFS = ("ux", "uy", "uz", "rx", "ry", "rz")
REACTION_NAMES = ("fx", "fy", "fz", "mx", "my", "mz")


def _comp(x) -> int:
    """Component 'ux'..'rz', 'fx'..'mz' or Nastran 1..6 -> 0..5."""
    s = str(x).strip().lower()
    if s in MOTION_DOFS:
        return MOTION_DOFS.index(s)
    if s in REACTION_NAMES:
        return REACTION_NAMES.index(s)
    try:
        c = int(float(s))
    except ValueError:
        c = 0
    if 1 <= c <= 6:
        return c - 1
    raise ValueError(f"component {x!r}: use ux, uy, uz, rx, ry, rz (or 1 .. 6)")


def reaction_pairs(val) -> list:
    """``reaction_dofs`` (node, component, node, component, ...) -> [(node id, 0..5)]."""
    items = val if isinstance(val, (list, tuple)) else str(val).replace(",", " ").split()
    items = [x for x in items if str(x).strip() != ""]
    if len(items) % 2 or not items:
        raise ValueError(f"{_w('reaction_dofs')}: give pairs of node id and component (e.g. 11, rz)")
    out = []
    for n, c in zip(items[0::2], items[1::2]):
        try:
            nid = int(float(n))
        except (TypeError, ValueError):
            raise ValueError(f"{_w('reaction_dofs')}: {n!r} is not a node id") from None
        out.append((nid, _comp(c)))
    return out


def _node_rows(case, nid: int, where: str) -> int:
    ids = getattr(case.modal, "node_ids", None)
    ids = np.arange(1, case.modal.nodes.shape[0] + 1) if ids is None else np.asarray(ids, int)
    hit = np.flatnonzero(ids == int(nid))
    if not hit.size:
        raise ValueError(f"{_w(where)}: node {nid} is not a node of the modal model")
    return int(hit[0])


def _pad_modes(rows, ns: int):
    """(nr, nmodes) -> (nr, ns): zero columns for extra coordinates (hinge degrees of freedom)."""
    rows = np.atleast_2d(rows)
    if rows.shape[1] >= ns:
        return rows[:, :ns]
    return np.hstack([rows, np.zeros((rows.shape[0], ns - rows.shape[1]))])


def node_output_group(case, ns: int, nodes, dofs=("uz",)):
    """Output group of node displacements ``node<ID>.<dof>`` [m, rad] in the case (aerodynamic) axes: the mode
    shapes of the modal model at the node times ``eta`` (``stiffness`` rows of an
    :class:`flaap.timedomain.OutputGroup`)."""
    from .timedomain import OutputGroup
    dofs = [str(d).lower() for d in ([dofs] if isinstance(dofs, str) else dofs)]
    for d in dofs:
        if d not in MOTION_DOFS:
            raise ValueError(f"{_w('response_dofs')} {d!r}: use {_or(MOTION_DOFS)}")
    sh = np.asarray(case.modal.shapes)
    labels, rows = [], []
    for n in ([nodes] if not isinstance(nodes, (list, tuple)) else nodes):
        j = _node_rows(case, int(n), "response_nodes")
        for d in dofs:
            labels.append(f"node{int(n)}.{d}")
            rows.append(sh[j, MOTION_DOFS.index(d), :])
    return OutputGroup(labels, stiffness=_pad_modes(np.array(rows), ns), elastic=False)   # kinematic: no i g


def reaction_output_group(case, ns: int, pairs):
    """Output group of constraint (SPC) forces ``reaction<ID>.<fx..mz>`` of a Nastran FE deck (``structure
    nastran`` with a bulk deck): ``K[c, :] u + M[c, :] u''`` at the constrained DOF ``c`` (component of the
    grid's displacement system, the deck's axes), as NASTRAN's SPCF without the applied load at that DOF, in N
    and N m.  ``u`` is the mode shapes of the case, taken back to the deck's axes and units."""
    from .timedomain import OutputGroup
    fe = case.extra.get("nastran_fe")
    if fe is None:
        raise ValueError(f"{_w('reaction_dofs')} needs structure nastran with a bulk / run deck (the FE matrices)")
    sh = np.asarray(case.modal.shapes, float)                    # (Nn, 6, nm) case axes, SI
    nm = sh.shape[2]
    T = case.extra.get("transform")
    if T is not None and not T.identity:
        Q = np.asarray(T.matrix, float)
        sh = sh.copy()
        sh[:, :3, :] = np.einsum("ji,njm->nim", Q, sh[:, :3, :])            # Q^T u per node
        sh[:, 3:, :] = T.det * np.einsum("ji,njm->nim", Q, sh[:, 3:, :])
    ls = float(case.values.get("length_scale", 1.0))
    ms = float(case.values.get("mass_scale", 1.0))
    sh[:, :3, :] = sh[:, :3, :] / ls
    ids = getattr(case.modal, "node_ids", None)
    ids = np.arange(1, sh.shape[0] + 1) if ids is None else np.asarray(ids, int)
    fe_ids = np.asarray(fe.node_ids, int)
    U = np.zeros((6 * fe_ids.size, nm))
    have = np.zeros(fe_ids.size, bool)
    for r, nid in enumerate(ids):
        k = np.flatnonzero(fe_ids == nid)
        if k.size:
            U[6 * k[0]:6 * k[0] + 6] = sh[r]
            have[k[0]] = True
    Kc, Mc = fe.K.tocsr(), fe.M.tocsr()
    labels, rk, rm = [], [], []
    for nid, c in pairs:
        k = np.flatnonzero(fe_ids == int(nid))
        if not k.size:
            raise ValueError(f"{_w('reaction_dofs')}: node {nid} is not a grid of the deck")
        dof = 6 * int(k[0]) + int(c)
        cols = np.union1d(Kc[dof].indices, Mc[dof].indices)
        miss = sorted({int(fe_ids[j // 6]) for j in cols if not have[j // 6]})
        if miss:
            raise ValueError(f"{_w('reaction_dofs')} {nid} {REACTION_NAMES[c]}: the stiffness / mass row couples to "
                             f"grid(s) {miss[:6]} that the modal model does not hold")
        sc = ms * ls if c < 3 else ms * ls * ls                   # deck force / moment unit -> N / N m
        rk.append(np.asarray(Kc[dof] @ U).ravel() * sc)
        rm.append(np.asarray(Mc[dof] @ U).ravel() * sc)
        labels.append(f"reaction{int(nid)}.{REACTION_NAMES[c]}")
    return OutputGroup(labels, inertia=_pad_modes(np.array(rm), ns), stiffness=_pad_modes(np.array(rk), ns))


def spectrum(v: dict) -> str:
    """gust_psd -> the ``spectrum`` argument of :mod:`flaap.gust` (von_karman | dryden | table)."""
    k = str(v.get("gust_psd", "vonkarman")).lower()
    return "dryden" if k == "dryden" else "table" if k in ("table", "deck") else "von_karman"


def spectrum_name(v: dict) -> str:
    """Display name of the gust_psd spectrum (titles of turbulence_psd / timehist_turbulence)."""
    s = spectrum(v)
    if s == "table":
        return "tabulated (" + (ACTIVE_PSD.source if ACTIVE_PSD is not None else "gust_psd table") + ")"
    return "Dryden" if s == "dryden" else "von Karman"


def _psd_function(v: dict):
    from . import gust as G
    return G.psd_function(spectrum(v))


def realisation_components(v: dict, V: float, sigma: float, L: float, w_hi: float, nf: int = 1500):
    """Frequencies ``om_i = i w_hi / nf`` and amplitudes ``A_i`` of the cosines of :func:`realisation`.

    ``A_i^2 / 2`` is the integral of the one-sided PSD over the band of component ``i``,
    ``[(i - 1/2) d_om, (i + 1/2) d_om]``, with the first band extended down to 0 (``[0, 3 d_om / 2]``) and the
    last cut at ``w_hi``: the band represented is ``[0, w_hi]`` and ``sum A_i^2 / 2`` is the PSD integral over it
    (quadrature to ~1e-9).  The bands used to be a one-point (right end) rule that lost the part of the PSD
    below ``d_om / 2`` - the whole knee of the von Karman / Dryden spectrum when ``d_om`` exceeds ``V / L``
    (37 % of the variance in one case)."""
    psd_f = _psd_function(v)
    nf = int(nf)
    dw = w_hi / nf
    om = dw * np.arange(1, nf + 1)
    edges = np.clip((np.arange(nf + 1) + 0.5) * dw, 0.0, w_hi)
    edges[0] = 0.0
    xg, wg_ = np.polynomial.legendre.leggauss(8)

    def gl(a, b):                        # integral of the PSD over [a, b] arrays, 8-point Gauss-Legendre
        h = 0.5 * (b - a)
        x = 0.5 * (a + b)[:, None] + h[:, None] * xg[None, :]
        return (psd_f(x, V, sigma, L) * wg_[None, :]).sum(axis=1) * h

    I = gl(edges[:-1], edges[1:])
    # first band: the knee of the spectrum (V / L) can lie far below its upper end, resolve it geometrically
    top = float(edges[1])
    eps = 1e-3 * min(top, V / L)
    sub = np.concatenate([[0.0], np.geomspace(eps, top, 80)])
    I[0] = float(gl(sub[:-1], sub[1:]).sum())
    return om, np.sqrt(2.0 * I)


def realisation_variance(v: dict, V: float, sigma: float, L: float, w_hi: float, nf: int = 1500) -> float:
    """``E[w_g^2]`` of :func:`realisation`: the PSD integral over the represented band ``[0, w_hi]`` [(m/s)^2]
    (``sigma^2`` less the tail above ``w_hi``)."""
    return float(np.sum(realisation_components(v, V, sigma, L, w_hi, nf)[1] ** 2) / 2.0)


def realisation_lines(T: float, w_hi: float) -> int:
    """Number of cosines of :func:`realisation` for a record of ``T`` seconds.  Equally spaced frequencies repeat
    after ``2 pi nf / w_hi``: 1500, and more where the record would be longer than that."""
    return max(1500, int(np.ceil(1.05 * float(T) * float(w_hi) / (2 * np.pi))))


def realisation(v: dict, V: float, sigma: float, L: float, t, w_hi: float, nf: int = 1500, seed=None):
    """One random turbulence realisation (sum of ``nf`` cosines with random phases) of the ``gust_psd`` spectrum.

    ``w_g(t) = sum_i A_i cos(om_i t + ph_i)`` on ``om_i = i w_hi / nf``, ``A_i^2 / 2`` the integral of the one-sided
    PSD per rad/s (:func:`flaap.gust.von_karman_psd` or :func:`flaap.gust.dryden_psd`) over the band of
    component ``i`` (:func:`realisation_components`), so ``E[w_g^2]`` is the PSD integral over ``[0, w_hi]``
    (:func:`realisation_variance`; ``sigma^2`` for ``w_hi`` well above ``V / L``).  Returns ``(wg, wg_dot)``
    (the derivative is analytic) on the time vector ``t``; ``seed`` defaults to ``turbulence_seed`` (1)."""
    om, A = realisation_components(v, V, sigma, L, w_hi, nf)
    ph = np.random.default_rng(int(v.get("turbulence_seed", 1) if seed is None else seed)).uniform(0, 2 * np.pi, nf)
    t = np.asarray(t, float)
    wg, wgd = np.empty(t.size), np.empty(t.size)
    n = max(1, 2_000_000 // nf)                                     # a long record in pieces of about 16 MB
    for a in range(0, t.size, n):
        arg = t[a:a + n, None] * om[None, :] + ph[None, :]
        wg[a:a + n], wgd[a:a + n] = np.cos(arg) @ A, -np.sin(arg) @ (A * om)
    return wg, wgd
