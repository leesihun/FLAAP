"""Gust load analysis: discrete 1-cos gusts and continuous turbulence.

Gust inputs are the vertical gust velocity ``w_g`` (positive *up*) at the
gust reference point ``x_0`` of the aerodynamic model (by default the most
forward point of the mesh); the penetration delay of every box is part of
the gust GAF column ``Q_g``.

Discrete gust (CS-25.341(a) / FAR 25.341(a))::

    w_g(s) = U_ds / 2 (1 - cos(pi s / H)),   0 <= s <= 2H,  s = V t
    U_ds   = U_ref F_g (H / 106.68 m)^(1/6)      (H = 9 .. 106.68 m)

``U_ref`` is 17.07 m/s EAS at sea level, linearly reduced to 13.41 m/s at
4572 m and 6.36 m/s at 18288 m (halved at V_D).

Continuous turbulence (CS-25.341(b)) with the von Karman spectrum
(L = 762 m)::

    Phi(W) = sigma^2 L/pi (1 + 8/3 (1.339 L W)^2) / (1 + (1.339 L W)^2)^(11/6)

``A_bar = sigma_y / sigma_w`` and ``N_0`` (zero crossings) are computed from
the frequency response of the time-domain model or directly from the
tabulated GAFs (:func:`frequency_response_gust`).  The design load is
``y_1g +/- U_sigma A_bar`` with ``U_sigma`` = 27.43 m/s TAS (sea level)
reducing to 24.08 m/s TAS at 7315 m.

Frequency response of the continuous gust (gust route; :func:`turbulence_frf`): by default the Roger state
space (the GAF table is never interpolated, the RFA is fitted to it).  ``turbulence_method direct`` solves the
tabulated GAFs at every frequency line with ``Q(k)`` interpolated in k by :func:`gaf_at` (``gaf_interp`` cubic,
the default and the interpolant of the flutter solvers, or linear).  Structural damping ``g`` enters the
frequency response as ``K (1 + i g)`` (Nastran PARAM G / TABDMP1 type G); the time integrations take the
equivalent viscous damping :func:`equivalent_viscous`.  A tabulated gust PSD (``gust_psd table`` / ``deck``,
:class:`flaap.gust_shapes.PsdTable`) is integrated by the trapezoid rule on the frequency lines, as NASTRAN does
on its FREQ lines.

The constants follow the text of 14 CFR 25.341 (the same as CS-25.341), as fetched on 2026-12-05 from
https://www.law.cornell.edu/cfr/text/14/25.341,
https://www.govinfo.gov/content/pkg/CFR-2023-title14-vol1/xml/CFR-2023-title14-vol1-sec25-341.xml and
https://www.ecfr.gov/api/renderer/v1/content/enhanced/current/title-14?part=25&section=25.341 :

* (a)(3) "A sufficient number of gust gradient distances in the range 30 feet to 350 feet must be
  investigated" -> :data:`H_MIN`, :data:`H_MAX`; the launcher sweeps the range and refines around the
  worst gradient (:func:`refine_gust_envelope`).
* (a)(4) "Uds = Uref Fg (H/350)^1/6" with "Uref = the reference gust velocity in equivalent airspeed",
  "Fg = the flight profile alleviation factor", "H = the gust gradient which is the distance (feet)
  parallel to the airplane's flight path".
* (a)(5) "reference gust velocities of 56.0 ft/sec EAS must be considered at sea level", "reduced
  linearly from 56.0 ft/sec EAS at sea level to 44.0 ft/sec EAS at 15,000 feet", "further reduced
  linearly from 44.0 ft/sec EAS at 15,000 feet to 20.86 ft/sec EAS at 60,000 feet"; at V_D "0.5 times".
* (a)(6) "The flight profile alleviation factor, Fg, must be increased linearly from the sea level value
  to a value of 1.0 at the maximum operating altitude defined in Sec. 25.1527", sea level
  Fg = 0.5 (Fgz + Fgm), Fgz = 1 - Zmo/250000, Fgm = sqrt(R2 tan(pi R1/4)) (the square root is in the
  official equation image https://img.federalregister.gov/EN08MR96.004/EN08MR96.004_original_size.png;
  the Cornell HTML drops it), "R1 = Maximum Landing Weight / Maximum Take-off Weight", "R2 = Maximum
  Zero Fuel Weight / Maximum Take-off Weight", "Zmo = Maximum operating altitude defined in Sec. 25.1527
  (feet)" (section sign and Greek sigma written in ASCII here).
* (b)(3) "Usigma = Usigmaref Fg", "Usigmaref is the reference turbulence intensity that varies linearly
  with altitude from 90 fps (TAS) at sea level to 79 fps (TAS) at 24,000 feet and is then constant at
  79 fps (TAS) up to the altitude of 60,000 feet."
"""
from __future__ import annotations

import copy
from dataclasses import dataclass

import numpy as np
from scipy.integrate import trapezoid

from .aero.gaf import gaf_spline
from .atmosphere import isa, standard

H_MAX = 106.68          # 350 ft
H_MIN = 9.144           # 30 ft
L_VK = 762.0            # 2500 ft


# ----------------------------------------------------------------------
# certification gust definitions
# ----------------------------------------------------------------------
def cs25_uref(altitude: float, at_vd: bool = False) -> float:
    """Reference gust velocity U_ref [m/s EAS] (CS-25.341(a)(5))."""
    h = float(altitude)
    if h <= 4572.0:
        u = 17.07 + (13.41 - 17.07) * h / 4572.0
    else:
        u = 13.41 + (6.36 - 13.41) * min(h - 4572.0, 18288.0 - 4572.0) / (18288.0 - 4572.0)
    return 0.5 * u if at_vd else u


def cs25_fg(zmo: float, mlw: float, mtow: float, mzfw: float) -> float:
    """Flight profile alleviation factor F_g at sea level (14 CFR / CS-25.341(a)(6)).

    ``zmo`` in metres (Z_mo / 250000 ft = zmo / 76200 m); the weights in any one unit.
    Fg = 0.5 (Fgz + Fgm), Fgz = 1 - Zmo/250000, Fgm = sqrt(R2 tan(pi R1/4)), R1 = MLW/MTOW,
    R2 = MZFW/MTOW (official equation image:
    https://img.federalregister.gov/EN08MR96.004/EN08MR96.004_original_size.png)."""
    R1, R2 = mlw / mtow, mzfw / mtow
    Fgz = 1.0 - zmo / 76200.0
    Fgm = np.sqrt(R2 * np.tan(np.pi * R1 / 4.0))
    return 0.5 * (Fgz + Fgm)


def fg_at_altitude(fg_sl: float, altitude: float, zmo: float) -> float:
    """F_g increases linearly from the sea level value to 1.0 at Z_mo (25.341(a)(6): "must be increased
    linearly from the sea level value to a value of 1.0 at the maximum operating altitude"); 1.0 above."""
    if zmo <= 0:
        return 1.0
    return float(fg_sl + (1.0 - fg_sl) * min(max(altitude / zmo, 0.0), 1.0))


def design_gust_velocity(H: float, altitude: float, fg: float = 1.0, at_vd: bool = False,
                         tas: bool = True) -> float:
    """U_ds for gust gradient ``H`` [m] (half the gust length)."""
    u = cs25_uref(altitude, at_vd) * fg * (H / H_MAX) ** (1.0 / 6.0)
    if tas:
        u *= np.sqrt(standard(0.0).density / isa(altitude).density)
    return u


def cs25_usigma(altitude: float, at_vd: bool = False) -> float:
    """Continuous turbulence reference intensity U_sigma_ref [m/s TAS]."""
    h = float(altitude)
    u = 27.43 + (24.08 - 27.43) * min(h, 7315.0) / 7315.0
    return 0.5 * u if at_vd else u


def gust_gradients(n: int = 8, hmin: float = H_MIN, hmax: float = H_MAX) -> np.ndarray:
    """Gust gradients spread geometrically over the certification range."""
    return np.geomspace(hmin, hmax, n)


def one_minus_cosine(t, V: float, H: float, Uds: float, t0: float = 0.0):
    """1-cos gust velocity and its time derivative at the gust reference."""
    t = np.asarray(t, float)
    s = V * (t - t0)
    on = (s >= 0) & (s <= 2 * H)
    wg = np.where(on, 0.5 * Uds * (1 - np.cos(np.pi * s / H)), 0.0)
    wgd = np.where(on, 0.5 * Uds * np.pi * V / H * np.sin(np.pi * s / H), 0.0)
    return wg, wgd


# ----------------------------------------------------------------------
# turbulence spectra
# ----------------------------------------------------------------------
def von_karman_psd(omega, V: float, sigma: float = 1.0, L: float = L_VK):
    """One-sided vertical gust PSD per rad/s (integrates to sigma^2)."""
    Om = np.asarray(omega, float) / V
    a = (1.339 * L * Om) ** 2
    return sigma ** 2 * L / np.pi * (1 + 8.0 / 3.0 * a) / (1 + a) ** (11.0 / 6.0) / V


def dryden_psd(omega, V: float, sigma: float = 1.0, L: float = L_VK):
    Om = np.asarray(omega, float) / V
    a = (L * Om) ** 2
    return sigma ** 2 * L / np.pi * (1 + 3 * a) / (1 + a) ** 2 / V


def psd_function(spectrum="von_karman"):
    """The one-sided gust PSD per rad/s ``f(omega, V, sigma, L)`` of ``spectrum``: ``"von_karman"``,
    ``"dryden"``, ``"table"`` (the tabulated spectrum of the running gust route,
    :data:`flaap.gust_shapes.ACTIVE_PSD`, scaled to unit variance) or a callable (returned as it is)."""
    if callable(spectrum):
        return spectrum
    if spectrum == "dryden":
        return dryden_psd
    if spectrum == "table":
        from .gust_shapes import ACTIVE_PSD
        if ACTIVE_PSD is None:
            raise ValueError("gust_psd table / deck: no tabulated spectrum is active")
        return ACTIVE_PSD.psd_omega
    return von_karman_psd


# ----------------------------------------------------------------------
# time-domain discrete gust
# ----------------------------------------------------------------------
@dataclass
class GustResult:
    t: np.ndarray
    y: np.ndarray            # (nt, nout)
    labels: list[str]
    wg: np.ndarray
    H: float
    Uds: float
    note: str = ""           # post-gust window remark (post_gust_time), empty when the window is adequate

    def peak(self, name: str):
        i = self.labels.index(name)
        return float(self.y[:, i].max()), float(self.y[:, i].min())


#: discrete gust profile of the running gust route (:func:`flaap.gust_shapes.setup_gust`; None = 1-cos), used by
#: :func:`discrete_gust` when no ``shape`` is passed (so every caller of one run sees the same shape)
ACTIVE_PROFILE = None


def discrete_gust(ss, V: float, H: float, Uds: float, t_end: float | None = None,
                  dt: float | None = None, sign: float = 1.0, shape=None) -> GustResult:
    """Simulate a discrete gust on a state space from
    :meth:`flaap.timedomain.AeroelasticSystem.state_space` (with gust): 1-cos, or ``shape`` /
    :data:`ACTIVE_PROFILE` (a :class:`flaap.gust_shapes.GustProfile`: sharp, ramp, sine, table)."""
    if "wg" not in ss.inputs:
        raise ValueError("state space has no gust input")
    if isinstance(ss, DirectGust):                      # gust_method direct: tabulated GAFs + Fourier transform
        t, wg, y = ss.history(H, sign * Uds, t_end, dt)
        return GustResult(t, y, list(ss.outputs), wg, H, sign * Uds, ss.note)
    shape = ACTIVE_PROFILE if shape is None else shape
    if shape is not None and getattr(shape, "shape", "1-cos") == "1-cos":
        shape = None                                    # the original 1-cos path, bit for bit
    wmax = np.max(np.abs(ss.eig().imag)) if ss.n else 1.0
    lg = 2 * H if shape is None else shape.length(V, H)          # distance over which the profile varies
    dt = dt or (min(lg / V / 50.0, 2 * np.pi / max(wmax, 1e-6) / 20.0) if lg > 0
                else 2 * np.pi / max(wmax, 1e-6) / 20.0)
    note = ""
    if not t_end:
        tpost, note = post_gust_time(ss)
        t_end = lg / V + tpost
    t = np.arange(0.0, t_end + dt / 2, dt)
    x0 = None
    if shape is None:
        wg, wgd = one_minus_cosine(t, V, H, sign * Uds)
    else:
        wg, wgd, jump = shape(t, V, H, sign * Uds)
        if jump:                        # step: dw/dt = jump delta(t) -> x(0+) = B_wgdot jump
            x0 = ss.B[:, ss.inputs.index("wg_dot")] * jump
    u = np.zeros((t.size, len(ss.inputs)))
    u[:, ss.inputs.index("wg")] = wg
    u[:, ss.inputs.index("wg_dot")] = wgd
    y, _ = ss.simulate(t, u, x0)
    return GustResult(t, y, list(ss.outputs), wg, H, sign * Uds, note)


def post_gust_time(ss, floor: float = 2.0, periods: float = 2.0, cap: float = 30.0, zeta_max: float = 0.7):
    """Simulated time after the gust has passed: ``max(floor, periods x T_low)`` with ``T_low`` the period of
    the lowest oscillatory root of the state space, capped at ``cap`` s.  Only roots with damping ratio
    ``< zeta_max`` count: the Roger lag roots are real or (after coupling) nearly real with zeta ~ 1 (Goland:
    -59.4 + 0.02i), which would otherwise give periods of minutes.  Returns ``(t_post, note)``; ``note`` is
    non-empty when the cap cuts the window (the peak of a slow mode, e.g. a phugoid, may then lie outside
    it).  Audit A3/U5: the former fixed 2 s did not cover two periods of modes below 1 Hz."""
    lam = ss.eig() if ss.n else np.zeros(0)
    w = np.abs(lam.imag)
    zeta = -lam.real / np.maximum(np.abs(lam), 1e-300)
    osc = w[(w > 1e-3) & (zeta < zeta_max)]
    if osc.size == 0:
        return float(floor), ""
    T = 2 * np.pi / float(osc.min())
    t = max(float(floor), periods * T)
    if t > cap:
        return float(cap), (f"post-gust window capped at {cap:g} s: the lowest oscillatory root "
                            f"({1.0 / T:.3g} Hz) needs {periods:g} periods = {periods * T:.3g} s; a later peak "
                            f"of that mode is not captured")
    return t, ""


def refine_gust_envelope(ss, V: float, env: dict, uds_func, label: str, rounds: int = 3,
                         t_end: float | None = None) -> dict:
    """Bisection around the gradient of the largest peak ``|y|`` of output ``label``.

    14 CFR 25.341(a)(3) asks for "a sufficient number of gust gradient distances in the range 30 feet to
    350 feet"; a coarse sweep can miss the critical H between two points.  Each round runs the midpoints
    between the current best H and its two neighbours (2 runs) and keeps the best; the search stays inside
    ``[min H, max H]`` of the sweep.  Every new run is merged into ``env`` (all outputs), which is returned
    sorted by H with ``env['refined']`` = the added gradients and ``critical_H`` recomputed."""
    H = [float(h) for h in env["H"]]
    mx, mn = [np.asarray(r) for r in env["max"]], [np.asarray(r) for r in env["min"]]
    labels = list(env["labels"])
    j = labels.index(label)
    idx = ss.index(labels)
    added = []

    def amp_of(i):
        return max(abs(float(mx[i][j])), abs(float(mn[i][j])))

    for _ in range(max(int(rounds), 0)):
        order = np.argsort(H)
        hs = [H[i] for i in order]
        b = int(np.argmax([amp_of(i) for i in order]))
        cand = []
        if b > 0:
            cand.append(0.5 * (hs[b - 1] + hs[b]))
        if b < len(hs) - 1:
            cand.append(0.5 * (hs[b] + hs[b + 1]))
        cand = [h for h in cand if min(abs(h - x) for x in H) > 1e-6 * max(1.0, h)]
        if not cand:
            break
        for h in cand:
            r = discrete_gust(ss, V, h, uds_func(h), t_end=t_end)
            H.append(h)
            mx.append(r.y[:, idx].max(axis=0))
            mn.append(r.y[:, idx].min(axis=0))
            added.append(h)
    order = np.argsort(H)
    Hs = np.asarray(H)[order]
    MX, MN = np.array(mx)[order], np.array(mn)[order]
    amp = np.maximum(np.abs(MX), np.abs(MN))
    crit = {lab: float(Hs[np.argmax(amp[:, k])]) for k, lab in enumerate(labels)}
    out = dict(env)
    out.update({"H": Hs, "max": MX, "min": MN, "critical_H": crit, "refined": added})
    return out


def gust_envelope(system, V: float, rho: float, gradients, uds_func, outputs=None,
                  t_end: float | None = None, ss=None) -> dict:
    """Run a family of 1-cos gusts and return peak/min of each output (``ss``: a ready state space or
    :class:`DirectGust` of the system at this speed).

    ``uds_func(H) -> U_ds`` (TAS).  Returns ``{'H': ..., 'max': (nH, nout),
    'min': ..., 'labels': ..., 'critical_H': {label: H}}``.
    """
    ss = system.state_space(V, rho, gust=True) if ss is None else ss
    labels = ss.outputs if outputs is None else list(outputs)
    idx = ss.index(labels)
    mx, mn = [], []
    for H in gradients:
        r = discrete_gust(ss, V, H, uds_func(H), t_end=t_end)
        mx.append(r.y[:, idx].max(axis=0))
        mn.append(r.y[:, idx].min(axis=0))
    mx, mn = np.array(mx), np.array(mn)
    amp = np.maximum(np.abs(mx), np.abs(mn))
    crit = {lab: float(np.asarray(gradients)[np.argmax(amp[:, j])]) for j, lab in enumerate(labels)}
    return {"H": np.asarray(gradients), "max": mx, "min": mn, "labels": labels, "critical_H": crit}


# ----------------------------------------------------------------------
# frequency domain (directly on tabulated GAFs, no RFA)
# ----------------------------------------------------------------------
GAF_INTERPS = ("cubic", "linear")


def gaf_at(table, k: float, interp: str = "cubic"):
    """``(Q, Qg)`` of a :class:`flaap.aero.gaf.GAFTable` at reduced frequency ``k``.

    ``interp``: ``cubic`` (default; :meth:`GAFTable.interp`, a cubic spline through the tabulated k) or
    ``linear`` (straight lines between neighbouring tabulated k).  Below the first tabulated ``k0 > 0`` both use
    the extrapolation of :meth:`GAFTable.interp` (real part even in k, imaginary part odd); the caller clamps
    ``k`` to the largest tabulated value.  With few tabulated k (Nastran MKAERO1 decks often hold 3) the
    interpolant matters: BAH D11-03-1A (k = 0.02, 0.10, 0.50, gust route, validation/research/run_2026-12-14/
    fix_gust_psd) gives the RMS of the fuselage plunge -1.6 % (cubic) / -1.6 % (linear) against NASTRAN-95 and
    +0.6 % with 18 tabulated k; holding Q(k0) below the first k instead of extrapolating gave -28 % (the
    run_2026-12-13 harness), and the gust reference x0 moves the interpolated gust column by 0.15 % (its phase
    exp(-i k x0 / b) is interpolated with it)."""
    k = float(k)
    if interp == "cubic" or table.k.size < 2 or k < float(table.k[0]):
        return table.interp(k)
    if interp != "linear":
        raise ValueError(f"GAF interpolation {interp!r}: use {' or '.join(GAF_INTERPS)}")
    kk = table.k
    j = int(np.clip(np.searchsorted(kk, k) - 1, 0, kk.size - 2))
    t = (k - kk[j]) / (kk[j + 1] - kk[j])
    Q = table.Q[j] * (1 - t) + table.Q[j + 1] * t
    Qg = None if table.Qg is None else table.Qg[j] * (1 - t) + table.Qg[j + 1] * t
    return Q, Qg


def equivalent_viscous(M, K, g: float) -> np.ndarray:
    """Viscous damping matrix equivalent to the structural damping ``g`` (complex stiffness ``K (1 + i g)``)
    at the natural frequency of every mode: ``C_eq = M Phi diag(g omega_i) Phi^T M`` with ``K Phi = M Phi
    Omega^2`` and ``Phi^T M Phi = I`` (damping ratio ``zeta_i = g / 2``; zero for rigid-body modes).  Used where
    the model is integrated in time and ``K (1 + i g)`` has no time-domain form."""
    import scipy.linalg as sla
    M = np.atleast_2d(np.asarray(M, float))
    K = np.atleast_2d(np.asarray(K, float))
    if not g:
        return np.zeros_like(M)
    lam, Phi = sla.eigh(0.5 * (K + K.T), 0.5 * (M + M.T))
    w = np.sqrt(np.clip(lam, 0.0, None))
    MP = M @ Phi
    return float(g) * (MP * w[None, :]) @ MP.T


def frequency_response_gust(M, K, C, table, V: float, rho: float, omega, load_rows=None,
                            inertia=None, stiffness=None, g: float = 0.0, interp: str = "cubic"):
    """Modal response per unit gust velocity ``w_g`` (m/s) at ``omega``.

    Returns ``eta (nw, nm)`` and, if ``load_rows=(rows (nk,nr,nm), rows_g (nk,nr))``
    is given, the station loads ``(nw, nr)`` (aero + ``inertia @ eta''`` +
    ``stiffness @ eta``).  Reduced frequencies beyond the table are clamped
    (keep the excitation spectrum inside the tabulated range).  ``g``: structural damping as the complex
    stiffness ``K (1 + i g)`` (Nastran PARAM G / TABDMP1 type G); ``interp``: GAF interpolation in k
    (:func:`gaf_at`: cubic | linear).
    """
    omega = np.atleast_1d(np.asarray(omega, float))
    q = 0.5 * rho * V * V
    b = table.bref
    nm = M.shape[0]
    C = np.zeros_like(M) if C is None else C
    Kc = K * (1.0 + 1j * float(g)) if g else K
    kmax = table.k.max()
    if load_rows is not None:
        rows, rows_g = load_rows
        sR, sRg = gaf_spline(table.k, rows), gaf_spline(table.k, rows_g)
    eta = np.zeros((omega.size, nm), complex)
    loads = None if load_rows is None else np.zeros((omega.size, rows.shape[1]), complex)
    for i, w in enumerate(omega):
        k = min(w * b / V, kmax)
        Q, Qg = gaf_at(table, k, interp)
        Z = -w * w * M + 1j * w * C + Kc - q * Q[:nm, :nm]
        e = np.linalg.solve(Z, q * Qg[:nm] / V)
        eta[i] = e
        if loads is not None:
            L = q * (sR(k)[:, :nm] @ e + sRg(k) / V)
            if inertia is not None:
                L = L + inertia @ (-w * w * e)
            if stiffness is not None:
                L = L + (1.0 + 1j * float(g)) * (stiffness @ e)       # the elastic force carries K (1 + i g)
            loads[i] = L
    return eta, loads


def fft_response(t, wg, H_of_omega):
    """Time response to the gust history ``wg(t)`` given a transfer function
    ``H_of_omega(omega) -> (nw, nout)``; zero-padded FFT (linear convolution)."""
    t = np.asarray(t, float)
    dt = t[1] - t[0]
    n = 2 * t.size
    W = np.fft.rfft(wg, n)
    om = 2 * np.pi * np.fft.rfftfreq(n, dt)
    Hm = H_of_omega(om)
    Y = Hm * W[:, None]
    y = np.fft.irfft(Y, n, axis=0)[:t.size]
    return y


# ----------------------------------------------------------------------
# continuous turbulence
# ----------------------------------------------------------------------
def turbulence_lines(w_hi: float, V: float, L: float = L_VK, n: int = 4000) -> np.ndarray:
    """Default frequency lines [rad/s] of the turbulence integrals: ``n`` even lines up to ``w_hi`` plus 400 lines below
    ``20 V / L``.  The spectrum bends at omega ~ V / L; even lines alone (spacing 1.9 V / L for a wing with roots up to
    400 rad/s at 100 m/s) gave an RMS up to 2.4 % low."""
    w = np.linspace(1e-3, w_hi, n)
    knee = min(20.0 * V / L, w_hi)
    if knee / 400.0 >= w[1] - w[0]:
        return w
    return np.unique(np.r_[np.linspace(1e-3, knee, 400), w])


def turbulence_from_ss(ss, V: float, outputs=None, omega=None, L: float = L_VK,
                       spectrum: str = "von_karman") -> dict:
    """A_bar and N_0 of outputs of a state space (inputs ``wg``, ``wg_dot``)."""
    omega = turbulence_lines(2.5 * np.max(np.abs(ss.eig().imag)), V, L) if omega is None else omega
    H = ss.freq_response(omega, inputs=["wg", "wg_dot"], outputs=outputs)
    Ht = H[:, :, 0] + 1j * omega[:, None] * H[:, :, 1]
    labels = ss.outputs if outputs is None else list(outputs)
    return turbulence_stats(omega, Ht, V, labels, L, spectrum)


def spectral_moments(omega, psd):
    """Integrate S and omega**2 S exactly for a piecewise linear PSD.

    The power itself is linearly interpolated, not its product with omega**2.
    The first axis indexes possibly nonuniform one-sided angular frequencies.
    All remaining axes are independent output dimensions.
    """
    x = np.asarray(omega, float)
    s = np.asarray(psd)
    if (x.ndim != 1 or len(x)<2 or s.ndim<1 or s.shape[0]!=len(x) or
            not np.isfinite(x).all() or x[0]<0 or not (np.diff(x)>0).all()
            or not np.isfinite(s).all() or np.iscomplexobj(s) or (s<0).any()):
        raise ValueError("Expected increasing nonnegative omega and finite nonnegative output PSDs")
    dx = np.diff(x)
    a = x[:-1]
    left = dx * (.5*a*a + dx*(a/3. + dx/12.))
    right = dx * (.5*a*a + dx*(2.*a/3. + dx/4.))
    w2 = np.r_[left,0.] + np.r_[0.,right]
    return trapezoid(s, x, axis=0), np.einsum("i,i...->...",w2,s)


def turbulence_stats(omega, Hw, V: float, labels, L: float = L_VK,
                     spectrum="von_karman") -> dict:
    """``Hw`` (nw, nout) transfer functions output / w_g.  ``spectrum``: see :func:`psd_function` (the PSD is
    taken at unit gust variance, so ``Abar`` is the output RMS per 1 m/s of gust RMS).  Use linear interpolation of
    the output PSD on the given ``omega`` grid for both spectral moments."""
    psd = psd_function(spectrum)
    Phi = psd(omega, V, 1.0, L)
    Sy = np.abs(Hw) ** 2 * Phi[:, None]
    m0, m2 = spectral_moments(omega, Sy)
    Abar = np.sqrt(m0)
    N0 = np.sqrt(m2 / np.maximum(m0, 1e-300)) / (2 * np.pi)
    return {"labels": list(labels), "Abar": Abar, "N0": N0, "omega": omega, "psd": Sy, "H": Hw}


# ----------------------------------------------------------------------
# continuous turbulence: transfer functions with structural damping / on the tabulated GAFs
# ----------------------------------------------------------------------
TURBULENCE_METHODS = ("rfa", "direct")          # of turbulence_frf; the launcher key adds auto


def _rational(R, p, beta):
    """``R0 + p R1 + p^2 R2 + sum_l p / (p + beta_l) R_{3+l}`` of Roger coefficients ``R`` (3 + L, ...)."""
    out = R[0] + p * R[1] + p * p * R[2]
    for l, b in enumerate(np.asarray(beta, float)):
        out = out + p / (p + b) * R[3 + l]
    return out


def _rational_gust(Rg, p, beta):
    """Gust rows as the state space takes them: ``Rg0 + p Rg1 + sum_l p / (p + beta_l) Rg_{3+l}`` (no p^2 term:
    the gust acceleration is no input)."""
    out = Rg[0] + p * Rg[1]
    for l, b in enumerate(np.asarray(beta, float)):
        out = out + p / (p + b) * Rg[3 + l]
    return out


def gust_fit_error(system, table) -> float | None:
    """Relative RMS misfit of the rational gust column halfway between the tabulated k, against the cubic
    interpolation of the table (the fit error on the tabulated k does not show an oscillation between them)."""
    if table is None or table.Qg is None or table.k.size < 4:
        return None
    Ag = getattr(system.rfa, "gust_coef", None)
    Ag = getattr(system.rfa, "Ag", None) if Ag is None else Ag
    if Ag is None:
        return None
    km = 0.5 * (table.k[1:] + table.k[:-1])
    ref = np.array([table.interp(k)[1] for k in km])
    fit = np.array([_rational_gust(Ag, 1j * k, system.beta_gust) for k in km])
    return float(np.linalg.norm(fit - ref) / max(np.linalg.norm(ref), 1e-300))


def turbulence_frf(system, V: float, rho: float, omega, outputs, *, g: float = 0.0, method: str = "rfa",
                   table=None, interp: str = "cubic", C=None, active=None) -> np.ndarray:
    """Transfer functions ``output / w_g`` (nw, nout) of the outputs ``outputs`` (labels of
    ``system.state_space``) for the continuous-turbulence statistics.

    ``method``:

    * ``rfa`` - the Roger state space of ``system`` (as :func:`turbulence_from_ss`).  ``g > 0``: structural
      damping as the complex stiffness ``K (1 + i g)``; the state space gets one generalized-force input per
      mode and the loop ``f = -i g K eta`` is closed at every frequency (exact for the RFA model).
    * ``direct`` - the tabulated GAFs at every frequency, no RFA:
      ``[-w^2 M + i w C + K (1 + i g) - q Q(k)] eta = q Q_g(k) / V``, ``Q(k)`` from :func:`gaf_at` (``interp``
      cubic | linear; ``k`` clamped to the largest tabulated value).  The aerodynamic rows of an output group
      (station loads) are interpolated in the same way from their own table (``OutputGroup.tab``); a group
      that has only the rational fit ``R(ik)`` uses that.

    ``C``: viscous damping matrix (default ``system.C``; the gust route passes the one without the time-domain
    equivalent of ``g``).  ``active``: frequencies to evaluate (the others give 0, e.g. where the gust PSD is
    zero; this also skips omega = 0 of a free-flying model)."""
    omega = np.atleast_1d(np.asarray(omega, float))
    outputs = list(outputs)
    act = np.ones(omega.size, bool) if active is None else np.asarray(active, bool)
    Hout = np.zeros((omega.size, len(outputs)), complex)
    om = omega[act]
    if om.size == 0:
        return Hout
    ns, nm = system.ns, system.nm
    C0 = system.C if C is None else np.asarray(C, float)
    g = float(g or 0.0)
    if method == "rfa":
        # g > 0: the open loop carries the equivalent viscous damping C_eq (no undamped pole on the frequency
        # axis) and the loop closes the rest, f = -i (g K - w C_eq) eta
        Ceq = equivalent_viscous(system.M, system.K, g) if g else None
        Csave = system.C
        system.C = C0 if Ceq is None else C0 + Ceq
        try:
            if not g:
                ss = system.state_space(V, rho)
                H = ss.freq_response(om, inputs=["wg", "wg_dot"], outputs=outputs)
                Hout[act] = H[:, :, 0] + 1j * om[:, None] * H[:, :, 1]
                return Hout
            ss = system.state_space(V, rho, forces=np.eye(ns))
        finally:
            system.C = Csave
        fin = [f"force{j + 1}" for j in range(ns)]
        elab = [f"eta:{s}" for s in system.names[:ns]]
        H = ss.freq_response(om, inputs=["wg", "wg_dot"] + fin, outputs=outputs + elab)
        Hw = H[:, :, 0] + 1j * om[:, None] * H[:, :, 1]
        Hf = H[:, :, 2:]
        no = len(outputs)
        K = system.K
        res = np.zeros((om.size, no), complex)
        I = np.eye(ns)
        Sg = np.zeros((no, ns))                    # stiffness rows of the output groups: their elastic force carries i g
        opos = {o: j for j, o in enumerate(outputs)}
        for grp in system.groups:
            if grp.stiffness is not None and getattr(grp, "elastic", True):   # node displacements carry no i g
                for r, lab in enumerate(grp.labels):
                    if lab in opos:
                        Sg[opos[lab]] = np.asarray(grp.stiffness)[r, :ns]
        for i in range(om.size):
            D = 1j * (g * K - om[i] * Ceq)
            Ef = Hf[i, no:]
            eta = np.linalg.solve(I + Ef @ D, Hw[i, no:])
            res[i] = Hw[i, :no] - Hf[i, :no] @ (D @ eta) + 1j * g * (Sg @ eta)
        Hout[act] = res
        return Hout
    if method != "direct":
        raise ValueError(f"turbulence method {method!r}: use {' or '.join(TURBULENCE_METHODS)}")
    if table is None or table.Qg is None:
        raise ValueError("the direct turbulence response needs the GAF table with its gust column")
    q = 0.5 * rho * V * V
    b = float(table.bref)
    tau = b / V
    kmax = float(table.k.max())
    M, Kc = system.M, system.K * (1.0 + 1j * g)
    names = list(system.names[:ns])
    pos = {}
    for j, s in enumerate(names):
        pos[f"eta:{s}"] = ("eta", j)
        pos[f"etad:{s}"] = ("etad", j)
        pos[f"etadd:{s}"] = ("etadd", j)
    for gi, grp in enumerate(system.groups):
        for r, lab in enumerate(grp.labels):
            pos[lab] = ("grp", gi, r)
    miss = [o for o in outputs if o not in pos]
    if miss:
        raise ValueError(f"direct turbulence response: unknown outputs {miss[:4]}")
    used = sorted({pos[o][1] for o in outputs if pos[o][0] == "grp"})
    from .aero.gaf import GAFTable
    load_tab = {}
    for gi in used:
        tb = getattr(system.groups[gi], "tab", None)
        if tb is not None:
            load_tab[gi] = GAFTable(np.asarray(tb[0], float), np.asarray(tb[1]),
                                    None if tb[2] is None else np.asarray(tb[2]), table.mach, b, [])
    res = np.zeros((om.size, len(outputs)), complex)
    for i, w in enumerate(om):
        k = min(w * b / V, kmax)
        Q, Qg = gaf_at(table, k, interp)
        Z = -w * w * M + 1j * w * C0 + Kc - q * Q[:ns, :ns]
        eta = np.linalg.solve(Z, q * Qg[:ns] / V)
        vals = {"eta": eta, "etad": 1j * w * eta, "etadd": -w * w * eta}
        p = 1j * w * tau
        xi = np.zeros(nm, complex)
        xi[:ns] = eta
        gy = {}
        for gi in used:
            grp = system.groups[gi]
            y = np.zeros(len(grp.labels), complex)
            if gi in load_tab:
                Rk, Rgk = gaf_at(load_tab[gi], min(k, float(load_tab[gi].k.max())), interp)
                y = y + q * (Rk @ xi[:Rk.shape[1]])
                if Rgk is not None:
                    y = y + q * Rgk / V
            elif grp.R is not None:
                y = y + q * (_rational(grp.R, p, system.beta) @ xi)
            if gi not in load_tab and grp.Rg is not None:
                y = y + q * _rational_gust(grp.Rg, p, system.beta_gust) / V
            if grp.inertia is not None:
                y = y + grp.inertia @ (-w * w * eta)
            if grp.stiffness is not None:
                gfac = (1.0 + 1j * g) if getattr(grp, "elastic", True) else 1.0   # node displacements: no i g
                y = y + gfac * (grp.stiffness @ eta)       # elastic force of K (1 + i g): reactions, mdm loads
            gy[gi] = y
        for c, o in enumerate(outputs):
            t = pos[o]
            res[i, c] = vals[t[0]][t[1]] if t[0] != "grp" else gy[t[1]][t[2]]
    Hout[act] = res
    return Hout


def turbulence_response(system, V: float, rho: float, L: float, table=None, lines: dict | None = None):
    """``(omega, H, labels)`` of all outputs of ``system`` for the turbulence loads and stresses.

    ``lines``: how the run computed its own statistics (``omega``, ``active``, ``method``, ``g``, ``interp``, ``C``:
    arguments of :func:`turbulence_frf`), so that every file of a run has the same response.  None: the state space on
    the lines of :func:`turbulence_from_ss`."""
    ss = system.state_space(V, rho)
    labels = list(ss.outputs)
    if lines is None:
        omega = turbulence_lines(2.5 * np.max(np.abs(ss.eig().imag)), V, L)
        H = ss.freq_response(omega, inputs=["wg", "wg_dot"])
        return omega, H[:, :, 0] + 1j * omega[:, None] * H[:, :, 1], labels
    kw = {k: x for k, x in lines.items() if k != "omega"}
    return lines["omega"], turbulence_frf(system, V, rho, lines["omega"], labels, table=table, **kw), labels


# ----------------------------------------------------------------------
# matched filter: the gust that gives the largest response of one output
# ----------------------------------------------------------------------
def matched_filter(omega, Hw, Phi, iz: int, sigma: float = 1.0, n: int | None = None) -> dict:
    """Worst-case gust and time-correlated responses of output ``iz`` (matched filter theory).

    Among all gust histories that the turbulence filter makes of an excitation of unit energy, the matched one
    maximises output ``z`` (Pototzky, Zeiler, Perry; ZAERO MFTGUST).  With the transfer functions ``Hw`` (nw, nout)
    per unit gust velocity on the evenly spaced lines ``omega`` and the one-sided gust PSD ``Phi`` of unit variance::

        w(t)   = sigma / A_z  int_0^inf Phi Re[ conj(H_z) exp(i omega (t - t0)) ] d omega
        y_j(t) = sigma / A_z  int_0^inf Phi Re[ H_j conj(H_z) exp(i omega (t - t0)) ] d omega

    so ``y_z(t0) = sigma A_z`` (``A_z = A_bar``: the design load of the continuous turbulence criterion) is the largest
    value, and ``y_j(t0) = rho_jz sigma A_j`` are the loads that act with it.  ``t0`` is the middle of the record, whose
    length is the period of the line spacing."""
    omega = np.asarray(omega, float)
    dw = float(omega[1] - omega[0])
    if not np.allclose(np.diff(omega), dw, rtol=1e-6):
        raise ValueError("matched filter: evenly spaced frequency lines are needed")
    Hz = Hw[:, iz]
    wt = np.full(omega.size, dw)                                   # trapezoid weights, as spectral_moments
    wt[[0, -1]] *= 0.5
    A = float(np.sqrt(np.sum(np.abs(Hz) ** 2 * Phi * wt)))
    if not A > 0:
        raise ValueError("matched filter: the output does not respond to the gust")
    n = n or int(2 ** np.ceil(np.log2(8 * omega.size)))
    T = 2 * np.pi / dw
    t = np.arange(n) * T / n
    S = Phi[:, None] * wt[:, None] * np.conj(Hz)[:, None] * np.column_stack([np.ones(omega.size), Hw])
    S = S * np.exp(-1j * (omega - omega[0]) * 0.5 * T)[:, None]      # t0 = T / 2
    pad = np.zeros((n, S.shape[1]), complex)
    pad[:omega.size] = S
    y = np.real(np.fft.ifft(pad, axis=0) * n * np.exp(1j * omega[0] * (t - 0.5 * T))[:, None]) * sigma / A
    return {"t": t, "t0": 0.5 * T, "wg": y[:, 0], "y": y[:, 1:], "Abar": A, "peak": sigma * A}


# ----------------------------------------------------------------------
# discrete gust in the frequency domain, on the tabulated GAFs
# ----------------------------------------------------------------------
GUST_METHODS = ("rfa", "direct")


class DirectGust:
    """Discrete gust responses from the tabulated GAFs by the discrete Fourier transform (Nastran SOL 146 style): no
    rational approximation of the generalized forces.

    Stands in for the state space in :func:`discrete_gust`, :func:`gust_envelope` and :func:`refine_gust_envelope`; the
    state space ``ss`` only sizes the time step, the window and the period.  The transfer functions
    (:func:`turbulence_frf`, ``method direct``) are computed once on lines ``2 pi / T``; the period ``T`` is long enough
    for the slowest decaying root to fall to ``1e-4`` before the record repeats.  Rigid-body displacements and rates
    (unbounded at 0 Hz) are integrated from their accelerations.  Needs a stable aircraft at this speed."""

    DECAY = 1e-4
    T_MAX = 240.0

    def __init__(self, system, ss, V: float, rho: float, table, gradients, *, g: float = 0.0, interp: str = "cubic",
                 C=None, shape=None):
        self.system, self.ss, self.V, self.rho, self.table = system, ss, float(V), float(rho), table
        self.outputs, self.inputs, self.n = list(ss.outputs), list(ss.inputs), ss.n
        self.A, self.states = getattr(ss, "A", None), getattr(ss, "states", None)
        self.opt = {"g": g, "interp": interp, "C": C}
        self.shape = shape
        lam = ss.eig()
        self.hold = shape is not None and shape.shape in ("sharp", "ramp")     # gusts that do not return to zero
        tp = post_gust_time(ss)[0]
        L = [2 * H if shape is None else shape.length(V, H) for H in gradients]
        self.window = max(L) / V + tp
        # a rigid-body root near zero that hardly grows within the window acts as an integrator (see history)
        unst = lam[(lam.real > 1e-6 * np.maximum(np.abs(lam), 1.0))
                   & ((np.abs(lam.imag) > 1e-3) | (lam.real * self.window > 0.1))]
        if unst.size:
            raise ValueError(f"gust_method direct: the aircraft is unstable at V = {V:g} m/s (root {unst[0]:.4g} 1/s), so "
                             "the Fourier transform of its response does not exist")
        osc = lam[np.abs(lam.imag) > 1e-3]
        sig = float(np.min(-osc.real)) if osc.size else np.inf
        need = np.log(1.0 / self.DECAY) / sig if sig > 0 else np.inf
        self.T = min((2.0 if self.hold else 1.0) * self.window + need, self.T_MAX)
        self.note = "" if need <= self.T_MAX else (
            f"the slowest root decays by exp(-{sig * self.T_MAX:.3g}) only within the period of {self.T_MAX:g} s")
        wmax = max(float(np.max(np.abs(lam.imag))) if lam.size else 1.0, 1e-3)
        lmin = min([x for x in L if x > 0] or [np.inf])
        self.dt = min(lmin / V / 50.0, 2 * np.pi / wmax / 20.0)
        top = np.pi / self.dt if self.hold else min(np.pi / self.dt, max(2.0 * wmax, 20 * 2 * np.pi * V / lmin))
        dw = 2 * np.pi / self.T
        self.om = dw * np.arange(int(np.ceil(top / dw)) + 1)
        self.H = self._frf()

    def _frf(self):
        sy = self.system
        names = list(sy.names[:sy.ns])
        K = np.atleast_2d(np.asarray(sy.K, float))
        self.rigid = [m for j, m in enumerate(names) if abs(K[j, j]) < 1e-9 * max(abs(np.diag(K)).max(), 1e-30)]
        om = self.om.copy()
        om[0] = 1e-3 * om[1]                                # limit of the 0 Hz line
        H = turbulence_frf(sy, self.V, self.rho, om, self.outputs, method="direct", table=self.table, **self.opt)
        H[0] = H[0].real
        return H

    def eig(self):
        return self.ss.eig()

    def of(self, system):
        """The same solution (period, lines, interpolation, damping) for ``system``: this aircraft with other output
        groups (net loads, box pressures)."""
        d = copy.copy(self)
        d.system, d.ss = system, system.state_space(self.V, self.rho)
        d.outputs, d.inputs, d.n = list(d.ss.outputs), list(d.ss.inputs), d.ss.n
        d.H = d._frf()
        return d

    def index(self, labels):
        return [self.outputs.index(x) for x in labels]

    def history(self, H: float, Uds: float, t_end: float | None = None, dt: float | None = None):
        """``(t, wg, y)`` of one gust of gradient ``H``."""
        dt = dt or self.dt
        n = int(np.ceil(self.T / dt))
        n += n % 2
        t = np.arange(n) * self.T / n
        if self.shape is None:
            wg = one_minus_cosine(t, self.V, H, Uds)[0]
        else:
            wg, _, jump = self.shape(t, self.V, H, Uds)
            if jump:
                wg[0] *= 0.5                               # mean value at the step
            if self.hold:                                  # back to zero smoothly after the window
                s = np.clip((t - self.window) / (0.8 * self.window), 0.0, 1.0)
                wg = wg * 0.5 * (1 + np.cos(np.pi * s))
        W = np.fft.rfft(wg)
        m = min(W.size, self.om.size)
        end = t_end or ((2 * H if self.shape is None else self.shape.length(self.V, H)) / self.V
                        + post_gust_time(self.ss)[0])
        k = t <= min(end, self.window) + 1e-12
        t, wg = t[k], wg[k]
        y = np.empty((t.size, len(self.outputs)))
        for a in range(0, y.shape[1], 32):                 # in blocks: the period is much longer than the record kept
            y[:, a:a + 32] = np.fft.irfft(self.H[:m, a:a + 32] * W[:m, None], n, axis=0)[k]
        from scipy.integrate import cumulative_trapezoid as cum
        for r in self.rigid:                               # plunge, pitch ...: integrate the acceleration from rest
            a = f"etadd:{r}"
            if a in self.outputs:
                vel = cum(y[:, self.outputs.index(a)], t, initial=0.0)
                for lab, x in ((f"etad:{r}", vel), (f"eta:{r}", cum(vel, t, initial=0.0))):
                    if lab in self.outputs:
                        y[:, self.outputs.index(lab)] = x
        return t, wg, y
