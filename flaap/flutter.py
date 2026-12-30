"""Flutter solutions and flutter / divergence identification.

Replaces the Fortran modules ``flutteranalysis`` (``flutter_k_method``,
``flutter_kmethod``, ``flutter_V_g_method``, ``vg_method_old``),
``PKflutter`` (``flutter_P-K_method``) and ``saveV_g``.

Methods
-------
``k_method``   classical V-g method (artificial structural damping g)::

        [K (1 + i g) - w^2 (M + rho b^2 Q(k) / (2 k^2))] eta = 0

``pk_method``  British / Nastran PK method (iterated on k per branch)::

        [M p^2 + (C - rho b V Q_I / (2k)) p + (K - q Q_R)] eta = 0,
        p = w (gamma + i),   g = 2 gamma

``g_method``   damping perturbation method (Chen 2000, the ZAERO flutter solution): the GAF is expanded to
               first order in the growth rate about the imaginary axis, ``Q(gam + ik) ~ Q(ik) + gam Q'(ik)``,
               and the roots are the reduced frequencies where ``gam`` is real::

        [gam^2 A + gam B + D] eta = 0,   s = (V/b) (gam + i k),   g = 2 gam / k
        A = (V/b)^2 M,   B = 2ik (V/b)^2 M + (V/b) C - q Q'(ik),   Q' = dQ/d(ik) = -i dQ/dk
        D = -k^2 (V/b)^2 M + ik (V/b) C + K - q Q(ik)

``p_method``   exact eigenvalues of the time-domain state-space model
               built on a Roger RFA (see :mod:`flaap.timedomain`).

Sign convention: ``g > 0`` is unstable.  Each result carries tracked
branches (``V``, ``freq``, ``g``, ``k`` arrays of shape (npts, nbranch))
and the automatically identified critical points (flutter onset, hump
modes, static divergence).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .aero.gaf import GAFTable
from .linalg import mac


@dataclass
class FlutterPoint:
    kind: str            # 'flutter' | 'divergence' | 'hump-recovery' | 'unstable-at-start' | 'weak-crossing'
    branch: int
    velocity: float
    freq_hz: float
    k: float
    density: float
    g_slope: float = 0.0
    source: str = ""     # '' (crossing of a branch) | 'static' (det(K - q Re Q(0)) = 0, see ``static_divergence``)

    @property
    def omega(self) -> float:
        return 2 * np.pi * self.freq_hz

    def __str__(self):
        return (f"{self.kind:>11s}  mode {self.branch + 1:2d}  V = {self.velocity:9.3f} m/s  "
                f"f = {self.freq_hz:8.3f} Hz ({self.omega:8.3f} rad/s)  k = {self.k:7.4f}")


@dataclass
class FlutterResult:
    method: str
    V: np.ndarray            # (npts, nb)
    freq: np.ndarray         # (npts, nb) [Hz]
    g: np.ndarray            # (npts, nb)
    k: np.ndarray            # (npts, nb)
    density: float
    bref: float
    names: list[str] = field(default_factory=list)
    vectors: np.ndarray | None = None   # (npts, nm, nb) complex
    points: list[FlutterPoint] = field(default_factory=list)
    g_struct: float = 0.0
    k_valid: float = np.inf          # max reduced frequency covered by the GAF table
    converged: np.ndarray | None = None  # PK fixed-point convergence, (npts, nb)
    iterations: np.ndarray | None = None
    diagnostics: list[str] = field(default_factory=list)
    weak_g: float | None = None      # |g - g_struct| bound of a weak-crossing branch (set by ``identify``)
    # g method: per speed, the roots s = sigma + i omega [1/s] that are not on a structural branch
    # (aerodynamic lag / aperiodic roots), list of npts complex arrays
    extra_roots: list | None = None
    # PK: growth rate Re(p) [1/s] of every tracked root (npts, nb); interpolates the crossing between two real
    # roots, whose g is only the sign placeholder +-1
    sigma: np.ndarray | None = None
    # static divergence of the constant-density sweep (``static_divergence``): {'q', 'vector', 'density'}
    static_div: dict | None = None
    # upward crossings / unstable starts that ``identify`` dropped because their k lies beyond the GAF table:
    # [(branch, V, k), ...] (drives the k-extrapolation warning of ``tracking_warnings``)
    suppressed: list | None = None
    # the same kind of instability, but the branch is stable where it enters the table: [(branch, V, k, V_in)]
    # (a notice: unstable on extrapolated GAFs only)
    extrap_only: list | None = None
    # the branches of ``suppressed`` that are clearly unstable (g - g_struct > ENTRY_G) at their first sample inside
    # the table: one dict per branch (see ``identify``); :func:`unstable_entries` keeps those that can hide an
    # instability below the critical point
    unstable_entry: list | None = None
    # p method: crossings that the PK equation with the tabulated GAFs does not have, [(branch, V, reason)]
    # (``identify`` labels them ``rfa-artefact``: kept in the output, never critical)
    artefacts: list | None = None

    @property
    def nbranch(self) -> int:
        return self.V.shape[1]

    def critical(self) -> FlutterPoint | None:
        """Lowest-speed instability.  An ``unstable-at-start`` point (a branch already unstable at the
        lowest analysed speed) is returned at that speed: the true onset lies below it.  Upward ``weak-crossing``
        points (branches whose |g - g_struct| stays below ``weak_g`` over the sweep: neutral roots whose g only
        flickers through 0, e.g. the many undamped modes of a piston-theory panel in validation 113) are critical
        only when there is no flutter / divergence / unstable-at-start point at all; they stay in ``points``."""
        hard = [p for p in self.points if p.kind in ("flutter", "divergence", "unstable-at-start")]
        fl = hard or [p for p in self.points if p.kind == "weak-crossing" and p.g_slope >= 0]
        return min(fl, key=lambda p: p.velocity) if fl else None

    def summary(self) -> str:
        rng = getattr(self, "density_range", None)     # set by the sweep-path routes (density varies by point)
        lines = [f"Flutter analysis ({self.method}), " + (f"rho = {rng[0]:.5g} .. {rng[1]:.5g} kg/m^3 along the "
                                                          f"path" if rng else f"rho = {self.density:.5g} kg/m^3")]
        if not self.points:
            if self.converged is not None and not np.all(self.converged):
                lines.append("  inconclusive: unconverged PK roots; no valid flutter / divergence crossing found")
            else:
                lines.append("  no flutter / divergence found in the analysed range")
        for p in sorted(self.points, key=lambda p: p.velocity):
            lines.append("  " + str(p))
        c = self.critical()
        if c is not None and c.kind == "unstable-at-start":
            lines.append(f"  => mode {c.branch + 1} is already unstable at the lowest analysed speed "
                         f"V = {c.velocity:.3f} m/s (f = {c.freq_hz:.3f} Hz): the flutter / divergence onset "
                         f"is below the analysed range, extend the velocities downward")
        elif c is not None:
            lines.append(f"  => critical: {c.kind} at V = {c.velocity:.3f} m/s, "
                         f"f = {c.freq_hz:.3f} Hz")
        elif any(p.kind == "weak-crossing" for p in self.points):
            lines.append("  => weak recovery crossings only; no instability onset bracketed")
        for e in unstable_entries(self):
            lines.append("  => unstable where it enters the GAF table: " + unstable_entry_note(self, e))
        weak = sorted({p.branch for p in self.points if p.kind == "weak-crossing"})
        if weak:
            lines.append(f"  note: weak-crossing branch(es) {', '.join(str(b + 1) for b in weak)}: |g - g_struct| "
                         f"stays below {self.weak_g:.3g} over the valid sweep. Small positive growth is still "
                         "an instability of this model; an upward crossing is critical only when no flutter / "
                         "divergence point exists. "
                         "Check measured damping and numerical/model convergence before accepting or dismissing "
                         "them (weak_crossing_g controls the label only; 0 disables the label)")
        for w in tracking_warnings(self):
            lines.append("  warning: " + w)
        for w, d in zip(tracking_notices(self), tracking_notice_details(self) or [""] * 9):
            lines.append("  notice: " + w)
            if d:
                lines.append("    " + d)
        return "\n".join(lines)

    # ----------------------------------------------------------- legacy IO
    def write_legacy(self, directory: str = ".", nmodes: int | None = None):
        """Write ``Vg_save.dat``, ``Vf_save.dat`` and ``pk_results_mode*.dat``
        in the format of the Fortran program (list-directed output)."""
        import os
        nb = self.nbranch if nmodes is None else min(nmodes, self.nbranch)
        with open(os.path.join(directory, "Vg_save.dat"), "w") as f:
            f.write(" For each mode, velocity, damping\n")
            for i in range(nb):
                f.write(f" Mode number : {i + 1:12d}\n")
                for v, g in zip(self.V[:, i], self.g[:, i]):
                    f.write(f"  {v:22.15f}  {g:22.15E}\n")
        with open(os.path.join(directory, "Vf_save.dat"), "w") as f:
            f.write(" For each mode, velocity, frequency\n")
            for i in range(nb):
                f.write(f" Mode number : {i + 1:12d}\n")
                for v, fr in zip(self.V[:, i], self.freq[:, i]):
                    f.write(f"  {v:22.15f}  {fr:22.15E}\n")
        if self.method.startswith("pk") or self.method.startswith("p-"):
            for i in range(nb):
                with open(os.path.join(directory, f"pk_results_mode{i + 1}.dat"), "w") as f:
                    for v, g, fr in zip(self.V[:, i], self.g[:, i], self.freq[:, i]):
                        f.write(f"  {v:20.14f}  {g:22.15E}  {fr:20.12f}\n")   # Hz, as the Fortran program

    def plot(self, ax=None, vunit=1.0, title=None, show_points=True):
        import matplotlib.pyplot as plt
        if ax is None:
            fig, ax = plt.subplots(2, 1, sharex=True, figsize=(7, 7))
        for i in range(self.nbranch):
            lab = self.names[i] if i < len(self.names) else f"mode {i + 1}"
            # real (aperiodic) roots carry f = 0 and a sign placeholder g = +-1 (used by ``identify``); g is
            # undefined there, so the V-g line is broken instead of drawn through the placeholder
            gi = np.where(np.asarray(self.freq[:, i]) > 0, self.g[:, i], np.nan)
            ax[0].plot(self.V[:, i] / vunit, gi, lw=1.3, label=lab)
            ax[1].plot(self.V[:, i] / vunit, self.freq[:, i], lw=1.3)
        ax[0].axhline(self.g_struct, color="k", lw=0.8, ls="--")
        if show_points:
            mk = {"flutter": "ro", "unstable-at-start": "ro", "weak-crossing": "x"}
            for p in self.points:
                m = mk.get(p.kind, "ks")
                kw = {"color": "0.55"} if p.kind in ("weak-crossing", "rfa-artefact") else {}
                m = "x" if p.kind == "rfa-artefact" else m
                ax[0].plot(p.velocity / vunit, self.g_struct, m, **kw)
                ax[1].plot(p.velocity / vunit, p.freq_hz, m, **kw)
        ax[0].set_ylabel("damping g")
        ax[1].set_ylabel("frequency [Hz]")
        ax[1].set_xlabel("velocity" + (" [m/s]" if vunit == 1.0 else ""))
        ax[0].legend(fontsize=7, ncol=2)
        ax[0].grid(alpha=0.3)
        ax[1].grid(alpha=0.3)
        ax[0].set_title(title or f"{self.method}  (rho={self.density:.4g})")
        return ax


# ----------------------------------------------------------------------
# identification
# ----------------------------------------------------------------------
def _freq_jump(f0: float, f1: float, rel: float = 0.3) -> bool:
    """A step where the branch frequency changes by more than ``rel`` is a tracking jump (the branch
    switched to another root), not a continuous change of the same root."""
    lo, hi = min(abs(f0), abs(f1)), max(abs(f0), abs(f1))
    return hi > 0 and (hi - lo) > rel * hi


def _finite_max(values, default=0.0):
    values = np.asarray(values)
    return float(np.max(values[np.isfinite(values)], initial=default))


def _require_finite(table):
    """Flutter solutions refuse a GAF table with NaN / inf entries (they would give silent garbage roots)."""
    Q = np.asarray(table.Q)
    if np.all(np.isfinite(Q)) and np.all(np.isfinite(np.asarray(table.k, float))):
        return
    bad = [float(k) for k, q in zip(table.k, Q) if not np.all(np.isfinite(q))]
    raise ValueError(f"flutter: the GAF table has non-finite entries at k = {bad or 'list'} (check the aerodynamic "
                     "mesh or the GAF file)")


def tracking_warnings(res: FlutterResult, jump: float = 0.2, same: float = 0.002) -> list[str]:
    """Branch-tracking problems worth telling the user: frequency jumps between consecutive speeds and
    two branches sitting on the same root (one physical root reported twice, its partner lost)."""
    if res.method.startswith("k-"):
        return list(res.diagnostics)
    out = list(res.diagnostics)
    if res.converged is not None and not np.all(res.converged):
        vb = res.V[~res.converged]
        at = f"{vb.min():.4g}" if np.ptp(vb) == 0 else f"{vb.min():.4g} to {vb.max():.4g}"
        out.append(f"{np.count_nonzero(~res.converged)} PK roots did not converge (V = {at} m/s); excluded from crossing "
                   "identification. Refine the speed / k grid or increase maxit; stability is inconclusive there")
    order = np.argsort(res.V[:, 0]) if res.V.size else []
    V, f, g = res.V[order], res.freq[order], res.g[order]
    fmax = max(_finite_max(f), 1e-12)
    for b in range(res.nbranch):
        # a branch that turns into a real (aperiodic) root, f -> 0, has not switched roots: its frequency
        # collapses continuously (PK reports the real root with f ~ 0 and the sign placeholder g = +-1)
        jumps = [V[i + 1, b] for i in range(len(V) - 1)
                 if f[i, b] > 1e-3 * fmax and f[i + 1, b] > 1e-3 * fmax and _freq_jump(f[i, b], f[i + 1, b], jump)]
        if jumps:
            out.append(f"mode {b + 1}: frequency jumps (branch switched roots) near V = "
                       + ", ".join(f"{v:.4g}" for v in jumps[:4]) + (" ..." if len(jumps) > 4 else "")
                       + " m/s; refine the velocity step")
        if res.converged is not None and len(V) > 2:
            # a g sign change across non-converged samples is not identified (no crossing is invented
            # through an unresolved interval): say where one may hide
            okb = res.converged[order, b] & np.isfinite(g[:, b])
            idx = np.flatnonzero(okb)
            hid = [(V[i, b], V[j, b]) for i, j in zip(idx[:-1], idx[1:])
                   if j > i + 1 and (g[i, b] - res.g_struct) * (g[j, b] - res.g_struct) < 0]
            if hid:
                out.append(f"mode {b + 1}: g changes sign across non-converged PK roots between V = "
                           + ", ".join(f"{a:.4g}-{c:.4g}" for a, c in hid[:3])
                           + " m/s; a crossing there is not reported. Refine the speed step or raise maxit")
    for a in range(res.nbranch):
        for b in range(a + 1, res.nbranch):
            candidates = [i for i in range(len(V))
                   if f[i, a] > 1e-3 * fmax and abs(f[i, a] - f[i, b]) < same * f[i, a]
                   and abs(g[i, a] - g[i, b]) < max(same * abs(g[i, a]), 5e-3)]
            hit = []
            for i in candidates:
                if res.vectors is not None:
                    va = res.vectors[order[i], :, a:a + 1]
                    vb = res.vectors[order[i], :, b:b + 1]
                    if mac(va, vb)[0, 0] < 0.95:
                        continue  # close frequencies with distinct shapes are not duplicate tracking
                hit.append(V[i, a])
            if hit:
                out.append(f"modes {a + 1} and {b + 1} may track the same root at V = {min(hit):.4g}"
                           + (f"-{max(hit):.4g}" if len(hit) > 1 else "") + " m/s; inspect the mode shapes "
                           "and refine the sweep to distinguish coalescence from duplicate tracking")
    # reduced frequencies far beyond the GAF table: the roots run on extrapolated aerodynamics.  With a
    # sensible kmax this almost always means a unit error (structure / bref in mm read as metres).
    # Test the k the lowest structural mode needs at the highest speed (the most lenient value): roots that
    # collapse to f ~ 0 on extrapolated aerodynamics make the tracked k themselves a poor indicator.
    kk = res.k[np.isfinite(res.k)]
    f0 = f[0][np.isfinite(f[0]) & (f[0] > 0)] if len(V) else np.zeros(0)
    vmax = float(np.nanmax(V)) if V.size else 0.0
    k_need = 2.0 * np.pi * float(f0.min()) * res.bref / vmax if f0.size and vmax > 0 else 0.0
    if np.isfinite(res.k_valid) and kk.size and k_need > 2.0 * res.k_valid:
        out.append(f"the lowest mode ({f0.min():.4g} Hz) needs k = omega b / V = {k_need:.4g} even at the highest "
                   f"speed V = {vmax:.4g}, but the GAF table stops at k = {res.k_valid:.4g}: the roots run on "
                   f"extrapolated GAFs and the result is meaningless. "
                   f"Check the units (b = {res.bref:.4g}; a length in mm read as metres gives a b 1000 times too "
                   f"large: set length_scale 0.001 and mass_scale 1000) or raise kmax")
    elif np.isfinite(res.k_valid) and kk.size:
        # milder case: only the low-speed end of some branches runs beyond the table (k = omega b / V grows as
        # V drops).  A warning only when it matters for the answer (rule in ``_k_extrap_messages``).
        out += _k_extrap_messages(res)[0]
    # Small positive growth requires a sensitivity check; it is not proof of numerical noise or stability.
    for p in res.points:
        if p.kind != "flutter":
            continue
        gb = res.g[:, p.branch] - res.g_struct
        ok = np.isfinite(gb) & (np.asarray(res.freq[:, p.branch]) > 0) & ~(res.k[:, p.branch] > res.k_valid * 1.001)
        gb = gb[ok]
        if gb.size and gb.max() < WEAK_CROSSING_G:
            out.append(f"mode {p.branch + 1} at V = {p.velocity:.4g} m/s is a weak crossing: maximum "
                       f"g - g_struct is only {gb.max():.3g} up to V = {np.nanmax(res.V):.4g} m/s. Recompute with "
                       "measured structural damping; a damping threshold estimated from this curve does not "
                       "guarantee suppression of the coupled modes. Check "
                       "the measured structural damping, aerodynamic discretization and mode count before treating "
                       "it as a physical flutter limit; a small positive g alone does not identify the mechanism")
    out += _scale_hints(res, f0)
    return out


K_EXTRAP_MARGIN = 0.10   # speed band below the critical speed in which an extrapolated critical branch is a warning


def _k_extrap_messages(res: FlutterResult) -> tuple[list[str], list[str], list[str]]:
    """``(warnings, notices, notice_details)`` about roots whose k lies beyond the GAF table (k > kmax,
    extrapolated GAFs); a notice is one sentence, its ``notice_details`` entry (same index) the explanation and rule.

    Rule: a WARNING only when the extrapolation can change the answer -
      (a) ``identify`` dropped an upward crossing (or an unstable start) because its k lies beyond the table and the
          branch is still unstable where it enters the table (``suppressed``; when it is stable there the
          instability exists on extrapolated GAFs only, ``extrap_only``, and is named in the notice), or
      (b) the critical branch has k > kmax at a speed within ``K_EXTRAP_MARGIN`` (10 %) below the critical speed or
          at the last sample before it, or
      (c) no instability was found and some branch is still beyond the table at the highest analysed speed, or
      (d) a branch's last oscillatory root (finite g, freq > 0; the roots after it are non-converged or aperiodic,
          i.e. none at the higher speeds) is still beyond the table: the branch is lost on extrapolated GAFs just
          where it would enter the table, so any instability there is not seen.
    Otherwise one NOTICE naming each such branch and the speed above which it is inside the table (low speeds
    always give large k = omega b / V, so a sweep that starts low has such roots by construction)."""
    if not np.isfinite(res.k_valid) or res.V.size == 0:
        return [], [], []
    lim = res.k_valid * 1.001
    ext = np.isfinite(res.k) & (res.k > lim) & (res.freq > 0)
    supp = list(res.suppressed or [])
    if not ext.any() and not supp:
        return [], [], []
    nm = lambda b: res.names[b] if b < len(res.names) else f"mode {b + 1}"          # noqa: E731
    warn = []
    if supp:
        warn.append("crossing(s) dropped because they lie on extrapolated GAFs (k > kmax = "
                    f"{res.k_valid:.4g}): " + ", ".join(f"{nm(b)} at V = {v:.4g} m/s (k = {k:.3g})"
                                                         for b, v, k in supp[:4])
                    + (" ..." if len(supp) > 4 else "") + ". An instability may hide there: raise kmax "
                    "(or start the sweep where k <= kmax) and rerun")
    c = res.critical()
    if c is not None and c.kind != "unstable-at-start":
        Vb, kb = res.V[:, c.branch], res.k[:, c.branch]
        below = np.isfinite(Vb) & (Vb < c.velocity)
        lo = (1.0 - K_EXTRAP_MARGIN) * c.velocity
        if below.any():
            lo = min(lo, float(np.max(Vb[below])))
        band = np.isfinite(Vb) & (Vb >= lo) & (Vb <= c.velocity) & ext[:, c.branch]
        if band.any():
            warn.append(f"the critical branch {nm(c.branch)} runs on extrapolated GAFs (k up to "
                        f"{float(np.max(kb[band])):.3g} > kmax = {res.k_valid:.4g}) within "
                        f"{100 * K_EXTRAP_MARGIN:.0f} % below its {c.kind} speed {c.velocity:.4g} m/s: the crossing "
                        "rests on extrapolated aerodynamics. Raise kmax")
    elif c is None:
        i = int(np.nanargmax(res.V[:, 0])) if np.isfinite(res.V[:, 0]).any() else -1
        hi = [b for b in range(res.nbranch) if i >= 0 and ext[i, b]]
        if hi:
            warn.append("no instability found, but " + ", ".join(nm(b) for b in hi) + " are still beyond the GAF "
                        f"table (k > kmax = {res.k_valid:.4g}) at the highest speed: their stability there rests "
                        "on extrapolated GAFs. Raise kmax")
    # (d) a branch whose last oscillatory root is still beyond the table and which has none at the higher speeds
    # (non-converged or aperiodic roots): it is lost on extrapolated GAFs just where it would enter the table
    lost = []
    if res.g is not None and res.g.shape[0] == res.V.shape[0]:
        for b in range(res.nbranch):
            okb = np.isfinite(res.g[:, b]) & np.isfinite(res.V[:, b]) & (res.freq[:, b] > 0)   # oscillatory roots
            if okb.any():
                il = int(np.max(np.nonzero(okb)[0]))
                if il < res.V.shape[0] - 1 and ext[il, b]:
                    lost.append((b, float(res.V[il, b]), float(res.k[il, b])))
    if lost:
        warn.append("branch " + ", ".join(f"{nm(b)} (last oscillatory root at V = {v:.4g} m/s, k = {k:.3g} > kmax = "
                                          f"{res.k_valid:.4g})" for b, v, k in lost[:4])
                    + " is still beyond the GAF table where its oscillatory roots stop (none at the higher speeds): "
                    "any instability of it where it would enter the table is not seen. Raise kmax")
    if warn:
        return warn, [], []
    parts = []
    for b in range(res.nbranch):
        if ext[:, b].any():
            parts.append(f"{nm(b)} above {float(np.nanmax(res.V[ext[:, b], b])):.4g} m/s")
    xo = list(res.extrap_only or [])
    xtxt = ("; " + ", ".join(f"{nm(b)} has g > g_struct at V = {v:.4g} m/s (k = {k:.3g}) on extrapolated GAFs only and "
                             f"is stable where it enters the table (V = {vin:.4g} m/s)" for b, v, k, vin in xo[:4])
            + (" ..." if len(xo) > 4 else "")) if xo else ""
    note = (f"k beyond the GAF table (kmax = {res.k_valid:.4g}) only at low speed, where k = omega b / V is large; "
            "the result does not depend on those roots")
    detail = (f"{np.count_nonzero(ext)} roots are beyond the table; inside the table for " + ", ".join(parts) + xtxt
              + ". No instability on extrapolated GAFs continues into the table and the critical branch is inside the "
              "table near the critical speed, so the result does not depend on them (the damping drawn below those "
              "speeds is from extrapolated GAFs). Rule: this stays information unless a branch is unstable on "
              "extrapolated GAFs and still unstable where it enters the table (a dropped crossing), the critical "
              "branch is beyond kmax within 10 % below the critical speed, or (no instability) a branch is beyond "
              "kmax at the highest speed")
    return [], [note], [detail]


def tracking_notices(res: FlutterResult) -> list[str]:
    """Information that does not change the answer (see ``_k_extrap_messages``); empty when a related warning
    is given instead."""
    kk = res.k[np.isfinite(res.k)] if res.k is not None else np.zeros(0)
    if not kk.size or res.method.startswith("k-") or not res.V.size:
        return []
    i0 = int(np.nanargmin(np.where(np.isfinite(res.V[:, 0]), res.V[:, 0], np.inf)))
    f0 = res.freq[i0][np.isfinite(res.freq[i0]) & (res.freq[i0] > 0)]
    vmax = float(np.nanmax(res.V))
    if f0.size and vmax > 0 and 2.0 * np.pi * float(f0.min()) * res.bref / vmax > 2.0 * res.k_valid:
        return []       # the unit-error warning of ``tracking_warnings`` covers it
    return _k_extrap_messages(res)[1]


def tracking_notice_details(res: FlutterResult) -> list[str]:
    """One explanation per entry of :func:`tracking_notices` (same order): the part of the message that is not
    the one-sentence statement (why the result does not depend on it, and the rule)."""
    if not tracking_notices(res):
        return []
    return _k_extrap_messages(res)[2]


def _scale_hints(res: FlutterResult, f0) -> list[str]:
    """Hint only (nothing is changed): a lowest structural frequency or a critical speed far outside any flight
    or wind-tunnel structure usually means a unit slip.  The bounds are deliberately wide."""
    why = []
    # the whole spectrum over the whole sweep (a phugoid-like or rigid-body root alone does not count; at the first
    # speed of a free-free model the elastic branch may have no root yet)
    fa = np.asarray(res.freq, float) if getattr(res, "freq", None) is not None else np.zeros(0)
    fa = fa[np.isfinite(fa) & (fa > 0)]
    fmax = max(float(f0.max()) if f0.size else 0.0, float(fa.max()) if fa.size else 0.0)
    if f0.size and fmax < 0.2:
        why.append(f"all tracked modes lie below {fmax:.3g} Hz")
    elif f0.size and float(f0.min()) > 2000.0:
        why.append(f"the lowest tracked mode is {float(f0.min()):.4g} Hz")
    c = res.critical()
    if c is not None and c.kind != "unstable-at-start" and (c.velocity < 3.0 or c.velocity > 3000.0):
        why.append(f"the first {c.kind} is at V = {c.velocity:.4g} m/s")
    if not why:
        return []
    return ["implausible scale: " + " and ".join(why) + ". Possible unit slips: a mass in tonne read as kg (or the "
            "reverse) scales the frequencies by 31.6 (1/31.6); rad/s read as Hz (or the reverse) scales them by 6.28; "
            "lengths in mm read as metres (length_scale 0.001, mass_scale 1000 for mm-tonne-s decks). This is a "
            "hint only; ignore it if the model really is at this scale"]


WEAK_CROSSING_G = 0.03  # g margin below which a flutter crossing is reported as weak (typical structural g)
WEAK_BRANCH_G = 0.005    # |g - g_struct| bound of a whole branch below which its crossings are 'weak-crossing'
ENTRY_G = WEAK_BRANCH_G  # g - g_struct above which a dropped branch counts as unstable where it enters the GAF table


def identify(res: FlutterResult, g_struct: float | None = None,
             div_freq_tol: float = 1e-3, start_tol: float = 1e-4,
             weak_g: float | None = None) -> list[FlutterPoint]:
    """Find g zero crossings (flutter), hump-mode recoveries and divergence.

    A branch that is already unstable at the lowest analysed speed (PK / p methods, whose speeds are the
    input sweep) is reported as ``unstable-at-start`` at that speed, so an instability below the sweep is
    not reported as "no flutter".  A g sign change produced by a frequency jump (the tracked branch
    switching to another root) is not a recovery and is not reported.

    A branch whose |g - g_struct| stays below ``weak_g`` (default :data:`WEAK_BRANCH_G`; 0 disables) over the
    whole valid sweep is labelled ``weak-crossing`` for sensitivity review. Small growth is not necessarily
    numerical noise: upward crossings remain critical instability candidates. A downward crossing remains
    a recovery and is excluded from the critical point. The bound never proves physical stability."""
    gs = res.g_struct if g_struct is None else g_struct
    if weak_g is None:
        weak_g = res.weak_g if res.weak_g is not None else WEAK_BRANCH_G
    res.weak_g = float(weak_g)
    pts = []
    supp = []      # (branch, V, k) of upward crossings / unstable starts dropped because k > kmax (extrapolated)
    xonly = []     # (branch, V, k, V_in) the same, but the branch is stable where it enters the table at V_in
    entry = {}     # branch -> the first dropped one of them that is clearly unstable where it enters the table
    ethr = max(start_tol, ENTRY_G, weak_g)
    fmax = max(_finite_max(res.freq), 1e-12)
    sweep = not res.method.startswith("k-")
    for b in range(res.nbranch):
        V, g, f, k = res.V[:, b], res.g[:, b], res.freq[:, b], res.k[:, b]
        # K method: along the branch (falling k), not by speed.  V(k) of a branch may turn back, and sorting it by
        # speed mixes the two parts and invents crossings between them.  With s = gamma + i k and W(s) = V^2 (1 - i g)
        # analytic, d gamma / dV has the sign of -dg/dk at g = 0: a g that rises with falling k is the onset, also
        # where the speed falls.
        order = np.argsort(-k, kind="stable") if res.method == "k-method" else np.argsort(V)
        V, g, f, k = V[order], g[order], f[order], k[order]
        sig = None if res.sigma is None else np.asarray(res.sigma)[order, b]
        ok = np.isfinite(V) & np.isfinite(g) & np.isfinite(f) & np.isfinite(k)
        if res.converged is not None:
            ok &= res.converged[order, b]
        valid = ok & (f > 0) & ~(k > res.k_valid * 1.001)
        weak = bool(weak_g > 0 and np.any(valid) and np.max(np.abs(g[valid] - gs)) < weak_g)

        def _drop(i0, Vx, kx, b=b, g=g, V=V, f=f, k=k, ok=ok, valid=valid):
            # an instability on extrapolated GAFs matters only if the branch is still unstable where it enters
            # the table (or never enters it): otherwise it is unstable on extrapolated aerodynamics alone
            j = next((j for j in range(i0, len(V)) if valid[j]), None)
            # PK roots that did not converge after the last root beyond the table and before the first one inside it:
            # the root where the branch enters the table is not known (it may still be unstable there)
            last = max((i for i in range(i0, len(V) if j is None else j) if ok[i] and k[i] > res.k_valid * 1.001),
                       default=None)
            gap = [] if last is None else [i for i in range(last + 1, len(V) if j is None else j) if not ok[i]]
            unknown = bool(gap and g[last] - gs > ethr and f[last] >= div_freq_tol * fmax
                           and not (j is not None and g[j] - gs > ethr and f[j] >= div_freq_tol * fmax))
            if unknown and b not in entry:
                # clearly unstable at the last root beyond the table, unknown where it enters: flagged, never a point
                entry[b] = {"branch": b, "entry_velocity": float(V[gap[0]]), "entry_k": float("nan"),
                            "entry_freq_hz": float("nan"), "entry_g": float("nan"), "entry_converged": False,
                            "last_velocity": float(V[last]), "last_k": float(k[last]), "last_g": float(g[last]),
                            "onset_velocity_extrapolated": float(Vx), "onset_k_extrapolated": float(kx)}
            if j is None or g[j] - gs > start_tol or unknown:     # unknown: not "stable where it enters the table"
                supp.append((b, float(Vx), float(kx)))
                # clearly unstable (not a neutral root flickering around g_struct, not a slow root) at the first
                # sample inside the table: an instability on tabulated GAFs whose onset lies below that speed
                if j is not None and b not in entry and g[j] - gs > ethr and f[j] >= div_freq_tol * fmax:
                    entry[b] = {"branch": b, "entry_velocity": float(V[j]), "entry_k": float(k[j]),
                                "entry_freq_hz": float(f[j]), "entry_g": float(g[j]),
                                "onset_velocity_extrapolated": float(Vx), "onset_k_extrapolated": float(kx)}
            else:
                xonly.append((b, float(Vx), float(kx), float(V[j])))
        # Keep failed samples in place: deleting them invents a crossing through an unresolved interval.
        if sweep and len(V) and ok[0] and g[0] - gs > start_tol and k[0] <= res.k_valid * 1.001:
            # Preserve the upper-bound semantics even when growth is small: this is not an onset at Vmin.
            pts.append(FlutterPoint("unstable-at-start", b,
                                    float(V[0]), float(f[0]), float(k[0]), res.density, 0.0))
        elif sweep and len(V) and ok[0] and g[0] - gs > start_tol and f[0] > 0:
            _drop(0, V[0], k[0])                             # unstable at the start, but on extrapolated GAFs
        elif not sweep and np.isfinite(res.k_valid) and valid.any():
            # K method: the sweep starts at the largest k of the table (the lowest speed of a branch).  A branch
            # already clearly unstable there went unstable at a higher k, beyond the table: no crossing is found
            j = int(np.argmax(valid))
            if (k[j] >= res.k_valid * 0.999 and g[j] - gs > ethr and f[j] >= div_freq_tol * fmax
                    and np.isfinite(V[j])):
                entry[b] = {"branch": b, "entry_velocity": float(V[j]), "entry_k": float(k[j]),
                            "entry_freq_hz": float(f[j]), "entry_g": float(g[j]),
                            "onset_velocity_extrapolated": None, "onset_k_extrapolated": None}
        for i in range(len(V) - 1):
            if not (ok[i] and ok[i + 1]):
                continue
            g0, g1 = g[i] - gs, g[i + 1] - gs
            if g0 < 0 <= g1 or g0 > 0 >= g1:
                t = g0 / (g0 - g1) if g0 != g1 else 0.0
                if sig is not None and max(f[i], f[i + 1]) < div_freq_tol * fmax and sig[i] * sig[i + 1] < 0:
                    t = sig[i] / (sig[i] - sig[i + 1])     # two real roots: g is a +-1 placeholder, Re(p) is not
                Vc = V[i] + t * (V[i + 1] - V[i])
                fc = f[i] + t * (f[i + 1] - f[i])
                kc = k[i] + t * (k[i + 1] - k[i])
                if kc > res.k_valid * 1.001:
                    if g1 > g0:
                        _drop(i + 1, Vc, kc)
                    continue      # outside the tabulated k range (extrapolated GAFs)
                up = g1 > g0
                if up:
                    kind = "divergence" if fc < div_freq_tol * fmax else "flutter"
                    # a root that is lost (oscillation vanishes abruptly) while the branch is tracked on
                    # extrapolated GAFs (k beyond the table) is a tracking failure, not a divergence.  Only the
                    # oscillatory sample just before the collapse counts: a branch that merely starts beyond kmax
                    # at low speed (k = omega b / V large) and turns aperiodic well inside the table is genuine
                    if kind == "divergence" and _collapse_k(f, k, i, div_freq_tol * fmax) > res.k_valid * 1.001:
                        supp.append((b, float(Vc), _collapse_k(f, k, i, div_freq_tol * fmax)))   # lost root
                        continue
                else:
                    kind = "hump-recovery"
                    if max(k[i], k[i + 1]) > res.k_valid * 1.001:
                        continue      # g before the step comes from extrapolated GAFs: no recovery evidence
                    if fc < div_freq_tol * fmax and _collapse_k(f, k, i, div_freq_tol * fmax) > res.k_valid * 1.001:
                        continue      # sign flip of a lost real root on an extrapolated branch
                    if f[i] > 0 and f[i + 1] > 0 and _freq_jump(f[i], f[i + 1]):
                        continue      # the branch jumped to another (stable) root: not a recovery
                slope = (g1 - g0) / max(abs(V[i + 1] - V[i]), 1e-30)
                if weak and kind in ("flutter", "hump-recovery"):
                    kind = "weak-crossing"
                pts.append(FlutterPoint(kind, b, float(Vc), float(fc), float(kc), res.density, slope))
    pts += _static_points(res, pts)
    res.points = pts
    res.suppressed = supp
    res.extrap_only = xonly
    res.unstable_entry = sorted(entry.values(), key=lambda e: (e["entry_velocity"], e["branch"]))
    _apply_artefacts(res)
    return pts


def unstable_entries(res: FlutterResult) -> list[dict]:
    """Branches that are already unstable where they enter the GAF table (``res.unstable_entry``, set by
    :func:`identify`) and so may hide an instability below the reported answer: kept when there is no critical
    point, or when the onset of the branch on the extrapolated GAFs lies below the critical speed.  Each dict:
    ``branch`` (0-based), ``name``, ``entry_velocity`` / ``entry_k`` / ``entry_freq_hz`` / ``entry_g`` (first
    sample inside the table, g - g_struct > :data:`ENTRY_G`), ``onset_velocity_extrapolated`` /
    ``onset_k_extrapolated`` (where it went unstable on extrapolated GAFs: an estimate only; None for the K method,
    which does not solve beyond the table: there the entry speed itself must lie below the critical speed) and
    ``kmax``.  ``entry_converged`` False: the PK roots did not converge where the branch enters the table, after a
    root beyond the table that is clearly unstable (``last_velocity`` / ``last_k`` / ``last_g``); ``entry_velocity``
    is then the first of those speeds and ``entry_k`` / ``entry_freq_hz`` / ``entry_g`` are NaN (not known).
    Nothing here changes ``points`` or :meth:`FlutterResult.critical`."""
    ent = list(res.unstable_entry or [])
    if not ent:
        return []
    c = res.critical()
    out = []
    for e in ent:
        below = e["onset_velocity_extrapolated"]
        if c is not None and not (e["entry_velocity"] if below is None else below) < c.velocity:
            continue
        b = e["branch"]
        out.append({**e, "name": res.names[b] if b < len(res.names) else f"mode {b + 1}",
                    "kmax": float(res.k_valid)})
    return out


def unstable_entry_note(res: FlutterResult, e: dict) -> str:
    """One plain sentence for an entry of :func:`unstable_entries`: what is wrong and what to do."""
    c = res.critical()
    where = ("so the analysed range may not be free of flutter" if c is None else
             f"so an instability may lie below the reported {c.kind} speed {c.velocity:.4g} m/s")
    if e["onset_velocity_extrapolated"] is None:            # K method: the k sweep starts at kmax
        return (f"{e['name']} is already unstable (g = {e['entry_g']:.3g}) at the first reduced frequency of the K "
                f"method, the largest k of the GAF table (k = {e['entry_k']:.3g}, V = {e['entry_velocity']:.4g} m/s); "
                f"its onset lies at a higher k (a lower speed) that the table does not cover, {where}. "
                "Raise kmax and rerun (or check with the pk method)")
    if e.get("entry_converged") is False:                   # the PK root where it enters the table did not converge
        return (f"{e['name']} is unstable (g = {e['last_g']:.3g}) at V = {e['last_velocity']:.4g} m/s on extrapolated "
                f"GAFs (k = {e['last_k']:.3g} > kmax = {e['kmax']:.4g}; it turns unstable near "
                f"{e['onset_velocity_extrapolated']:.4g} m/s, not a result) and its PK root did not converge where it "
                f"enters the GAF table (from V = {e['entry_velocity']:.4g} m/s): whether it is still unstable on the "
                f"tabulated GAFs is not known, {where}. Raise kmax above {e['onset_k_extrapolated']:.3g} (or start the "
                "sweep at a speed where k <= kmax), refine the speed step there or raise maxit, and rerun")
    return (f"{e['name']} is already unstable (g = {e['entry_g']:.3g}) where it enters the GAF table at "
            f"V = {e['entry_velocity']:.4g} m/s (k = {e['entry_k']:.3g}, kmax = {e['kmax']:.4g}); below that speed "
            f"it needs k > kmax and runs on extrapolated GAFs (there it turns unstable near "
            f"{e['onset_velocity_extrapolated']:.4g} m/s, k = {e['onset_k_extrapolated']:.3g}, not a result), {where}. "
            f"Raise kmax above {e['onset_k_extrapolated']:.3g} (or start the sweep at a speed where k <= kmax) and rerun")


ARTEFACT_KINDS = ("flutter", "weak-crossing", "hump-recovery")


def _apply_artefacts(res: FlutterResult):
    """Relabel the crossings listed in ``res.artefacts`` (``[(branch, V, reason)]``, set by the p-method RFA check
    of the flutter route) as ``rfa-artefact``: kept in the output, never critical."""
    for p in res.points:
        if p.kind in ARTEFACT_KINDS and any(b == p.branch and abs(v - p.velocity) <= 1e-6 * max(1.0, abs(v))
                                            for b, v, *_ in (res.artefacts or [])):
            p.kind = "rfa-artefact"


def crossings(res: FlutterResult) -> list[dict]:
    """Every identified crossing sorted by speed (the ``crossings`` table of the output): ``point`` (row of
    ``res.points``), ``branch`` (0-based) and ``name`` (the structural mode the branch starts from), ``kind``,
    ``direction`` (up: g rises through g_struct, down: recovery), ``type`` (``hard``: the branch stays unstable to
    the end of the sweep, ``hump``: it recovers later in the sweep, ``aperiodic``: a real root crossing zero,
    ``static``: det(K - q Re Q(0)) = 0, ``below-range``: unstable at the first speed, ``recovery``) and the
    slope ``dg_dV`` of the crossing step [s/m]."""
    rows = []
    for i, p in enumerate(res.points):
        later = [q for q in res.points if q.branch == p.branch and q.velocity > p.velocity]
        up = p.kind == "divergence" or (p.kind in ("flutter", "weak-crossing") and not p.g_slope < 0)
        if p.kind == "unstable-at-start":
            typ, dirn = "below-range", "unstable"
        elif p.kind == "rfa-artefact":
            typ, dirn = "rfa-artefact", ("up" if not p.g_slope < 0 else "down")
        elif p.kind == "divergence":
            typ, dirn = ("static" if p.source == "static" else "aperiodic"), "up"
        elif up:
            rec = any(q.kind in ("hump-recovery", "weak-crossing") and q.g_slope < 0 for q in later)
            typ, dirn = ("hump" if rec else "hard"), "up"
        else:
            typ, dirn = "recovery", "down"
        rows.append({"velocity": float(p.velocity), "freq_hz": float(p.freq_hz), "k": float(p.k), "kind": p.kind,
                     "branch": int(p.branch),
                     "name": res.names[p.branch] if p.branch < len(res.names) else f"mode {p.branch + 1}",
                     "direction": dirn, "type": typ, "dg_dV": float(p.g_slope), "point": i})
    return sorted(rows, key=lambda r: (r["velocity"], r["branch"]))


def _collapse_k(f, k, i, ftol):
    """Reduced frequency of the last oscillatory sample at or before ``i`` (the one a real root grew out of);
    0 when the branch is aperiodic from its first sample."""
    j = i
    while j >= 0 and not (np.isfinite(f[j]) and f[j] >= ftol):
        j -= 1
    return float(k[j]) if j >= 0 and np.isfinite(k[j]) else 0.0


def steady_gaf(table: GAFTable):
    """``(Re Q(0), k_low)``: the ``k = 0`` entry of the table (``k_low = 0``), else ``Re Q`` extrapolated to
    ``k = 0`` by :meth:`GAFTable.interp` from the lowest tabulated ``k = k_low`` - the same GAFs the PK method uses
    for its aperiodic (real) roots, so the static divergence below is where such a root crosses zero.  ``(None,
    nan)`` for an empty table or a single ``k > 0`` (nothing to extrapolate from)."""
    kk = np.asarray(table.k, float)
    if kk.size == 0:
        return None, float("nan")
    i = int(np.argmin(np.abs(kk)))
    if abs(float(kk[i])) <= 1e-9:
        return np.real(np.asarray(table.Q)[i]), 0.0
    if kk.size < 2 or not hasattr(table, "interp"):
        return None, float("nan")
    return np.real(np.asarray(table.interp(0.0)[0])), float(np.min(np.abs(kk)))


def static_divergence(K, table: GAFTable, density: float):
    """Static divergence of a constant-density sweep, ``det(K - q Re Q(0)) = 0`` (lowest positive ``q``), as
    ``{'q', 'vector', 'density', 'coord', 'k_low'}`` for :attr:`FlutterResult.static_div`; ``Re Q(0)`` is the
    ``k = 0`` entry of the table or, without one, the extrapolation of :func:`steady_gaf` (``k_low`` = the lowest
    tabulated k it starts from, 0 for a tabulated k = 0).  None when ``K`` is singular (free-free: no restrained
    static problem), the table cannot give ``Q(0)`` or there is no positive real root.

    Without a k = 0 entry the divergence used to be skipped, and a PK branch that turns into a pair of real roots
    and follows the stable one then showed no divergence at all (validation 111 runs 93 - 95, 116 HA145B)."""
    import scipy.linalg as sla
    K = np.asarray(K, float)
    n = K.shape[0]
    if np.linalg.cond(K) > 1e12:
        return None
    Q0, k_low = steady_gaf(table)
    if Q0 is None:
        return None
    Q0 = Q0[:n, :n]
    try:
        lam, vec = sla.eig(K, Q0)
    except (np.linalg.LinAlgError, ValueError):
        return None
    ok = np.isfinite(lam) & (np.abs(lam.imag) <= 1e-8 * np.maximum(np.abs(lam), 1e-30)) & (lam.real > 0)
    if not ok.any():
        return None
    i = np.flatnonzero(ok)[np.argmin(lam.real[ok])]
    v = np.real(vec[:, i])
    j = int(np.argmax(np.abs(v)))
    nms = list(getattr(table, "names", None) or [])
    return {"q": float(lam[i].real), "vector": v / v[j], "density": float(density),
            "coord": nms[j] if j < len(nms) else None,   # the generalized coordinate the divergence mode is made of
            "k_low": k_low}


def _static_points(res: FlutterResult, pts) -> list:
    """A ``divergence`` point (``source = 'static'``) at ``V_D = sqrt(2 q_D / rho)`` when the static divergence
    lies inside the analysed speeds and no branch reported a divergence there: a branch that turns into a pair
    of real roots is followed on one of them only (PK), the K method stops at ``k > 0`` and the p method tracks
    the structural branches only, so the crossing of the aperiodic root itself can be missing.

    A static divergence below the first analysed speed is added as well (``crossings`` type ``static``): a branch
    that is already past divergence at the first speed sits on a pair of real roots and PK may follow the stable
    one, so the sweep alone shows no instability there (configs/flutter/ex5: V_D = 0.576 m/s, sweep from 1 m/s)."""
    sd = res.static_div
    if not sd or not np.isfinite(sd.get("q", np.nan)) or sd.get("density") != res.density:
        return []
    Vd = float(np.sqrt(2.0 * sd["q"] / res.density))
    Vf = res.V[np.isfinite(res.V)]
    if not Vf.size or not (0.0 < Vd <= Vf.max()):
        return []
    vs = np.unique(Vf)
    step = float(np.max(np.diff(vs))) if vs.size > 1 and res.method.startswith(("pk", "g-", "p-")) else 0.0
    if any(p.kind == "divergence" and abs(p.velocity - Vd) <= max(0.03 * Vd, 1.01 * step) for p in pts):
        return []
    if res.method.startswith("k-"):
        n = int(np.nanargmax(np.where(np.isfinite(res.V), res.V, -np.inf).max(axis=1)))   # lowest k row
    else:
        n = int(np.argmin(np.abs(np.nan_to_num(res.V[:, 0], nan=np.inf) - Vd)))
    if Vd < Vf.min() and sd.get("coord") in list(res.names):
        # below the sweep the branches already sit on mixed real roots: name the branch by the coordinate the
        # divergence mode is made of (the branch that starts from that structural mode)
        br = list(res.names).index(sd["coord"])
    elif res.vectors is not None:
        v = np.asarray(sd["vector"], complex)
        X = np.asarray(res.vectors[n], complex)
        num = np.abs(v.conj() @ X) ** 2
        den = np.real(v.conj() @ v) * np.real(np.sum(X.conj() * X, axis=0))
        br = int(np.argmax(np.where(den > 0, num / np.maximum(den, 1e-300), -1.0)))
    else:
        br = int(np.nanargmax(np.where(np.isfinite(res.g[n]), res.g[n], -np.inf)))
    return [FlutterPoint("divergence", br, Vd, 0.0, 0.0, res.density, float("nan"), source="static")]


# ----------------------------------------------------------------------
# K (V-g) method
# ----------------------------------------------------------------------
def k_method(M, K, table: GAFTable, density: float, kvals=None, track: bool = True,
             g_struct: float = 0.0, Kh=None) -> FlutterResult:
    """V-g method.  ``kvals`` defaults to a fine grid inside the table range
    (descending ``k`` == increasing speed).  ``Kh``: hysteretic (structural) damping, the stiffness becomes
    ``K + i Kh`` (``K (1 + i g)`` per mode); the artificial ``g`` of the method is then on top of it."""
    _require_finite(table)
    M = np.asarray(M, float)
    K = np.asarray(K, float)
    b = table.bref
    if kvals is None:
        kpos = table.k[table.k > 0]
        kvals = np.geomspace(kpos.max(), max(kpos.min(), 1e-3), 200)
    kvals = np.asarray(kvals, float)
    Kc = K if Kh is None else K + 1j * np.asarray(Kh, float)
    # Free-free models (rigid-body modes) have a singular K: then solve the inverse problem
    # K x = mu A x, mu = omega^2 / (1 + i g) = 1 / lambda (A = M + rho b^2 Q / (2 k^2) is regular) and leave the
    # rigid-body roots (mu ~ 0: no oscillation at any finite speed) out.  A regular K keeps the classical form.
    singular = np.linalg.cond(Kc) > 1e12
    Kinv = None if singular else np.linalg.inv(Kc)
    nm = M.shape[0]
    V = np.zeros((kvals.size, nm))
    F = np.zeros_like(V)
    G = np.zeros_like(V)
    Kk = np.zeros_like(V)
    vecs = np.zeros((kvals.size, nm, nm), complex)
    prev = None
    for n, k in enumerate(kvals):
        Q, _ = table.interp(k)
        if singular:
            mu, vec = np.linalg.eig(np.linalg.solve(M + density * b * b * Q / (2 * k * k), Kc))
            with np.errstate(invalid="ignore", divide="ignore"):
                lam = np.where(np.abs(mu) > 1e-9 * max(float(np.abs(mu).max()), 1e-300), 1.0 / mu, np.nan)
        else:
            A = Kinv @ (M + density * b * b * Q / (2 * k * k))
            lam, vec = np.linalg.eig(A)
        if track and prev is not None:
            Mc = mac(prev, vec)
            perm = _assign(Mc)
            lam, vec = lam[perm], vec[:, perm]
        elif prev is None:
            order = np.argsort(-lam.real)  # largest Re(lambda) -> lowest frequency (rigid-body NaN roots last)
            lam, vec = lam[order], vec[:, order]
        prev = vec
        with np.errstate(invalid="ignore", divide="ignore"):
            w = 1.0 / np.sqrt(lam.real)
        g = lam.imag / lam.real
        V[n] = w * b / k
        F[n] = w / (2 * np.pi)
        G[n] = g
        Kk[n] = k
        vecs[n] = vec
    res = FlutterResult("k-method", V, F, G, Kk, density, b, _branch_names(table.names, vecs[0], M), vecs,
                        g_struct=g_struct, k_valid=float(table.k.max()))
    if singular:
        nr = int(np.count_nonzero(np.all(~np.isfinite(V), axis=0)))
        res.diagnostics.append(f"K method: the stiffness matrix is singular (free-free model); solved as K x = mu A x "
                               f"(mu = omega^2 / (1 + i g)); {nr} rigid-body branch(es) have no V-g solution (NaN)")
    else:
        res.static_div = static_divergence(K, table, density)
    identify(res)
    return res


def _assign(Mc: np.ndarray) -> np.ndarray:
    """Column permutation maximizing MAC with previous vectors (Hungarian)."""
    from scipy.optimize import linear_sum_assignment
    r, c = linear_sum_assignment(-Mc)
    perm = np.empty_like(c)
    perm[r] = c
    return perm


def _velocity_sweep(velocities):
    velocities = np.asarray(velocities, float)
    if (velocities.ndim != 1 or not velocities.size or not np.isfinite(velocities).all()
            or np.any(velocities <= 0) or np.any(np.diff(velocities) <= 0)):
        raise ValueError("velocities must be a nonempty, finite, positive, strictly increasing sweep")
    return velocities


# ----------------------------------------------------------------------
# PK method
# ----------------------------------------------------------------------
def _pk_state(M, C, K, Q, q, rho, V, b, k):
    QR, QI = Q.real, Q.imag
    Ceff = C - (rho * V * b / (2 * k)) * QI
    Keff = K - q * QR
    nm = M.shape[0]
    Minv = np.linalg.inv(M)
    A = np.zeros((2 * nm, 2 * nm))
    A[:nm, nm:] = np.eye(nm)
    A[nm:, :nm] = -Minv @ Keff
    A[nm:, nm:] = -Minv @ Ceff
    return A


# With matching mode shapes, two branches may not claim roots closer than this (relative). Each iterates on its own k, so
# the same physical root differs slightly between branches; 2e-3 let strongly coalesced branches lock
# onto one root (the stable partner was then lost and the branch jumped later).
_TAKEN_TOL = 1e-2


def _mass_mac(vector, candidates, mass):
    """Modal correlation invariant to the units / normalization of generalized coordinates."""
    mv = mass @ vector
    mc = mass @ candidates
    den = np.real(vector.conj() @ mv) * np.real(np.sum(candidates.conj() * mc, axis=0))
    return np.abs(vector.conj() @ mc) ** 2 / np.maximum(den, 1e-300)


def _branch_names(names, vecs, M, nb=None):
    """Names of the branches that start at the wind-off vectors ``vecs`` (nm, nb): the generalized coordinate
    each one is mostly made of (mass-weighted participation ``m_ii |v_i|^2``, one coordinate per branch by
    assignment), so a branch keeps the name of the structural mode it starts from even when the coordinates
    are not modes sorted by frequency (a typical section in h / alpha, a hinge DOF, an unsorted mode list).
    For sorted modal coordinates (diagonal M, K) this is ``names[:nb]``."""
    names = list(names)
    vecs = np.asarray(vecs)
    nm, nbv = vecs.shape
    nb = nbv if nb is None else nb
    if len(names) < nm or nb > nm:
        return names[:nb]
    w = np.abs(vecs[:, :nb].T) ** 2 * np.abs(np.diag(np.asarray(M, float)))[None, :]
    w = w / np.maximum(w.sum(axis=1, keepdims=True), 1e-300)
    from scipy.optimize import linear_sum_assignment
    r, c = linear_sum_assignment(-w)
    lab = list(range(nb))
    for i, j in zip(r, c):
        lab[i] = j
    return [names[j] for j in lab]


def pk_method(M, K, table: GAFTable, density: float, velocities, C=None,
              tol: float = 1e-6, maxit: int = 60, kmin: float = 1e-4,
              g_struct: float = 0.0, nbranch: int | None = None, densities=None, sweep=None,
              Kh=None) -> FlutterResult:
    """PK method with per-branch k iteration and continuation tracking.

    Flight paths (:mod:`flaap.flutter_param`): ``densities`` (npts,) gives a density per speed, ``sweep``
    (npts,) the strictly increasing parameter the branches are continued in when the speeds themselves are
    not increasing (a matched-altitude sweep).  ``Kh``: hysteretic (structural) damping ``K (1 + i g)`` ->
    ``i Kh``; in the PK state it is the equivalent viscous term ``Kh / omega`` at the root's own frequency
    ``omega = k V / b`` (as the PK method treats ``Q_I``), exact on the ``g = 0`` boundary.  The defaults
    reproduce the plain constant-density speed sweep."""
    _require_finite(table)
    M = np.asarray(M, float)
    K = np.asarray(K, float)
    nm = M.shape[0]
    C = np.zeros((nm, nm)) if C is None else np.asarray(C, float)
    b = table.bref
    if sweep is None:
        velocities = _velocity_sweep(velocities)
        tp = velocities
    else:
        tp = _velocity_sweep(sweep)
        velocities = np.asarray(velocities, float)
        if velocities.shape != tp.shape or not np.all(np.isfinite(velocities) & (velocities > 0)):
            raise ValueError("velocities must be finite, positive and match the sweep parameter")
    rhos = None if densities is None else np.broadcast_to(np.asarray(densities, float), velocities.shape)
    nb = nm if nbranch is None else nbranch
    if not 1 <= nb <= nm or maxit < 1 or tol <= 0 or kmin <= 0:
        raise ValueError("invalid PK nbranch, maxit, tol or kmin")
    # initial guesses: in-vacuo roots
    lam0, vec0 = np.linalg.eig(np.linalg.solve(M, K))
    order = np.argsort(lam0.real)[:nb]
    w0 = np.sqrt(np.maximum(lam0.real[order], 0))
    v_prev = [vec0[:, i].astype(complex) for i in order]
    p_prev = [1j * w for w in w0]
    frozen = set()
    rig = [j for j in range(nb) if w0[j] <= 1e-3 * max(float(w0.max()), 1e-12)]
    if rig and velocities.size:
        # Zero-stiffness (rigid-body) branches all start at p = 0 and would lock onto the degenerate zero
        # roots.  Start them from the actual low-frequency roots of the quasi-steady aeroelastic matrix at
        # the first speed instead: oscillatory roots below the first elastic frequency first, then the
        # smallest real roots.  Exact zero roots (free translation / rotation without aero restoring force)
        # are neutral and kept frozen at p = 0 (g = 0), as Nastran reports them.
        V0 = float(velocities[0])
        r0 = density if rhos is None else float(rhos[0])
        # quasi-steady reference: k -> kmin when the table reaches k = 0 (interpolation, not extrapolation)
        kref = kmin if float(table.k.min()) <= kmin else max(kmin, float(table.k[table.k > 0].min()))
        Q0, _ = table.interp(kref)
        lam, vec = np.linalg.eig(_pk_state(M, C, K, Q0, 0.5 * r0 * V0 * V0, r0, V0, b, kref))
        scale = max(float(np.abs(lam).max()), 1e-12)
        wel = float(w0[[j for j in range(nb) if j not in rig]].min()) if len(rig) < nb else np.inf
        # roots this small against the first elastic frequency are numerical zeros (free translations /
        # heading of an imported modal model whose aero stiffness is not exactly zero): not flight modes
        tiny = 1e-3 * min(wel, scale)
        up = [i for i in range(lam.size) if lam[i].imag >= -1e-9 * abs(lam[i])]
        osc = sorted([i for i in up if lam[i].imag > 1e-6 * scale and tiny <= abs(lam[i]) < 0.5 * wel],
                     key=lambda i: abs(lam[i]))[:len(rig)]
        # then real flight roots (roll subsidence, ...) before numerical zeros and elastic roots
        rest = sorted([i for i in up if i not in osc],
                      key=lambda i: (not tiny <= abs(lam[i]) < 0.5 * wel, abs(lam[i])))
        pick = sorted((osc + rest)[:len(rig)], key=lambda i: abs(lam[i]))
        # neutral: |p| negligible against the slowest oscillatory rigid-body root (or the whole spectrum)
        ref = min([abs(lam[i]) for i in osc], default=scale)
        for j, i in zip(rig, pick):
            p_prev[j], v_prev[j] = lam[i], vec[:nm, i]
            if abs(lam[i]) < max(1e-2 * ref, tiny):
                p_prev[j] = 0j
                frozen.add(j)
    out_V = np.zeros((velocities.size, nb))
    out_F = np.zeros_like(out_V)
    out_G = np.zeros_like(out_V)
    out_K = np.zeros_like(out_V)
    out_vec = np.zeros((velocities.size, nm, nb), complex)
    converged = np.zeros((velocities.size, nb), bool)
    iterations = np.zeros((velocities.size, nb), int)
    out_S = np.zeros_like(out_V)
    hist = [[p] for p in p_prev]
    for n, V in enumerate(velocities):
        rn = density if rhos is None else float(rhos[n])
        q = 0.5 * rn * V * V
        taken = []
        for j in range(nb):
            if j in frozen:                       # neutral zero root of a free rigid-body motion
                converged[n, j] = True
                hist[j].append(0j)
                out_V[n, j] = V
                out_vec[n, :, j] = v_prev[j]
                continue
            # predictor (linear extrapolation in V, or in the sweep parameter of a flight path)
            if len(hist[j]) >= 2 and n >= 2:
                dv = tp[n - 1] - tp[n - 2]
                pg = hist[j][-1] + (hist[j][-1] - hist[j][-2]) * (tp[n] - tp[n - 1]) / dv
            else:
                pg = hist[j][-1]
            k = k0 = max(abs(pg.imag) * b / V, kmin)
            pj, vj = pg, None
            iteration_prev = None
            for it in range(maxit):
                Q, _ = table.interp(k)
                Cn = C if Kh is None else C + np.asarray(Kh, float) / (k * V / b)
                A = _pk_state(M, Cn, K, Q, q, rn, V, b, k)
                lam, vec = np.linalg.eig(A)
                cand = np.where(lam.imag >= -1e-9 * np.abs(lam))[0]
                # roots already claimed by another branch at this speed are
                # excluded (prevents two branches collapsing onto one root)
                # Nearby eigenvalues can be distinct modes (e.g. symmetric/antisymmetric pairs).
                # Exclude a claimed root only when its eigenvector agrees too; distance alone can
                # silently discard an unstable close-frequency mode.
                claimed = np.zeros(len(cand), bool)
                for root, shape in taken:
                    close = np.abs(lam[cand] - root) <= _TAKEN_TOL * max(abs(root), 1e-6)
                    if np.any(close):
                        claimed[close] |= _mass_mac(shape, vec[:nm, cand[close]], M) > 0.9
                free = cand[~claimed]
                cand = free if free.size else cand
                # eigenvalue proximity + mode-shape correlation (MAC) with the
                # branch's previous vector: keeps close modes apart
                d = np.abs(lam[cand] - pg) / max(abs(pg), 1e-6)
                V_ = vec[:nm, cand]
                vp = v_prev[j]
                mac = _mass_mac(vp, V_, M)
                i = cand[np.argmin(d - 0.2 * mac)]
                pj, vj = lam[i], vec[:nm, i]
                k_new = max(abs(pj.imag) * b / V, kmin)
                if abs(k_new - k) < tol * max(k, 1e-3):
                    converged[n, j] = True
                    k = k_new
                    break
                residual = k_new - k
                next_k = 0.5 * (k + k_new) if it > 20 else k_new
                if it > 20 and iteration_prev is not None:
                    # Slow fixed-point contraction near a real-root transition can need hundreds of
                    # iterations. A bounded secant step accelerates it; the same residual test above
                    # must still pass (a root switch cannot be accepted merely by a small step).
                    old_k, old_residual = iteration_prev
                    dr = residual - old_residual
                    if abs(dr) > 1e-14 * max(abs(residual), abs(old_residual), 1e-12):
                        candidate = k - residual * (k - old_k) / dr
                        if max(kmin, 0.5 * min(k, k_new)) <= candidate <= 2 * max(k, k_new):
                            next_k = candidate
                iteration_prev = (k, residual)
                k = next_k
            iterations[n, j] = it + 1
            if not converged[n, j] and max(k, k0) > float(table.k.max()):
                # No root above the tabulated k (low speed, high-frequency mode): the extrapolated GAFs lead the
                # iteration anywhere.  Keep the last good root and shape, so that the branch is found again at
                # the speeds where it enters the table; the wandering iterate would lose it for the whole sweep.
                hist[j].append(hist[j][-1])
            else:
                hist[j].append(pj)
                taken.append((pj, vj))
                if vj is not None:
                    v_prev[j] = vj
            w = abs(pj.imag)
            out_V[n, j] = V
            out_F[n, j] = w / (2 * np.pi)
            out_G[n, j] = 2 * pj.real / w if w > 1e-9 * (abs(pj.real) + 1) else np.sign(pj.real) * 1.0
            out_K[n, j] = w * b / V
            out_S[n, j] = pj.real
            out_vec[n, :, j] = vj
            if not converged[n, j]:
                out_F[n, j] = out_G[n, j] = out_K[n, j] = out_S[n, j] = np.nan
    res = FlutterResult("pk-method", out_V, out_F, out_G, out_K, density, b,
                        _branch_names(table.names, vec0[:, order], M, nb), out_vec, g_struct=g_struct,
                        k_valid=float(table.k.max()), converged=converged, iterations=iterations)
    res.sigma = out_S
    if densities is None:
        res.static_div = static_divergence(K, table, density)
    identify(res)
    # aperiodic root crossing the origin: divergence (k -> 0, real root > 0)
    for p in res.points:
        if p.freq_hz < 1e-3 * max(_finite_max(res.freq), 1e-9) and p.kind == "flutter":
            p.kind = "divergence"
    return res


def flutter_mode(M, K, table: GAFTable, density: float, V: float, freq_hz: float, C=None,
                 maxit: int = 60, tol: float = 1e-6, kmin: float = 1e-4, Kh=None):
    """Complex modal vector of the aeroelastic root nearest ``i 2 pi freq_hz`` at speed ``V``
    (PK k iteration from ``k = 2 pi f b / V``).  Returns ``(q, p)``: ``q`` (nm,) normalised so its
    largest component is ``1 + 0i``, and the root ``p``; ``(None, None)`` when no root is found.
    ``Kh``: hysteretic damping as in :func:`pk_method`."""
    _require_finite(table)
    M = np.asarray(M, float)
    K = np.asarray(K, float)
    nm = M.shape[0]
    C = np.zeros((nm, nm)) if C is None else np.asarray(C, float)
    b = table.bref
    if not (np.isfinite(V) and V > 0 and np.isfinite(freq_hz)):
        return None, None
    q = 0.5 * density * V * V
    target = 1j * 2 * np.pi * max(freq_hz, 0.0)
    k = max(2 * np.pi * max(freq_hz, 0.0) * b / V, kmin)
    best = None
    for _ in range(maxit):
        Q, _ = table.interp(k)
        Cn = C if Kh is None else C + np.asarray(Kh, float) / (k * V / b)
        lam, vec = np.linalg.eig(_pk_state(M, Cn, K, Q, q, density, V, b, k))
        up = np.where(lam.imag >= -1e-9 * np.abs(lam))[0]
        if not up.size:
            return None, None
        i = up[np.argmin(np.abs(lam[up] - target))]
        best = (lam[i], vec[:nm, i])
        k_new = max(abs(lam[i].imag) * b / V, kmin)
        if abs(k_new - k) < tol * max(k, 1e-3):
            break
        k = 0.5 * (k + k_new)
    p, v = best
    v = np.asarray(v, complex)
    j = int(np.argmax(np.abs(v)))
    if abs(v[j]) == 0:
        return None, None
    return v / v[j], complex(p)


# ----------------------------------------------------------------------
# g method (damping perturbation)
# ----------------------------------------------------------------------
def _g_companion(M, Minv, C, K, kk, Q, dQ, a, tau):
    """Companion matrices (nk, 2n, 2n) of the g-method quadratic ``[gam^2 M + gam B + D] eta = 0`` at the
    reduced frequencies ``kk``.  The equation is divided by ``(V/b)^2``: ``tau = b / V``, ``a = rho b^2 / 2``
    (``= q tau^2``); ``dQ = dQ/dk``, so that ``-a Q' = +i a dQ`` with ``Q' = dQ/d(ik)``."""
    n = M.shape[0]
    kk = np.atleast_1d(np.asarray(kk, float))[:, None, None]
    B = 2j * kk * M + tau * C + 1j * a * dQ
    D = -(kk * kk) * M + 1j * kk * tau * C + tau * tau * K - a * Q
    A = np.zeros((kk.shape[0], 2 * n, 2 * n), complex)
    A[:, :n, n:] = np.eye(n)
    A[:, n:, :n] = -Minv @ D
    A[:, n:, n:] = -Minv @ B
    return A


def _g_roots(M, Minv, C, K, table: GAFTable, kk, Q, dQ, Q0, dQ0, a, tau, tol, Kc=None):
    """All g-method roots at one speed: reduced roots ``p = gam + ik`` (``s = p V / b``), the modal vectors
    (nm, nroots) and the number of rejected sign changes of ``Im gam`` (eigenvalue jumps, not roots).
    ``Kc``: complex stiffness ``K + i Kh`` (hysteretic damping) of the oscillatory roots; the aperiodic
    roots at ``k = 0`` keep the real ``K``."""
    from scipy.optimize import brentq, linear_sum_assignment
    n = M.shape[0]
    K0, K = K, (K if Kc is None else Kc)
    Kk = K if Kc is None else np.where((np.atleast_1d(kk) == 0)[:, None, None], K0, Kc)
    lam = np.linalg.eigvals(_g_companion(M, Minv, C, Kk, kk, Q, dQ, a, tau))
    for i in range(1, kk.size):                 # follow every eigenvalue continuously in k
        pred = lam[i - 1]
        if i >= 2:
            pred = pred + (lam[i - 1] - lam[i - 2]) * (kk[i] - kk[i - 1]) / (kk[i - 1] - kk[i - 2])
        lam[i] = lam[i][linear_sum_assignment(np.abs(lam[i][None, :] - pred[:, None]))[1]]
    im = lam.imag
    cross = im[:-1] * im[1:] < 0
    # an eigenvalue that is real at k = 0 is an aperiodic root (found below), not a crossing in the first step
    cross[0] &= np.minimum(np.abs(im[0]), np.abs(im[1])) > 1e-9 * np.maximum(np.abs(lam[0]), kk[1])
    roots, vecs, rejected = [], [], 0
    for i, j in zip(*np.nonzero(cross)):
        ka, kb, la, lb = kk[i], kk[i + 1], lam[i, j], lam[i + 1, j]
        last = []

        def im_gamma(k):
            w, v = np.linalg.eig(_g_companion(M, Minv, C, K0 if k == 0 else K, k, table.interp(k)[0],
                                              table.derivative(k), a, tau)[0])
            m = int(np.argmin(np.abs(w - (la + (lb - la) * (k - ka) / (kb - ka)))))
            last[:] = [k, w[m], v[:n, m]]
            return w[m].imag

        kc = brentq(im_gamma, ka, kb, xtol=1e-13 * kb, rtol=1e-13, maxiter=200)
        if last[0] != kc:
            im_gamma(kc)
        if abs(last[1].imag) > tol * max(abs(last[1]), kc):
            rejected += 1                       # Im gam jumps through zero: the eigenvalue switched, no root
            continue
        roots.append(last[1].real + 1j * kc)
        vecs.append(last[2])
    # k = 0: Q(0) and Q'(0) = dQ_I/dk are real, so the problem is real; its real eigenvalues are the
    # aperiodic roots (omega = 0): static divergence when one of them becomes positive
    A0 = np.zeros((2 * n, 2 * n))
    A0[:n, n:] = np.eye(n)
    A0[n:, :n] = -Minv @ (tau * tau * K0 - a * Q0)
    A0[n:, n:] = -Minv @ (tau * C - a * dQ0)
    w, v = np.linalg.eig(A0)
    real = [m for m in range(2 * n) if abs(w[m].imag) <= 1e-9 * max(float(np.abs(w).max()), 1e-300)]
    if real and roots:
        # the interpolant's dQ_R/dk is not exactly zero at k = 0, which repeats a real root as a crossing at
        # k ~ 1e-3 |gam|: drop the copy
        rr = np.array([w[m].real for m in real])
        keep = [np.min(np.abs(p - rr) - 5e-3 * np.abs(rr)) > 0 for p in roots]
        roots = [p for p, ok in zip(roots, keep) if ok]
        vecs = [x for x, ok in zip(vecs, keep) if ok]
    for m in real:
        roots.append(complex(w[m].real))
        vecs.append(v[:n, m].astype(complex))
    return np.array(roots, complex), (np.array(vecs).T if vecs else np.zeros((n, 0), complex)), rejected


def g_method(M, K, table: GAFTable, density: float, velocities, C=None,
             nk: int = 200, tol: float = 1e-7, g_struct: float = 0.0, gate: float = 0.5,
             densities=None, sweep=None, Kh=None) -> FlutterResult:
    """g method (damping perturbation method; P. C. Chen, AIAA J. 38(9), 2000 - the ZAERO flutter solution).

    With ``s = (V/b)(gam + ik)`` the GAF is expanded to first order in the growth rate about the imaginary
    axis, ``Q(gam + ik) ~ Q(ik) + gam Q'(ik)`` with ``Q'(ik) = dQ/d(ik) = -i dQ/dk`` (analytic continuation;
    ``dQ/dk`` is the derivative of the table's cubic interpolant).  ``[M s^2 + C s + K - q Q] eta = 0``
    becomes a quadratic eigenproblem in ``gam`` at every reduced frequency ``k``::

        [gam^2 A + gam B + D] eta = 0
        A = (V/b)^2 M
        B = 2ik (V/b)^2 M + (V/b) C - q Q'(ik)
        D = -k^2 (V/b)^2 M + ik (V/b) C + K - q Q(ik)

    Only a real ``gam`` is a solution.  Per speed the 2n eigenvalues are followed over ``nk`` reduced
    frequencies of the table range, every continuous sign change of ``Im gam`` is refined by re-solving the
    eigenproblem (a sign change through a jump of the eigenvalue is rejected: ``|Im gam| > tol`` there) and
    gives a root ``omega = k V / b``, ``g = 2 gam / k`` (the PK definition; the PK equation is this one with
    ``Q'`` replaced by ``Q_I / k``, so both agree at ``g = 0`` and the g method stays correct to first order
    in ``g`` off the flutter boundary).  At ``k = 0`` the problem is real (``Q'(0) = dQ_I/dk``) and its real
    eigenvalues are aperiodic roots, reported like PK real roots: ``f = 0``, ``k = 0`` and the sign
    placeholder ``g = +-1``, so that :func:`identify` labels the crossing as divergence (``gam = 0`` there is
    exactly ``det(K - q Q(0)) = 0``).  An aperiodic root with ``|s|`` below 1e-3 of the lowest elastic wind-off
    frequency is neutral (``g = 0``): the zero roots of free rigid-body motion, as :func:`pk_method` freezes
    them.

    ``densities`` / ``sweep`` (flight paths) and ``Kh`` (hysteretic damping, stiffness ``K + i Kh`` for the
    oscillatory roots) as in :func:`pk_method`; the defaults are the plain constant-density speed sweep.

    The number of roots is not limited to the number of modes.  The first ``nm`` branches follow the
    structural modes from their wind-off frequencies by continuation in ``V`` (root distance to a linear
    predictor, mass-weighted MAC tie-break; a root must lie within ``gate`` relative distance); a branch
    without a root at some speed (``k`` beyond the table) is NaN there.  All other roots (aerodynamic lag /
    aperiodic roots) are kept per speed in ``extra_roots`` [1/s].  A family of them that becomes unstable is
    appended as an extra branch ("aero root i") so that its crossing is identified: static divergence is
    often such a root and not a structural branch.  Structural damping enters through ``C`` only;
    ``g_struct`` is the crossing threshold of :func:`identify`, as in :func:`pk_method`."""
    from scipy.optimize import linear_sum_assignment
    _require_finite(table)
    M = np.asarray(M, float)
    K = np.asarray(K, float)
    nm = M.shape[0]
    C = np.zeros((nm, nm)) if C is None else np.asarray(C, float)
    b = table.bref
    if sweep is None:
        velocities = _velocity_sweep(velocities)
        tp = velocities
    else:
        tp = _velocity_sweep(sweep)
        velocities = np.asarray(velocities, float)
        if velocities.shape != tp.shape or not np.all(np.isfinite(velocities) & (velocities > 0)):
            raise ValueError("velocities must be finite, positive and match the sweep parameter")
    Kc = None if Kh is None else K + 1j * np.asarray(Kh, float)
    npts = velocities.size
    k0, k1 = float(table.k.min()), float(table.k.max())
    if table.k.size < 2 or not k1 > k0 or nk < 8 or tol <= 0 or gate <= 0:
        raise ValueError("the g method needs a GAF table over a range of k (and nk >= 8, tol > 0, gate > 0)")
    kk = k0 + (k1 - k0) * np.linspace(0.0, 1.0, int(nk)) ** 1.5      # refined toward k = 0
    Q = np.array([table.interp(k)[0] for k in kk], complex)
    dQ = np.array([table.derivative(k) for k in kk], complex)
    if k0 > 0:      # table without k = 0: quasi-steady limit by the table's low-k extrapolation (GAFTable._low_k)
        Q0, dQ0 = table.interp(0.0)[0].real.copy(), Q[0].imag / k0
    else:
        Q0, dQ0 = Q[0].real.copy(), dQ[0].imag.copy()
        Q[0], dQ[0] = Q0, 1j * dQ0             # the same real problem at the first sweep point
    Minv = np.linalg.inv(M)
    a = 0.5 * density * b * b
    # wind-off references of the structural branches
    lam0, vec0 = np.linalg.eig(np.linalg.solve(M, K))
    order = np.argsort(lam0.real)
    w0 = np.sqrt(np.maximum(lam0.real[order], 0))
    rigid = w0 <= 1e-3 * max(float(w0.max()), 1e-12)
    wel = float(w0[~rigid].min()) if not rigid.all() else velocities[0] / b * k1
    wfloor = 0.02 * wel                         # distance scale of roots near the origin
    eps = 1e-9 * max(float(w0.max()), velocities.max() / b * k1)    # numerical zero of a root [1/s]
    # An aperiodic root this close to the origin is neutral (g = 0): the zero roots of a free rigid-body motion
    # do not come out exactly zero (GAF interpolation, Q(0) of an imported model); pk_method freezes them too.
    neutral = max(1e-3 * wel, eps)
    ref = [1j * w for w in w0]
    S = [np.full(npts, np.nan + 0j) for _ in range(nm)]          # chains: structural branches first
    X = [np.zeros((npts, nm), complex) for _ in range(nm)]
    vlast = [vec0[:, i].astype(complex) for i in order]
    last = [-1] * nm
    big = 1e6
    nrej = 0
    for n, V in enumerate(velocities):
        if densities is not None:
            a = 0.5 * float(np.broadcast_to(np.asarray(densities, float), velocities.shape)[n]) * b * b
        p, vec, rej = _g_roots(M, Minv, C, K, table, kk, Q, dQ, Q0, dQ0, a, b / V, tol, Kc=Kc)
        nrej += rej
        s = p * (V / b)
        # structural branches always wait for their root; a family of extra roots ends after two misses
        act = [c for c in range(len(S)) if c < nm or n - last[c] <= 2]
        cost = np.full((len(act), s.size), big)
        for ia, c in enumerate(act):
            if last[c] < 0:
                pg = ref[c]
            elif last[c] == n - 1 and n >= 2 and np.isfinite(S[c][n - 2]):
                dv = tp[n - 1] - tp[n - 2]
                pg = S[c][n - 1] + (S[c][n - 1] - S[c][n - 2]) * (tp[n] - tp[n - 1]) / dv
            else:
                pg = S[c][last[c]]
            d = np.abs(s - pg) / max(abs(pg), wfloor)
            cost[ia] = np.where(d <= gate, d - 0.2 * _mass_mac(vlast[c], vec, M), big)
        used = set()
        if s.size:
            for ia, r in zip(*linear_sum_assignment(cost)):
                if cost[ia, r] < big:
                    c = act[ia]
                    S[c][n], X[c][n], vlast[c], last[c] = s[r], vec[:, r], vec[:, r], n
                    used.add(r)
        if n == 0 and rigid.any():
            # zero-stiffness (rigid-body) branches have no wind-off frequency: give them the remaining
            # low-frequency roots (oscillatory first, then aperiodic, numerical zeros last), as pk_method
            free = sorted((r for r in range(s.size) if r not in used and abs(s[r]) < 0.5 * wel),
                          key=lambda r: (abs(s[r]) <= neutral, s[r].imag <= 0, abs(s[r])))
            for c, r in zip(np.nonzero(rigid)[0], free):
                S[c][n], X[c][n], vlast[c], last[c] = s[r], vec[:, r], vec[:, r], n
                used.add(r)
        for r in range(s.size):
            if r not in used:                   # a root that is on no chain starts a new family
                S.append(np.full(npts, np.nan + 0j))
                X.append(np.zeros((npts, nm), complex))
                S[-1][n], X[-1][n] = s[r], vec[:, r]
                vlast.append(vec[:, r])
                last.append(n)
    sc = np.array(S).T                                             # (npts, nchain)
    have = np.isfinite(sc)
    sig, w = np.where(have, sc.real, 0.0), np.where(have, np.abs(sc.imag), 0.0)
    osc = w > 1e-9 * (np.abs(sig) + 1)
    gall = np.where(osc, 2 * sig / np.where(osc, w, 1.0), np.where(np.abs(sig) > neutral, np.sign(sig), 0.0))
    gall = np.where(have, gall, np.nan)
    promoted = [c for c in range(nm, len(S)) if np.nanmax(gall[:, c]) > 0]
    cols = list(range(nm)) + promoted
    have, w, osc = have[:, cols], w[:, cols], osc[:, cols]
    out_V = np.repeat(velocities[:, None], len(cols), axis=1)
    out_F = np.where(have, w / (2 * np.pi), np.nan)
    out_G = gall[:, cols]
    out_K = np.where(have, w * b / out_V, np.nan)
    out_F[have & ~osc] = 0.0
    out_K[have & ~osc] = 0.0
    names = _branch_names(table.names, vec0[:, order], M, nm) + [f"aero root {i + 1}" for i in range(len(promoted))]
    res = FlutterResult("g-method", out_V, out_F, out_G, out_K, density, b, names,
                        np.stack([X[c] for c in cols], axis=2), g_struct=g_struct, k_valid=k1)
    res.sigma = np.where(have, sig[:, cols], np.nan)       # Re(s): interpolates real-root (divergence) crossings
    res.extra_roots = [np.array([S[c][n] for c in range(nm, len(S)) if np.isfinite(S[c][n])], complex)
                       for n in range(npts)]
    nex = [r.size for r in res.extra_roots]
    if sum(nex):
        msg = (f"g method: {sum(nex)} roots beyond the {nm} structural branches (aerodynamic lag / aperiodic "
               f"roots) at {np.count_nonzero(nex)} of {npts} speeds, kept in extra_roots")
        if promoted:
            msg += (f"; {len(promoted)} of these root families become unstable and are reported as branch(es) "
                    + ", ".join(str(nm + i + 1) for i in range(len(promoted))))
        res.diagnostics.append(msg)
    for j in range(len(cols)):                  # an onset that identify() cannot see as a sign change of g
        up = np.nonzero(out_G[:, j] > 0)[0]
        if not up.size or up[0] == 0:
            continue
        m = up[0] - 1
        while m > 0 and out_G[m, j] == 0:       # neutral samples: identify() puts the crossing at the first one
            m -= 1
        if out_G[m, j] < 0:
            continue
        if np.isnan(out_G[up[0] - 1, j]):
            if j < nm:
                continue                        # a structural branch without a root before: reported below
            how, hint = "is already unstable where it first appears", "; refine the velocity step or the k range"
        else:
            how, hint = f"grows out of the neutral band of a zero root (|s| <= {neutral:.3g} 1/s)", ""
        res.diagnostics.append(f"g method: branch {j + 1} {how} (V = {velocities[up[0]]:.4g} m/s): its onset is "
                               f"not bracketed by a sign change of g and no crossing is reported{hint}")
    miss = ~have[:, :nm]
    if miss.any():
        res.diagnostics.append(
            f"g method: branch(es) {', '.join(str(j + 1) for j in np.nonzero(miss.any(axis=0))[0])} have no root "
            f"(real gamma) inside the GAF table range k <= {k1:.4g} at {np.count_nonzero(miss.any(axis=1))} of "
            f"{npts} speeds (up to V = {velocities[miss.any(axis=1)].max():.4g} m/s): nothing is reported there; "
            "raise kmax or start the sweep higher")
    if nrej:
        res.diagnostics.append(f"g method: {nrej} sign changes of Im(gamma) were eigenvalue jumps, not roots")
    if densities is None:
        res.static_div = static_divergence(K, table, density)
    identify(res)
    for pt in res.points:                       # an aperiodic root crossing the origin is a divergence
        if pt.freq_hz < 1e-3 * max(_finite_max(res.freq), 1e-9) and pt.kind == "flutter":
            pt.kind = "divergence"
    return res


# ----------------------------------------------------------------------
# p method on a state-space (RFA) model
# ----------------------------------------------------------------------
def p_method(build_A, velocities, density: float, nstruct: int, bref: float,
             names=None, w_initial=None, k_valid: float = np.inf) -> FlutterResult:
    """Eigenvalues of ``build_A(V)`` (continuous state matrix) tracked over V.

    Only the ``nstruct`` structural branches are tracked (by continuity
    from the in-vacuo roots); aerodynamic lag roots are ignored unless
    selected for tracking. Untracked roots (including rigid-body and lag roots)
    are not a stability certification of the full state-space system.
    """
    velocities = _velocity_sweep(velocities)
    prev = None
    out = {k: np.zeros((velocities.size, nstruct)) for k in ("V", "F", "G", "K")}
    for n, V in enumerate(velocities):
        A = build_A(V)
        lam = np.linalg.eigvals(A)
        lam = lam[lam.imag >= -1e-9]
        if prev is None:
            if w_initial is not None:
                targets = 1j * np.asarray(w_initial, float)
                if len(targets) != nstruct or len(lam) < nstruct:
                    raise ValueError("p-method requires one initial frequency and a distinct root per branch")
                sel = lam[_assign(-np.abs(targets[:, None] - lam[None, :]))]
            else:
                osc = lam[lam.imag > 1e-6]
                sel = list(osc[np.argsort(osc.imag)][:nstruct])
            prev = np.array(sel)
        else:
            new = []
            used = set()
            for p0 in prev:
                d = np.abs(lam - p0)
                for u in used:
                    d[u] = np.inf
                i = int(np.argmin(d))
                used.add(i)
                new.append(lam[i])
            prev = np.array(new)
        w = np.abs(prev.imag)
        out["V"][n] = V
        out["F"][n] = w / (2 * np.pi)
        with np.errstate(divide="ignore", invalid="ignore"):
            out["G"][n] = np.where(w > 1e-9, 2 * prev.real / w, np.sign(prev.real))
        out["K"][n] = w * bref / max(V, 1e-12)
    res = FlutterResult("p-method (RFA state space)", out["V"], out["F"], out["G"], out["K"],
                        density, bref, list(names or []))
    res.k_valid = k_valid
    identify(res)
    return res


# ----------------------------------------------------------------------
# convenience wrappers
# ----------------------------------------------------------------------
def structural_matrices(modal, nmodes=None, include_damping=True):
    mm = modal if nmodes is None else modal.select(range(nmodes))
    C = mm.C() if include_damping else np.zeros((mm.nmodes, mm.nmodes))
    return mm.M, mm.K, C


def matched_point(solve_at_density, mach: float, h_lo: float = -1000.0, h_hi: float = 20000.0,
                  tol: float = 1.0, delta_temp: float = 0.0):
    """Altitude where the flutter speed equals ``M * a(h)`` (matched flutter
    point at fixed Mach).  ``solve_at_density(rho) -> flutter speed``; ``delta_temp`` [K] is the ISA
    temperature offset of the atmosphere."""
    from .atmosphere import isa

    def f(h):
        a = isa(h, delta_temp)
        vf = solve_at_density(a.density)
        return (vf if vf is not None else np.inf) - mach * a.speed_of_sound

    flo, fhi = f(h_lo), f(h_hi)
    if np.sign(flo) == np.sign(fhi):
        return None
    for _ in range(60):
        hm = 0.5 * (h_lo + h_hi)
        fm = f(hm)
        if np.sign(fm) == np.sign(flo):
            h_lo, flo = hm, fm
        else:
            h_hi, fhi = hm, fm
        if h_hi - h_lo < tol:
            break
    return 0.5 * (h_lo + h_hi)


def flutter_margin_check(vf_eas: float, vd_eas: float, factor: float = 1.15) -> dict:
    """CS/FAR 25.629: no flutter up to 1.15 V_D (EAS)."""
    return {"V_flutter": vf_eas, "required": factor * vd_eas,
            "margin": vf_eas / vd_eas - 1.0, "compliant": vf_eas >= factor * vd_eas}
