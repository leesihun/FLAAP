"""Uncertainty propagation of the flutter / divergence margin by Monte Carlo (headless, no file output).

Built on :class:`flaap.margin.FlutterMarginAnalyzer`: each sample is a perturbed *modal model* (generalized
stiffness / mass scaled per mode) evaluated over a flight envelope; the analyzer's spline, AIC and GAF caches
are reused, so a sample costs one PK sweep per envelope point.

    from flaap.margin import FlutterMarginAnalyzer
    from flaap.uq import monte_carlo_margin, global_stiffness_sampler, frequency_sampler, scale_modal
    an = FlutterMarginAnalyzer.from_config("config_flutter.txt")
    env = [(0.0, 0.30, 60.0)]                                   # (altitude m, Mach, EAS m/s)
    base = an.case.modal
    r = monte_carlo_margin(an, env, base, global_stiffness_sampler(base, rel_std=0.02), n=200, seed=1)
    r["flutter_speed_eas"]["mean"], r["flutter_speed_eas"]["p5"], r["prob_margin_negative"]
    # per-mode frequency scatter instead:  frequency_sampler(base, rel_std=[0.02, 0.03, 0.05, 0.05])

Units and signs
---------------
* Speeds in m/s: ``V_flutter_eas`` / ``V_divergence_eas`` are equivalent airspeeds (EAS, rho0 = 1.225 kg/m^3),
  ``V_flutter_tas`` is the true airspeed at the governing envelope point; frequencies in Hz.
* Margins are those of :mod:`flaap.margin`: ``V_EAS / (factor * V_E) - 1`` (``factor`` = 1.15 by default),
  so margin >= 0 means no instability below ``factor`` times the envelope speed; a margin < 0 is a violation.
  The sample margin is the minimum of the flutter margin and the divergence margin over all envelope points.
* Scale factors are dimensionless multipliers of the nominal value: stiffness ``s_k`` multiplies the generalized
  stiffness ``k_i = m_i w_i^2``, ``s_m`` the generalized mass ``m_i``; the circular frequency follows as
  ``w_i' = w_i sqrt(s_k / s_m)``.  Samplers draw factors with **mean 1 and relative standard deviation**
  ``rel_std`` (lognormal: ``ln s ~ N(-s^2/2, s^2)`` with ``s^2 = ln(1 + rel_std^2)``, always > 0;
  normal: ``1 + rel_std z``, only allowed for ``rel_std < 0.2``).  For the frequency sampler ``rel_std`` is the
  relative std of the *frequency* ``f_i``, so the stiffness factor is the square of the drawn frequency factor.

Handling of samples without an instability
------------------------------------------
When the PK sweep finds no flutter (or the static divergence is absent) the analyzer returns only a lower
bound.  Such samples are **counted separately** (``n_no_flutter``, ``n_no_divergence``,
``n_margin_is_bound``) and are **not** included in the speed or margin statistics, which are conditional on
"an instability was found" (the number of samples they are based on is in ``stats["n"]``; if it is not
``n`` the statistic is biased towards low speeds).  ``prob_margin_negative`` counts only samples whose margin is
exact (an instability was found and governs); a bound sample has margin >= ``vmax_factor - 1``, which is >= 0
for the default ``vmax_factor = 1.5``, so it cannot be negative.  ``prob_margin_negative_upper`` additionally
counts bound samples whose bound itself is negative (``vmax_factor < 1``), and equals ``prob_margin_negative``
otherwise.

Limits
------
* Modal-parameter uncertainty only: generalized stiffness / mass (hence frequencies) of the retained modes.
  The mode shapes, the modal damping, the number of modes, the aerodynamics (DLM GAFs, Mach, density,
  correction factors), the flight condition and any model-form uncertainty are **not** perturbed.
  Aerodynamic uncertainty is not included, so the spread is a lower estimate of the real scatter of the margin.
* Modes are perturbed independently (or with the one global factor); correlations between modes
  (e.g. one shared material property acting differently on each mode) are not modelled unless you write your
  own ``perturb(rng)``.
* Plain Monte Carlo: the standard error of the mean is ``std / sqrt(n)``, that of the standard deviation is
  about ``std / sqrt(2 (n - 1))`` (5 % at n = 200); the 1 % / 99 % percentiles are not resolved for n < ~300.
* There is no experimental or other-code reference for this module; see ``validation/91_uq`` for the
  consistency checks (analytic scaling, first-order propagation).
"""
from __future__ import annotations

import math
import time

import numpy as np

from .structures.modal import ModalModel

MAX_SAMPLES = 2000          # budget cap on ``n``
PERCENTILES = (1, 5, 50, 95, 99)


# ----------------------------------------------------------------------------------------------- modal scaling
def scale_modal(modal: ModalModel, stiffness=1.0, mass=1.0) -> ModalModel:
    """New modal model with the generalized stiffness / mass of ``modal`` scaled per mode.

    ``stiffness`` and ``mass``: dimensionless multipliers, a scalar (all modes) or one value per mode (> 0).
    ``k_i' = stiffness_i k_i``, ``m_i' = mass_i m_i``, so ``w_i' = w_i sqrt(stiffness_i / mass_i)``.  Mode shapes,
    damping ratios, nodes and labels are shared with / copied from ``modal`` (``modal`` is not changed)."""
    nm = modal.nmodes
    sk = np.broadcast_to(np.asarray(stiffness, float), (nm,)).copy()
    sm = np.broadcast_to(np.asarray(mass, float), (nm,)).copy()
    if not (np.all(sk > 0) and np.all(sm > 0) and np.all(np.isfinite(sk)) and np.all(np.isfinite(sm))):
        raise ValueError("scale_modal: stiffness / mass factors must be finite and > 0")
    return ModalModel(modal.nodes, modal.shapes, modal.omega * np.sqrt(sk / sm), modal.gen_mass * sm,
                      None if modal.damping is None else modal.damping.copy(), modal.fe, modal.name,
                      None if modal.labels is None else list(modal.labels), modal.node_ids,
                      getattr(modal, "viscous", None))       # physical dampers: same shapes, same B_hh


def _factors(rng, rel_std, size, distribution: str) -> np.ndarray:
    """Scale factors with mean 1 and relative std ``rel_std`` (scalar or ``size`` values), always > 0."""
    sd = np.broadcast_to(np.asarray(rel_std, float), (size,)).astype(float)
    if np.any(sd < 0) or not np.all(np.isfinite(sd)):
        raise ValueError("rel_std must be finite and >= 0")
    z = rng.standard_normal(size)
    d = distribution.lower()
    if d == "lognormal":
        s2 = np.log1p(sd ** 2)
        return np.exp(-0.5 * s2 + np.sqrt(s2) * z)
    if d == "normal":
        if np.any(sd >= 0.2):
            raise ValueError("normal distribution needs rel_std < 0.2 (factor must stay positive); use lognormal")
        return 1.0 + sd * z
    raise ValueError(f"distribution must be 'lognormal' or 'normal', got {distribution!r}")


def frequency_sampler(base_modal: ModalModel, rel_std, distribution: str = "lognormal"):
    """Sampler ``perturb(rng) -> modal``: independent scale factor on each mode's frequency (mass fixed).

    ``rel_std``: relative std of the frequency, a scalar or one value per mode.  The factors are mean 1; the
    stiffness factor applied is their square.  The returned modal model has ``uq_params = {"freq_scale": array}``."""
    nm = base_modal.nmodes
    sd = np.broadcast_to(np.asarray(rel_std, float), (nm,)).copy()
    _factors(np.random.default_rng(0), sd, nm, distribution)            # validate now, not at the first sample

    def perturb(rng):
        f = _factors(rng, sd, nm, distribution)
        m = scale_modal(base_modal, stiffness=f ** 2)
        m.uq_params = {"freq_scale": f}
        return m
    return perturb


def global_stiffness_sampler(base_modal: ModalModel, rel_std: float, distribution: str = "lognormal"):
    """Sampler ``perturb(rng) -> modal``: one stiffness factor for all modes (mass fixed), mean 1 and relative std
    ``rel_std``.  All frequencies scale with its square root.  The returned modal model has
    ``uq_params = {"stiffness_scale": float}``."""
    if not np.isscalar(rel_std):
        raise ValueError("global_stiffness_sampler: rel_std must be a scalar")
    _factors(np.random.default_rng(0), rel_std, 1, distribution)

    def perturb(rng):
        s = float(_factors(rng, rel_std, 1, distribution)[0])
        m = scale_modal(base_modal, stiffness=s)
        m.uq_params = {"stiffness_scale": s}
        return m
    return perturb


def combined_sampler(base_modal: ModalModel, stiffness_cov: float = 0.0, frequency_cov=0.0,
                     distribution: str = "lognormal"):
    """Sampler ``perturb(rng) -> modal``: one global stiffness factor ``s`` (relative std ``stiffness_cov``) and an
    independent frequency factor ``f_i`` per mode (relative std ``frequency_cov``, scalar or per mode), mass fixed.
    The stiffness factor of mode ``i`` is ``s f_i^2``; a zero std switches that part off.  The returned modal model
    has ``uq_params = {"stiffness_scale": s, "freq_scale": f}``.  Used by the ``flutter`` route, mode ``uq``."""
    nm = base_modal.nmodes
    sc = float(stiffness_cov)
    fc = np.broadcast_to(np.asarray(frequency_cov, float), (nm,)).copy()
    _factors(np.random.default_rng(0), sc, 1, distribution)
    _factors(np.random.default_rng(0), fc, nm, distribution)

    def perturb(rng):
        s = float(_factors(rng, sc, 1, distribution)[0]) if sc > 0 else 1.0
        f = _factors(rng, fc, nm, distribution) if np.any(fc > 0) else np.ones(nm)
        m = scale_modal(base_modal, stiffness=s * f ** 2)
        m.uq_params = {"stiffness_scale": s, "freq_scale": f}
        return m
    return perturb


# --------------------------------------------------------------------------------------------------- statistics
def _stats(x) -> dict:
    """mean, std (ddof 1), min, max, percentiles of the finite values of ``x`` (``n`` = their number)."""
    a = np.asarray([v for v in x if v is not None and math.isfinite(v)], float)
    out = {"n": int(a.size)}
    if a.size == 0:
        out.update(mean=None, std=None, min=None, max=None, **{f"p{p}": None for p in PERCENTILES})
        return out
    out.update(mean=float(a.mean()), std=float(a.std(ddof=1)) if a.size > 1 else 0.0,
               min=float(a.min()), max=float(a.max()))
    for p, v in zip(PERCENTILES, np.percentile(a, PERCENTILES)):
        out[f"p{p}"] = float(v)
    return out


# ------------------------------------------------------------------------------------------------ Monte Carlo
def monte_carlo_margin(analyzer, envelope, base_modal, perturb, n: int = 100, seed: int = 0, *,
                       log=None, keep_samples: bool = True, **evaluate_kw) -> dict:
    """Monte Carlo propagation of modal-parameter scatter to the flutter / divergence margin.

    ``analyzer``: :class:`flaap.margin.FlutterMarginAnalyzer`.  ``envelope``: ``(altitude m, Mach, EAS m/s)``
    points as for ``analyzer.evaluate``.  ``base_modal``: nominal modal model (evaluated once as ``nominal``).
    ``perturb``: ``callable(rng) -> modal model`` (``rng`` is a
    ``numpy.random.Generator``), e.g. :func:`frequency_sampler` / :func:`global_stiffness_sampler`; the modal
    model must have the same nodes / mode shapes as ``base_modal`` for the spline cache to be effective (any
    shapes work, just slower).  ``n``: number of samples, 1 .. :data:`MAX_SAMPLES` (2000), otherwise ValueError.
    ``seed``: seed of ``numpy.random.default_rng``; the same seed, sampler and ``n`` give identical samples.
    ``log``: ``callable(str)`` for progress lines (None: silent); the analyzer's own per-evaluation log line is
    muted during the run and restored afterwards.  ``evaluate_kw``: passed to ``analyzer.evaluate``
    (``factor``, ``vmax_factor``, ``npts``, ``vmin_fraction``, ``nmodes``, ``damping``).  ``keep_samples``:
    keep the per-sample lists (``samples``) in the result.

    Returns a JSON-serialisable dict:

    * ``n``, ``seed``, ``factor``, ``vmax_factor``, ``runtime_s``;
    * ``nominal``: the ``analyzer.evaluate`` result of ``base_modal`` itself (deterministic reference);
    * ``flutter_speed_eas``, ``flutter_speed_tas``, ``flutter_freq_hz``, ``divergence_speed_eas``,
      ``flutter_margin``, ``margin``: statistics dicts (``n``, ``mean``, ``std``, ``min``, ``max``, ``p1``,
      ``p5``, ``p50``, ``p95``, ``p99``) over the samples in which the quantity was found / is exact (see the
      module docstring); ``flutter_speed_*`` are the values at the governing (lowest EAS) envelope point;
    * ``prob_margin_negative`` (and ``_upper``), ``n_margin_negative``;
    * ``n_no_flutter``, ``n_no_divergence``, ``n_margin_is_bound``: samples with only a lower bound / no value;
    * ``samples`` (if ``keep_samples``): per-sample lists ``V_flutter_eas``, ``V_flutter_tas``, ``f_flutter_hz``,
      ``V_divergence_eas``, ``flutter_margin``, ``divergence_margin``, ``margin``, ``flutter_found``,
      ``margin_is_bound`` (None where not found) and ``params`` (the sampler's ``uq_params``, if any).
    """
    n = int(n)
    if not 1 <= n <= MAX_SAMPLES:
        raise ValueError(f"n must be between 1 and {MAX_SAMPLES} (sample budget cap), got {n}")
    if not callable(perturb):
        raise TypeError("perturb must be callable(rng) -> modal model")
    say = log or (lambda *_: None)
    rng = np.random.default_rng(seed)
    t0 = time.perf_counter()
    old_log = analyzer.log
    analyzer.log = lambda *_: None
    keys_before = set(analyzer._modes)
    try:
        nominal = analyzer.evaluate(envelope, base_modal, **evaluate_kw)
        vmax_f = float(nominal["vmax_factor"])
        lb = vmax_f - 1.0
        S = {k: [] for k in ("V_flutter_eas", "V_flutter_tas", "f_flutter_hz", "V_divergence_eas", "flutter_margin",
                             "divergence_margin", "margin", "flutter_found", "margin_is_bound", "params")}
        step = max(1, n // 10)
        for i in range(n):
            modal = perturb(rng)
            S["params"].append(_plain(getattr(modal, "uq_params", None)))
            r = analyzer.evaluate(envelope, modal, **evaluate_kw)
            # drop the mode set of this sample (a modal model per sample would otherwise pile up in the cache)
            for key in [k for k in analyzer._modes if k not in keys_before]:
                analyzer._modes.pop(key, None)
            found = r["V_flutter_eas"] is not None
            gov = min((p for p in r["per_point"] if p["flutter_found"]), key=lambda p: p["V_flutter_eas"],
                      default=None)
            dm = r["divergence_margin"]
            fm = r["flutter_margin"]
            # margin = min(flutter margin, divergence margin); exact when the governing term is a found value
            exact = found or (dm is not None and dm <= lb)
            S["V_flutter_eas"].append(r["V_flutter_eas"])
            S["V_flutter_tas"].append(None if gov is None else gov["V_flutter_tas"])
            S["f_flutter_hz"].append(r["f_flutter_hz"])
            S["V_divergence_eas"].append(r["V_divergence_eas"])
            S["flutter_margin"].append(fm if found else None)
            S["divergence_margin"].append(dm)
            S["margin"].append(r["margin"])
            S["flutter_found"].append(found)
            S["margin_is_bound"].append(not exact)
            if (i + 1) % step == 0 or i + 1 == n:
                say(f"uq: {i + 1}/{n} samples, {time.perf_counter() - t0:.1f} s")
    finally:
        analyzer.log = old_log
    found = np.array(S["flutter_found"], bool)
    bound = np.array(S["margin_is_bound"], bool)
    marg = np.array(S["margin"], float)
    neg_exact = int(np.count_nonzero(~bound & (marg < 0.0)))
    neg_bound = int(np.count_nonzero(bound & (marg < 0.0)))            # only possible for vmax_factor < 1
    out = {
        "n": n, "seed": seed, "factor": nominal["factor"], "vmax_factor": vmax_f,
        "runtime_s": time.perf_counter() - t0, "nominal": nominal,
        "flutter_speed_eas": _stats(S["V_flutter_eas"]),
        "flutter_speed_tas": _stats(S["V_flutter_tas"]),
        "flutter_freq_hz": _stats(S["f_flutter_hz"]),
        "divergence_speed_eas": _stats(S["V_divergence_eas"]),
        "flutter_margin": _stats(S["flutter_margin"]),
        "margin": _stats([m for m, b in zip(S["margin"], bound) if not b]),
        "n_margin_negative": neg_exact,
        "prob_margin_negative": neg_exact / n,
        "prob_margin_negative_upper": (neg_exact + neg_bound) / n,
        "n_no_flutter": int(np.count_nonzero(~found)),
        "n_no_divergence": sum(v is None for v in S["V_divergence_eas"]),
        "n_margin_is_bound": int(np.count_nonzero(bound)),
    }
    if keep_samples:
        out["samples"] = S
    say(f"uq: done, {n} samples in {out['runtime_s']:.1f} s; no flutter {out['n_no_flutter']}, "
        f"P(margin<0) = {out['prob_margin_negative']:.4f}")
    return out


def _plain(p):
    if p is None:
        return None
    return {k: (np.asarray(v).tolist() if not np.isscalar(v) else float(v)) for k, v in p.items()}
