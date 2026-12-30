"""Route ``flutter`` / mode ``uq``: Monte-Carlo flutter speed and frequency distribution under random modal
stiffness / frequency scatter (config keys in :mod:`flaap.launcher.uq_spec`, numerics in :mod:`flaap.uq`).

Every sample is a perturbed modal model (generalized stiffness scaled per mode, mass fixed) whose PK flutter solution
is found on the config's ``velocities`` grid at the config's density with the DLM of the case.  The route drives
:class:`flaap.margin.FlutterMarginAnalyzer` with one envelope point that reproduces that grid exactly (altitude of the
density, equivalent speed ``vmax sqrt(rho / rho0)``, ``factor = vmax_factor = 1``), so the nominal result equals the
mode ``pk`` result of the same config.

Result keys (results.txt): ``uq_n_samples``, ``uq_n_flutter`` (samples with a flutter point below the highest
speed), ``uq_n_stable`` (samples without one), ``flutter_speed_nominal`` / ``flutter_freq_nominal``,
``flutter_speed_{mean,std,min,max,p05,p50,p95}`` and ``flutter_freq_{mean,std}`` over the samples with flutter
(TAS [m/s], Hz).  Samples table: ``uq_samples.txt``; figure ``figures/uq_flutter_speed.png``.
"""
from __future__ import annotations

import math

import numpy as np

from ..atmosphere import altitude_from_density, isa
from ..errors import InputError
from ..margin import RHO0, FlutterMarginAnalyzer
from ..uq import MAX_SAMPLES, combined_sampler, monte_carlo_margin
from . import runner as R
from .builder import build_case, density, velocity_range
from .uq_spec import UQ_STIFFNESS_COV


def _stat(st: dict, key: str):
    v = st.get(key)
    return None if v is None else R._num(v)


def uq_setup(v: dict):
    """(n, seed, stiffness_cov, frequency_cov) of the resolved values, input-checked."""
    try:
        n = int(float(v.get("uq_samples", 100)))
        seed = int(float(v.get("uq_seed", 0)))
        sc = float(UQ_STIFFNESS_COV if v.get("uq_stiffness_cov") is None else v["uq_stiffness_cov"])
        fc = float(v.get("uq_frequency_cov") or 0.0)
    except (TypeError, ValueError) as exc:
        raise InputError(f"the Monte-Carlo settings must be numbers ({exc}).", field_name="uq_samples") from exc
    if not 1 <= n <= MAX_SAMPLES:
        raise InputError(f"Number of Monte-Carlo samples {n} is out of range: it must be from 1 to {MAX_SAMPLES}.",
                         field_name="uq_samples", hint=f"uq_samples 100   # 1 to {MAX_SAMPLES}")
    for key, c in (("uq_stiffness_cov", sc), ("uq_frequency_cov", fc)):
        if not (0.0 <= c < 2.0 and math.isfinite(c)):
            raise InputError(f"{key} {c:g} is out of range: a scatter must be 0 or larger and below 2.",
                             field_name=key, hint=f"{key} 0.02")
    if sc <= 0.0 and fc <= 0.0:
        raise InputError("mode uq needs a scatter: give uq_stiffness_cov and / or uq_frequency_cov larger than 0.",
                         field_name="uq_stiffness_cov", hint="uq_stiffness_cov 0.02")
    return n, seed, sc, fc


def route_uq(out, v, base):
    n, seed, sc, fc = uq_setup(v)
    case = build_case(v, base)
    R.write_modes(out, case)
    rho = float(density(v))
    V = velocity_range(v)
    vmin, vmax = float(V.min()), float(V.max())
    try:
        an = FlutterMarginAnalyzer(case, log=None)
    except ValueError as exc:
        raise InputError(str(exc), field_name="aero_method", hint="aero_method dlm") from exc
    alt = altitude_from_density(rho)
    sig = math.sqrt(float(isa(alt).density) / RHO0)
    env = [(alt, float(case.mach), vmax * sig)]
    kw = dict(factor=1.0, vmax_factor=1.0, npts=int(V.size), vmin_fraction=vmin / vmax)
    base_modal = case.modal
    perturb = combined_sampler(base_modal, sc, fc)
    out.summary.update({"density": rho, "uq_n_samples": n, "uq_seed": seed, "uq_stiffness_cov": sc,
                        "uq_frequency_cov": fc, "uq_distribution": "lognormal (mean 1)",
                        "velocity_range": [R._num(vmin), R._num(vmax), int(V.size)]})
    out.stage("Monte-Carlo samples")
    out.progress(0, n, "samples")
    state = {"done": 0}

    def log(msg):                                  # monte_carlo_margin reports every tenth sample
        out.log("  " + msg)
        try:
            state["done"] = int(msg.split()[1].split("/")[0])
            out.progress(state["done"], n, "samples")
        except (IndexError, ValueError):
            pass

    r = monte_carlo_margin(an, env, base_modal, perturb, n=n, seed=seed, log=log, **kw)
    nom = r["nominal"]["per_point"][0]
    S = r["samples"]
    fs, ff = r["flutter_speed_tas"], r["flutter_freq_hz"]
    n_flutter = n - r["n_no_flutter"]
    out.summary.update({
        "uq_n_flutter": n_flutter, "uq_n_stable": r["n_no_flutter"],
        "flutter_speed_nominal": _stat({"x": nom["V_flutter_tas"]}, "x"),
        "flutter_freq_nominal": _stat({"x": nom["f_flutter_hz"]}, "x"),
        "flutter_speed_mean": _stat(fs, "mean"), "flutter_speed_std": _stat(fs, "std"),
        "flutter_speed_min": _stat(fs, "min"), "flutter_speed_max": _stat(fs, "max"),
        "flutter_speed_p05": _stat(fs, "p5"), "flutter_speed_p50": _stat(fs, "p50"),
        "flutter_speed_p95": _stat(fs, "p95"),
        "flutter_freq_mean": _stat(ff, "mean"), "flutter_freq_std": _stat(ff, "std"),
        "uq_n_divergence": r["divergence_speed_eas"]["n"],
        "uq_runtime_s": R._num(r["runtime_s"]),
        "uq_note": ("flutter_speed_* / flutter_freq_* are statistics of the samples that flutter below the highest "
                    "analysed speed (uq_n_flutter of uq_n_samples); samples without flutter (uq_n_stable) are not "
                    "in them, so with uq_n_stable > 0 the statistics are biased towards low speeds. Only the modal "
                    "stiffness / frequency scatter is modelled: mode shapes, damping and aerodynamics are nominal."),
    })
    if nom["V_flutter_tas"] is None:
        out.summary["warnings"] = ["the nominal structure has no flutter below the highest analysed speed "
                                   f"({vmax:g} m/s); raise the upper velocity"]
    if r["divergence_speed_eas"]["n"]:
        dv = r["divergence_speed_eas"]
        out.summary["divergence_speed_eas_mean"] = _stat(dv, "mean")
        out.summary["divergence_speed_eas_std"] = _stat(dv, "std")
    out.log(f"uq: nominal flutter {nom['V_flutter_tas']} m/s / {nom['f_flutter_hz']} Hz; {n_flutter} of {n} samples "
            f"flutter, mean {fs['mean']} std {fs['std']} m/s")

    names = [f"mode{i + 1}" for i in range(base_modal.nmodes)]
    rows = []
    for i in range(n):
        p = S["params"][i] or {}
        row = {"sample": i + 1, "stiffness_scale": R._num(p.get("stiffness_scale", 1.0)),
               "flutter_found": bool(S["flutter_found"][i]),
               "flutter_speed": None if S["V_flutter_tas"][i] is None else R._num(S["V_flutter_tas"][i]),
               "flutter_freq_hz": None if S["f_flutter_hz"][i] is None else R._num(S["f_flutter_hz"][i]),
               "divergence_speed_eas": None if S["V_divergence_eas"][i] is None
               else R._num(S["V_divergence_eas"][i])}
        fscale = p.get("freq_scale") or [1.0] * len(names)
        for j, nm in enumerate(names):
            row[f"freq_scale_{j + 1}"] = R._num(fscale[j])
        rows.append(row)
    out.data("uq_samples", {"n_samples": n, "seed": seed, "uq_stiffness_cov": sc, "uq_frequency_cov": fc,
                            "density": rho, "samples": rows}, "uq_samples",
             "Monte-Carlo flutter samples (speeds = TAS at the config density)")
    if v.get("plots", True):
        out.stage("Figures")
        _plot(out, S, nom, fs, n, sc, fc)


def _plot(out, S, nom, fs, n, sc, fc):
    plt = R._plt()
    vs = np.array([x for x in S["V_flutter_tas"] if x is not None], float)
    fq = np.array([x for x in S["f_flutter_hz"] if x is not None], float)
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.0))
    if vs.size:
        ax[0].hist(vs, bins=max(5, min(25, int(math.sqrt(vs.size) * 1.5))), color="0.65", edgecolor="0.3")
        if nom["V_flutter_tas"] is not None:
            ax[0].axvline(nom["V_flutter_tas"], color="C3", lw=1.8, label=f"nominal {nom['V_flutter_tas']:.2f}")
        ax[0].axvline(fs["mean"], color="C0", lw=1.4, ls="--", label=f"mean {fs['mean']:.2f}")
        for q in ("p5", "p95"):
            ax[0].axvline(fs[q], color="C2", lw=1.2, ls=":", label=f"{q.replace('p', 'P')} {fs[q]:.2f}")
        ax[0].legend(fontsize=8)
        ax[1].plot(vs, fq, "o", ms=4, color="C0", alpha=0.7)
        if nom["V_flutter_tas"] is not None:
            ax[1].plot([nom["V_flutter_tas"]], [nom["f_flutter_hz"]], "s", color="C3", ms=8, label="nominal")
            ax[1].legend(fontsize=8)
    else:
        for a in ax:
            a.text(0.5, 0.5, "no sample flutters below the highest speed", ha="center", va="center",
                   transform=a.transAxes)
    ax[0].set_xlabel("flutter speed [m/s]")
    ax[0].set_ylabel("samples")
    ax[0].set_title(f"flutter speed, {vs.size} of {n} samples")
    ax[1].set_xlabel("flutter speed [m/s]")
    ax[1].set_ylabel("flutter frequency [Hz]")
    ax[1].set_title(f"stiffness scatter {100 * sc:g} %, frequency scatter {100 * fc:g} %")
    for a in ax:
        a.grid(alpha=0.3)
    fig.tight_layout()
    out.savefig(fig, "uq_flutter_speed.png", "Monte-Carlo flutter speed distribution")
