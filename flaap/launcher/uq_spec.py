"""Keys, mode use and validation of ``model flutter``, ``mode uq`` (Monte-Carlo flutter speed / frequency under
random modal stiffness / frequency scatter; numerics in :mod:`flaap.uq`, route in
:mod:`flaap.launcher.uq_routes`).

Registered into the flutter route by :func:`register` (called from :mod:`flaap.launcher.specs`): the mode ``uq``,
its keys (limited to this mode, any other flutter mode gives CFG-KEY-003), the keys of the other modes that uq
reads too (velocities, density, altitude, damping) and :func:`uq_rules`.
"""
from __future__ import annotations

import dataclasses
import math

from ..uq import MAX_SAMPLES
from . import words_spec as W
from .diagnostics import Severity

UQ_STIFFNESS_COV = 0.02            # default scatter of the common stiffness factor (2 %)
UQ_KEYS: dict[str, tuple[str, str]] = {
    "uq_samples": (f"How many random structures to analyse (1 to {MAX_SAMPLES}, typically 100). Each one is a full "
                   "flutter solution, so the run time grows in proportion.", "int"),
    "uq_seed": ("Starting number of the random generator (0 or larger). The same seed gives the same samples, so "
                "a run can be repeated exactly.", "int"),
    "uq_stiffness_cov": ("Random spread of the whole structure's stiffness as a fraction of the nominal value "
                         "(0.02 = 2 %, typically 0.01 to 0.05); one factor applies to all modes. Use 0 to switch "
                         "it off, but then give a frequency scatter.", "float"),
    "uq_frequency_cov": ("Extra random spread of each mode's natural frequency, drawn separately per mode, as a "
                         "fraction of the nominal value (0.01 = 1 %, typically 0.01 to 0.05). 0 means none.",
                         "float"),
}
UQ_MODE_KEYS = {k: ("uq",) for k in UQ_KEYS}
UQ_DEFAULTS = {"uq_samples": 100, "uq_seed": 0, "uq_stiffness_cov": UQ_STIFFNESS_COV, "uq_frequency_cov": 0.0}

# keys of the other flutter modes that uq reads too (velocity grid, flight condition, damping)
_SHARED = ("velocities", "density", "altitude", "damping")

W.FIELD_LABELS.update({
    "uq_samples": "Number of Monte-Carlo samples", "uq_seed": "Random seed",
    "uq_stiffness_cov": "Stiffness scatter (common to all modes)", "uq_frequency_cov": "Frequency scatter (per mode)",
})
W.KEY_SYNTAX.update({
    "uq_samples": "uq_samples 100", "uq_seed": "uq_seed 1",
    "uq_stiffness_cov": "uq_stiffness_cov 0.02   # 2 % scatter of the stiffness",
    "uq_frequency_cov": "uq_frequency_cov 0.01   # 1 % scatter of each mode frequency",
})


def _f(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def uq_rules(pc, vals, rep) -> None:
    """Preflight of ``mode uq``: sample count, scatter sizes, the DLM-only restriction."""
    if vals.get("mode") != "uq":
        return

    def add(code, msg, key, hint=None, sev=Severity.ERROR):
        rep.add(code, sev, msg, field_name=key, location=pc.location(key), hint=hint)

    n = vals.get("uq_samples", UQ_DEFAULTS["uq_samples"])
    nf = _f(n)
    if nf is not None and not (1 <= nf <= MAX_SAMPLES and nf == int(nf)):
        add("CFG-RANGE-012", f"{W.label('uq_samples')} {nf:g} is out of range: it must be a whole number from 1 to "
            f"{MAX_SAMPLES}.", "uq_samples", hint=f"uq_samples 100   # 1 to {MAX_SAMPLES}")
    seed = _f(vals.get("uq_seed", 0))
    if seed is not None and seed < 0:
        add("CFG-RANGE-012", f"{W.label('uq_seed')} {seed:g} is out of range: it must be 0 or larger.", "uq_seed",
            hint="uq_seed 1")
    cov = {}
    for k in ("uq_stiffness_cov", "uq_frequency_cov"):
        c = _f(vals.get(k, UQ_DEFAULTS[k]))
        cov[k] = c
        if c is None:
            continue
        if c < 0:
            add("CFG-RANGE-012", f"{W.label(k)} {c:g} is out of range: a scatter must be 0 or larger.", k,
                hint=W.KEY_SYNTAX.get(k))
        elif c >= 1.0:
            add("CFG-RANGE-013", f"{W.label(k)} {c:g} means a scatter of {100 * c:g} %: more than 100 % of the "
                "nominal value is not a small modal scatter (typical: 0.01 to 0.05).", k, hint=W.KEY_SYNTAX.get(k),
                sev=Severity.WARNING if c < 2.0 else Severity.ERROR)
    if all(c is not None for c in cov.values()) and not any(c > 0 for c in cov.values()):
        add("CFG-REQ-002", "mode uq needs a scatter: give uq_stiffness_cov and / or uq_frequency_cov larger than 0 "
            "(with both 0 every sample is the nominal structure).", "uq_stiffness_cov",
            hint="uq_stiffness_cov 0.02")
    am = str(vals.get("aero_method", "auto")).lower()
    if am not in ("auto", "dlm"):
        add("CFG-ROUTE-003", f"mode uq uses the subsonic DLM; aero_method {am} is not offered.", "aero_method",
            hint="aero_method dlm")
    if _f(vals.get("mach", 0.0)) is not None and _f(vals.get("mach", 0.0)) >= 1.0:
        add("CFG-ROUTE-003", "mode uq uses the subsonic DLM: the Mach number must be below 1.", "mach",
            hint="mach 0.5")
    v = vals.get("velocities")
    if isinstance(v, list) and len(v) == 3:
        a, b, c = (_f(x) for x in v)
        if None not in (a, b, c) and (a <= 0 or b <= a or c < 2):
            add("CFG-VALUE-005", "velocities needs start < stop (both above 0) and a count of at least 2.",
                "velocities", hint="velocities 60, 260, 101")


def register(routes: dict) -> None:
    """Add the mode ``uq`` to the flutter route."""
    spec = routes.get("flutter")
    if spec is None or "uq" in spec.modes:
        return
    mk = dict(spec.mode_keys)
    for k in _SHARED:
        if k in mk:
            mk[k] = tuple(mk[k]) + ("uq",)
    mk.update(UQ_MODE_KEYS)
    modes = dict(spec.modes)
    modes["uq"] = ("Monte-Carlo flutter speed / frequency distribution under random modal stiffness / frequency "
                   "scatter (DLM, PK on the velocities grid per sample)")
    ess = dict(spec.essential)
    ess["uq"] = ("mach", "velocities", "altitude", "nmodes", "damping", "uq_samples", "uq_stiffness_cov",
                 "uq_frequency_cov", "uq_seed", "symmetry")
    defaults = dict(spec.defaults)
    defaults.update(UQ_DEFAULTS)
    routes["flutter"] = dataclasses.replace(
        spec, modes=modes, key_groups=tuple(spec.key_groups) + (UQ_KEYS,), defaults=defaults,
        validators=tuple(spec.validators) + (uq_rules,), mode_keys=mk, essential=ess)
