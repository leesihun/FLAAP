"""Uncertainty propagation of flutter margin: consistency checks of flaap.uq on the Goland wing.

Run:  python validation/91_uq/uq_consistency.py        (about a minute; one BLAS thread recommended)

These are CONSISTENCY checks (analytic scaling, first-order propagation, zero-perturbation identity).  There is
no experimental and no other-code reference for uncertainty propagation here; nothing below is a validation
against measurement.

 a) global stiffness scale (1 + d), mass fixed: V_F scales with sqrt(1 + d) (frequencies scale sqrt(1 + d),
    k unchanged), tolerance 0.5 %;
 b) zero perturbation: std 0 and the Goland pin of configs/flutter/ex1/config_goland_pk.txt
    (V_F = 153.2855 m/s TAS, 11.24785 Hz at sea level; solver numbers are not changed);
 c) MC mean / std of V_F for a 2 % lognormal global stiffness scale vs first-order propagation (V_F ~ sqrt(s)),
    n = 200, fixed seed, tolerance 5 %.

Layout note: the validation/_layout.py registry (CASES / FILE_CASE) of the other cases is not present in this
working tree, so this script writes its log next to itself (validation/91_uq/output/uq_consistency.log).  When
_layout.py is restored register case "uq" and the log name "uq_consistency.log" there.
"""
from __future__ import annotations

import sys
import time
import warnings
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
warnings.simplefilter("ignore")

from flaap.margin import FlutterMarginAnalyzer                                        # noqa: E402
from flaap.uq import (frequency_sampler, global_stiffness_sampler, monte_carlo_margin,    # noqa: E402
                      scale_modal)

CFG = ROOT / "configs" / "flutter" / "ex1" / "config_goland_pk.txt"
PIN_V, PIN_F = 153.2855, 11.24785            # m/s TAS, Hz (Goland, DLM + PK, sea level, config_goland_pk.txt)
LOG_NAME = "uq_consistency.log"
SEED = 0                                       # fixed in advance, not tuned

# the config's PK grid linspace(60, 260, 101) m/s at sea level, expressed through the analyzer's envelope sweep
ENV = [(0.0, 0.0, 260.0)]
SWEEP = dict(factor=1.0, vmax_factor=1.0, npts=101, vmin_fraction=60.0 / 260.0)

_lines: list[str] = []


def out(s: str = ""):
    print(s, flush=True)
    _lines.append(s)


def vf(an, modal, env=ENV, **kw):
    r = an.evaluate(env, modal, **{**SWEEP, **kw})
    return r["per_point"][0]["V_flutter_tas"], r["per_point"][0]["f_flutter_hz"], r


def main():
    t_all = time.perf_counter()
    out("Uncertainty propagation of flutter margin: consistency checks (flaap.uq, Goland wing, DLM + PK)")
    out("Reference level: NONE (no experiment and no other-code reference exists for UQ); consistency only.")
    out(f"config: {CFG.relative_to(ROOT).as_posix()}   sweep: V = linspace(60, 260, 101) m/s, sea level, M = 0")
    an = FlutterMarginAnalyzer.from_config(CFG, log=None)
    base = an.case.modal
    out(f"modes (Hz): {np.round(base.freq_hz, 4).tolist()}   built in {time.perf_counter() - t_all:.1f} s")
    ok_all = True

    # ------------------------------------------------------------------ route-style reference of the config
    from flaap.aero.gaf import AeroModel
    from flaap.flutter import identify, pk_method
    c = an.case
    tab = AeroModel(c.mesh, c.modes, 0.0, c.bref).table(an.kvals, gust=False, keep_cp=False)
    rr = pk_method(c.M, c.K, tab, 1.225, np.linspace(60.0, 260.0, 101), C=c.C())
    identify(rr)
    crit = rr.critical()
    out(f"\nroute-style PK of the config (flutter.pk_method): V_F = {crit.velocity:.4f} m/s, "
        f"f = {crit.freq_hz:.5f} Hz")

    # ---------------------------------------------------------------------------- b) zero perturbation
    out("\n[b] zero perturbation: Goland pin")
    v0, f0, r0 = vf(an, base)
    dv = abs(v0 - PIN_V) / PIN_V
    df = abs(f0 - PIN_F) / PIN_F
    ok_pin = dv < 1e-5 and df < 1e-5
    out(f"  analyzer nominal   V_F = {v0:.4f} m/s (pin {PIN_V}),  f = {f0:.5f} Hz (pin {PIN_F})  "
        f"rel.diff {dv:.2e} / {df:.2e}")
    nom = scale_modal(base)                                   # identity scaling must not change anything
    mc0 = monte_carlo_margin(an, ENV, base, lambda rng: scale_modal(base), n=5, seed=SEED, **SWEEP)
    s0 = mc0["flutter_speed_tas"]
    v_all = np.array(mc0["samples"]["V_flutter_tas"])
    ok_zero = (s0["std"] == 0.0 or s0["std"] < 1e-9) and np.allclose(v_all, v0, rtol=0, atol=1e-9)
    out(f"  MC with zero perturbation (n=5): mean {s0['mean']:.4f}  std {s0['std']:.3e}  "
        f"(expected std 0; nominal-identical samples: {np.allclose(v_all, v0, rtol=0, atol=1e-9)})")
    zf = frequency_sampler(base, rel_std=0.0)
    zg = global_stiffness_sampler(base, rel_std=0.0)
    mcz = [monte_carlo_margin(an, ENV, base, p, n=3, seed=SEED, **SWEEP)["flutter_speed_tas"]["std"]
           for p in (zf, zg)]
    ok_zero = ok_zero and all(s < 1e-9 for s in mcz)
    out(f"  zero rel_std samplers (frequency / global stiffness): std = {mcz[0]:.3e} / {mcz[1]:.3e}")
    ok_b = ok_pin and ok_zero
    out(f"  [b] {'PASS' if ok_b else 'FAIL'} (pin within 1e-5 relative, std 0)")
    ok_all &= ok_b

    # ------------------------------------------------------------------- a) analytic sqrt(1 + d) scaling
    out("\n[a] global stiffness scale (1 + d), mass fixed: V_F ratio vs sqrt(1 + d)")
    out(f"  {'d':>7s} {'V_F fixed grid':>15s} {'ratio':>9s} {'sqrt(1+d)':>10s} {'err %':>8s} "
        f"{'V_F scaled grid':>16s} {'err %':>8s} {'f ratio':>9s}")
    worst_fixed = worst_scaled = 0.0
    for d in (-0.10, -0.05, -0.02, 0.02, 0.05, 0.10, 0.20):
        s = 1.0 + d
        m = scale_modal(base, stiffness=s)
        v, f, _ = vf(an, m)                                    # same grid as the pin (the realistic check)
        e = v / v0 / np.sqrt(s) - 1.0
        # same fractions of the sweep scaled with sqrt(s): removes the grid-interpolation effect, V_F scales exactly
        v2, f2, _ = vf(an, m, env=[(0.0, 0.0, 260.0 * np.sqrt(s))])
        e2 = v2 / v0 / np.sqrt(s) - 1.0
        worst_fixed = max(worst_fixed, abs(e))
        worst_scaled = max(worst_scaled, abs(e2))
        out(f"  {d:+7.2f} {v:15.4f} {v / v0:9.5f} {np.sqrt(s):10.5f} {100 * e:8.4f} {v2:16.4f} "
            f"{100 * e2:8.4f} {f2 / f0:9.5f}")
    ok_a = worst_fixed < 0.005
    out(f"  worst error: fixed grid {100 * worst_fixed:.4f} %   scaled grid {100 * worst_scaled:.5f} %   "
        f"(tolerance 0.5 % on the fixed grid)")
    out(f"  [a] {'PASS' if ok_a else 'FAIL'}")
    ok_all &= ok_a

    # ------------------------------------------------------ c) MC vs first-order propagation, 2 % lognormal
    out("\n[c] MC (n = 200, seed %d) vs first-order propagation, 2 %% lognormal global stiffness scale" % SEED)
    sd = 0.02
    n = 200
    t0 = time.perf_counter()
    mc = monte_carlo_margin(an, ENV, base, global_stiffness_sampler(base, sd, "lognormal"), n=n, seed=SEED,
                            log=lambda m: out("  " + m) if "done" in m else None, **SWEEP)
    t_mc = time.perf_counter() - t0
    st = mc["flutter_speed_tas"]
    mean_fo, std_fo = v0, v0 * sd / 2.0           # V = V0 sqrt(s):  dV/ds = V0/2,  s ~ mean 1, std sd
    mean_so = v0 * (1.0 - sd ** 2 / 8.0)          # second-order mean of sqrt(s), lognormal mean-1: E[sqrt s] = (1+sd^2)^(-1/8)
    mean_ex = v0 * (1.0 + sd ** 2) ** (-1.0 / 8.0)
    se_std = 1.0 / np.sqrt(2.0 * (n - 1))
    em = st["mean"] / mean_fo - 1.0
    es = st["std"] / std_fo - 1.0
    out(f"  samples with flutter {st['n']}/{n}; no flutter {mc['n_no_flutter']}; runtime {t_mc:.1f} s")
    out(f"  MC mean V_F = {st['mean']:.4f}  first-order {mean_fo:.4f}  (exact E[V0 sqrt s] = {mean_ex:.4f})  "
        f"diff {100 * em:+.4f} %")
    out(f"  MC std  V_F = {st['std']:.4f}  first-order {std_fo:.4f}                        diff {100 * es:+.3f} %")
    out(f"  percentiles p1/p5/p50/p95/p99 = " + " / ".join(f"{st[k]:.3f}" for k in ("p1", "p5", "p50", "p95", "p99")))
    out(f"  note: the sampling error of a std at n = {n} is about {100 * se_std:.1f} % (1 sigma), so a 5 % "
        "tolerance is a ~1 sigma test of the sampling, not only of the solver")
    sk = np.array([p["stiffness_scale"] for p in mc["samples"]["params"]])
    vs = np.array(mc["samples"]["V_flutter_tas"])
    # sample-wise comparison: removes the sampling noise, tests the solver propagation on the drawn factors
    dev = np.abs(vs / (v0 * np.sqrt(sk)) - 1.0)
    fo_real = v0 * np.std(np.sqrt(sk), ddof=1)
    out(f"  drawn stiffness factors: mean {sk.mean():.5f}, std {sk.std(ddof=1):.5f} (target 1, {sd})")
    out(f"  sample-wise V_F / (V0 sqrt(s_i)) - 1: max |dev| = {100 * dev.max():.4f} %, "
        f"MC std {st['std']:.4f} vs V0 std(sqrt s_i) {fo_real:.4f} ({100 * (st['std'] / fo_real - 1):+.3f} %)")
    ok_c = abs(em) < 0.05 and abs(es) < 0.05
    out(f"  [c] {'PASS' if ok_c else 'FAIL'} (mean and std within 5 % of first-order, seed {SEED})")
    ok_all &= ok_c

    # cap / determinism sanity (cheap, not part of a-c)
    out("\n[extra] interface checks")
    try:
        monte_carlo_margin(an, ENV, base, zf, n=2001, seed=SEED, **SWEEP)
        cap = False
    except ValueError:
        cap = True
    mc2 = monte_carlo_margin(an, ENV, base, global_stiffness_sampler(base, sd, "lognormal"), n=10, seed=SEED, **SWEEP)
    mc3 = monte_carlo_margin(an, ENV, base, global_stiffness_sampler(base, sd, "lognormal"), n=10, seed=SEED, **SWEEP)
    det = mc2["samples"]["V_flutter_tas"] == mc3["samples"]["V_flutter_tas"]
    first10 = np.allclose(mc2["samples"]["V_flutter_tas"], vs[:10], rtol=0, atol=1e-9)
    out(f"  n = 2001 rejected: {cap};  same seed gives identical samples: {det};  first 10 of the n=200 run "
        f"reproduced: {first10}")
    ok_all &= cap and det and first10

    out(f"\nOVERALL {'PASS' if ok_all else 'FAIL'}   total runtime {time.perf_counter() - t_all:.1f} s")
    d = HERE / "output"
    d.mkdir(exist_ok=True)
    (d / LOG_NAME).write_text("\n".join(_lines) + "\n", encoding="utf-8")
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
