"""Rotor-aerodynamics option grid on NASA TN D-1807 (46 sting-mounted points): V_f error and derivative ratios.

Cross-check of the whirl rotor-aerodynamics options (README of this case).  Uses 80_.../input/run_tnd1807.py unchanged (variant A: route-style
constant rpm, collective beta + 4.7; derivatives at the test point).
    python -X utf8 validation/81_whirl_proprotor_tp1047/input/aero_grid_tnd1807.py --jobs 4 [--sets s0,s1,..]
"""
import argparse
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "80_whirl_forward_prop_tnd1807" / "input"))
import run_tnd1807 as T  # noqa: E402

SETS = {
    "s0_strip": {},
    "s1_lag": {"rotor_aero": "theodorsen_lag"},
    "s2_AR": {"rotor_lift_slope_correction": "aspect_ratio"},
    "s3_lag_AR": {"rotor_aero": "theodorsen_lag", "rotor_lift_slope_correction": "aspect_ratio"},
    "s4_phase": {"rotor_unsteady": "theodorsen_phase"},
    "s5_phase_AR": {"rotor_unsteady": "theodorsen_phase", "rotor_lift_slope_correction": "aspect_ratio"},
    "s6_AR_momentum": {"rotor_lift_slope_correction": "aspect_ratio", "rotor_inflow": "momentum"},
    "s7_lag_AR_momentum": {"rotor_aero": "theodorsen_lag", "rotor_lift_slope_correction": "aspect_ratio",
                           "rotor_inflow": "momentum"},
    "s8_lag_momentum": {"rotor_aero": "theodorsen_lag", "rotor_inflow": "momentum"},
}


def one(args):
    p, key = args
    ex = SETS[key]
    b = float(p["beta_deg"])
    cA = b + T.ZERO_LIFT_OFFSET
    (V, f), _ = T.sweep_const_rpm(p, cA, ex)
    d = T.derivs(p, cA, ex)
    return int(p["id"]), V, f, d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--sets", default="")
    a = ap.parse_args()
    pts = [p for p in T.POINTS if p["mount"] == "sting"]
    keys = [k for k in SETS if not a.sets or k.split("_")[0] in a.sets.split(",")]
    for key in keys:
        with ProcessPoolExecutor(max_workers=a.jobs) as ex:
            res = list(ex.map(one, [(p, key) for p in pts]))
        eV, ef, rm, rn = [], [], [], []
        for (i, V, f, d), p in zip(res, pts):
            Vt, ft = float(p["Vf_ms"]), float(p["ff_cps"])
            if np.isfinite(V):
                eV.append(100 * (V - Vt) / Vt)
                ef.append(100 * (f - ft) / ft)
            ct = T.fig11(float(p["beta_deg"]), float(p["l0_over_R"]))
            rm.append(d[0] / ct[0])
            rn.append(d[1] / ct[1])
        eV, ef = np.array(eV), np.array(ef)
        print(f"{key:20s} n={len(eV):2d}  V_f mean {eV.mean():+6.1f} % (min {eV.min():+6.1f} max {eV.max():+6.1f}) "
              f"mean|e| {np.abs(eV).mean():5.1f}  f mean {ef.mean():+5.1f} %   "
              f"C*mt ratio {np.mean(rm):.2f}  |C*nt| ratio {np.mean(rn):.2f}", flush=True)


if __name__ == "__main__":
    main()
