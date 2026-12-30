"""Case 18: one-at-a-time sensitivity of the flutter speed at the experimental density (M 0.603 and 0.907).
Run from the repository root: python -X utf8 validation/18_flutter_transonic_complex_experiment/input/sensitivity_tn7544.py
Writes output/sensitivity.txt.  Variants: number of modes, finer boxes, spline type, structural damping."""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "..")))
sys.path.insert(0, HERE)
import compare_tn7544 as C
from flaap.aero.gaf import AeroModel
from flaap.launcher import parse_config, resolve
from flaap.launcher.builder import build_case

VAR = [("base (report grid 10x16, 9 modes)", {}),
       ("6 modes", {"nmodes": 6}), ("4 modes", {"nmodes": 4}), ("3 modes", {"nmodes": 3}),
       ("boxes 20 x 32 (uniform)", {"surface1": ["wing", 0, 0, 0, 1.763, 1.539, 1.27, 0, 0.224, 20, 32],
                                      "span_spacing1": None, "chord_spacing1": None}),
       ("boxes 10 x 16 uniform", {"span_spacing1": None, "chord_spacing1": None}),
       ("damping 0.005", {"damping": 0.005}), ("damping 0.02", {"damping": 0.02}),
       ("spline tps", {"spline": "tps"}), ("spline ips", {"spline": "ips"})]
ONLY = sys.argv[1:]          # optional: names (substrings) of the variants to run; output goes to sensitivity_part.txt
if ONLY:
    VAR = [(n, c) for n, c in VAR if any(o in n for o in ONLY)]
L = ["% V_f [m/s] and f_f [Hz] of FLAAP at the experimental density, one change at a time", "table sensitivity",
     "variant mach V_exp V_flaap dV_pct f_flaap"]
for tag, M, Ve in (("wingC_M0p603", 0.603, 93.52), ("wingC_M0p907", 0.907, 145.32)):
    for name, ch in VAR:
        pc = parse_config(os.path.join(HERE, f"config_{tag}.txt"))
        v, _ = resolve(pc)
        for k, val in ch.items():
            if val is None:
                v.pop(k, None)
            else:
                v[k] = val
        try:
            case = build_case(v, pc.base_dir, log=lambda *_: None)
            am = AeroModel(case.mesh, case.modes, case.mach, case.bref)
            tab = am.table(np.asarray(v["k_list"], float), gust=False, keep_cp=False)
            vf, ff, _ = C.flutter_speed(case, tab, float(v["density"]), 2.2 * Ve)
            L.append(f'"{name}" {M} {Ve} {vf:.2f} {100 * (vf / Ve - 1):+.2f} {ff:.3f}')
        except Exception as e:
            L.append(f'"{name}" {M} {Ve} failed {type(e).__name__}:{str(e)[:60].replace(chr(10), " ")}')
        print(L[-1], flush=True)
L.append("end")
open(os.path.join(HERE, "..", "output", "sensitivity_part.txt" if ONLY else "sensitivity.txt"), "w", encoding="utf-8").write("\n".join(L) + "\n")
