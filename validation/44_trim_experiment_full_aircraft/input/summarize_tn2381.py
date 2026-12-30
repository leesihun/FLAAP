"""Read ../output/<run>/results.txt of the TN 2381 configs and print the comparison with the experiment of NACA TN 2381
(Fig. 5, Fig. 8a; reference_tn2381.txt).  FLAAP normalises the coefficients with the area and mean geometric chord of its
first lifting surface (the wing outside the body for the body configs); they are converted here to the report's basis
S_W = 324 in2, c_W = 9.19 in.   usage: python -I summarize_tn2381.py"""
import math
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "output")
S_W = 162 * 0.0254 ** 2          # half model, m2
C_W = 9.19 * 0.0254
EXP_DCMA_H = {"LF": -0.0094, "LM": -0.0095, "LR": -0.0103, "CF": -0.0130, "CM": -0.0138, "CR": -0.0136,
              "UF": -0.0163, "UM": -0.0181, "UR": -0.0201}          # Fig. 8a, per degree, read from figure +-0.0005
L_OVER_C = {"LF": 1.66, "LM": 1.82, "LR": 1.98, "CF": 2.07, "CM": 2.24, "CR": 2.40, "UF": 2.42, "UM": 2.58, "UR": 2.75}


def read(name):
    d = {}
    for ln in open(os.path.join(OUT, name, "results.txt"), encoding="utf8"):
        m = re.match(r"summary\.(s_ref|c_ref|derivatives_rigid\.CL_alpha|derivatives_rigid\.Cm_alpha)\s+(\S+)", ln)
        if m:
            d[m.group(1)] = float(m.group(2))
    sc, cc = d["s_ref"] / S_W, d["c_ref"] / C_W
    return d["derivatives_rigid.CL_alpha"] * sc * math.pi / 180, d["derivatives_rigid.Cm_alpha"] * sc * cc * math.pi / 180


if __name__ == "__main__":
    cl, cm = {}, {}
    for n in ["W", "WF"] + ["WFH_" + p for p in L_OVER_C]:
        cl[n], cm[n] = read(n)
        print(f"{n:8s} CL_alpha {cl[n]:.4f} /deg   Cm_alpha {cm[n]:+.5f} /deg   static margin {-cm[n] / cl[n]:.3f} c")
    print("tail contribution (WFH - WF), per degree; eps_a = 1 - |dCm_a_H| / (0.054 * S_H/S_W * l/c)")
    for p, l in L_OVER_C.items():
        d = cm["WFH_" + p] - cm["WF"]
        e = EXP_DCMA_H[p]
        print(f"  {p}  FLAAP {d:+.5f}  experiment {e:+.4f}  difference {100 * (d / e - 1):+.0f} %   dCL_a_H {cl['WFH_' + p] - cl['WF']:.4f}"
              f"   downwash FLAAP {1 - abs(d) / (0.054 * 0.2 * l):.2f}  experiment {1 - abs(e) / (0.054 * 0.2 * l):.2f}")
    for n in ("WFH_LM_tail1div", "WFH_LM_tail3div"):
        a, b = read(n)
        print(f"{n}: CL_alpha {a:.4f}  Cm_alpha {b:+.5f}  dCm_a_H {b - cm['WF']:+.5f}")
