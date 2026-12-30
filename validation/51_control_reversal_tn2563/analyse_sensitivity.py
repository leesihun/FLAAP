"""One-at-a-time sensitivity of the case-51 results (output/sens_*).  Writes output/compare_sensitivity.csv.
python validation/51_control_reversal_tn2563/analyse_sensitivity.py   (after run_case.py --filter sens)"""
import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1]))
import analyse_case as A

TAGS = [None, "tip085", "tip115", "gj090", "ei090", "ea036", "ea040", "profilefit", "parallel", "fine"]
CASES = [("straight", "0.2"), ("straight", "0.4"), ("swept", "0.2"), ("swept", "0.4"), ("swept", "0.6")]


def row(tag, wing, ail, ref):
    cr = A.control_run(wing, ail, tag)
    if cr is None:
        return None
    dr = A.deriv_run(wing, ail, tag) if ail == "0.4" else None
    out = dict(variant=tag or "base", wing=wing, aileron=ail, cl_rigid=cr["cl_rigid"])
    exp = {q: v for q, v, u in ref.get((wing, "Cl_per_deg", ail), [])}
    for q in (10.0, 20.0, 30.0):
        out[f"ratio_q{int(q)}"] = float(np.interp(q, cr["q"], cr["eff"]))
        if exp:
            qe = min(exp, key=lambda x: abs(x - q))
            f = float(np.interp(qe, cr["q"], cr["eff"])) * cr["cl_rigid"]
            out[f"cl_diff_pct_q{int(q)}"] = 100 * (f - exp[qe]) / exp[qe]
    out["qR_psf"] = cr["qR"] if cr["qR"] else float("nan")
    out["qD_psf"] = cr["qD"] if cr["qD"] else float("nan")
    if dr is not None:
        eh = {q: v for q, v, u in ref.get((wing, "pb2V_per_deg", ail), [])}
        q = 30.0
        if eh:
            qe = min(eh, key=lambda x: abs(x - q))
            f = abs(np.interp(qe, dr["q"], dr["cld"]) / np.interp(qe, dr["q"], dr["clp"])) * np.pi / 180
            out["helix_diff_pct_q30"] = 100 * (f - eh[qe]) / eh[qe]
        out["clp_q30"] = float(np.interp(30.0, dr["q"], dr["clp"]))
    return out


def main():
    ref = A.load_ref()
    rows = []
    for tag in TAGS:
        for wing, ail in CASES:
            r = row(tag, wing, ail, ref)
            if r:
                rows.append(r)
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(A.OUT / "compare_sensitivity.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.5g}" if isinstance(v, float) else v) for k, v in r.items()})
    for r in rows:
        print(" ".join(f"{k}={v:.4g}" if isinstance(v, float) else f"{k}={v}" for k, v in r.items()))


if __name__ == "__main__":
    main()
