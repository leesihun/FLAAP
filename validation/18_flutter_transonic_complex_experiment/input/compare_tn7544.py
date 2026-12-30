"""Case 18: compare FLAAP with NASA TN D-7544 wing C (Table III) and with the report's own DLM (Fig. 9).

For each experimental Mach number the GAF table of config_wingC_M*.txt is computed here (same code as the run) and
the PK flutter speed is found twice:
  * at the experimental test-medium density (V_f, f_f compared with V_exp, f_exp), and
  * at the matched point of the report: the density at which the flutter speed equals the experimental speed
    (mass ratio mu = 23.0 / rho from Table III: mu * rho = const; flutter-speed index V / (b 2 pi f2 sqrt(mu))).
Run from the repository root:  python -X utf8 validation/18_flutter_transonic_complex_experiment/input/compare_tn7544.py
Writes output/comparison.txt (key value + table grammar).
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, REPO)
from flaap.aero.gaf import AeroModel  # noqa: E402
from flaap.flutter import pk_method  # noqa: E402
from flaap.io.results_txt import parse_txt  # noqa: E402
from flaap.launcher import parse_config, resolve  # noqa: E402
from flaap.launcher.builder import build_case  # noqa: E402

B, F2 = 0.596, 16.4
MU_RHO = 23.03          # kg/m3: mu * rho of Table III (11.60 x 1.985 = 23.03, 43.78 x 0.526 = 23.03)


def flutter_speed(case, tab, rho, vmax):
    """lowest speed at which any branch crosses g = 0 upward (linear interpolation) and its frequency"""
    V = np.linspace(0.3 * vmax, vmax, 71)
    r = pk_method(case.M, case.K, tab, rho, V, C=case.C(), tol=1e-8, maxit=120)
    best = (np.inf, np.nan, 0)
    for b in range(r.g.shape[1]):
        g, f = r.g[:, b], r.freq[:, b]
        ok = np.isfinite(g) & r.converged[:, b]
        for i in range(len(V) - 1):
            if ok[i] and ok[i + 1] and g[i] < 0 <= g[i + 1] and abs(g[i + 1] - g[i]) < 1.0:
                t = -g[i] / (g[i + 1] - g[i])
                v = V[i] + t * (V[i + 1] - V[i])
                if v < best[0]:
                    best = (v, f[i] + t * (f[i + 1] - f[i]), b + 1)
                break
    return best


def main():
    tabs = parse_txt(open(os.path.join(HERE, "reference_tn_d7544.txt"), encoding="utf-8").read())["tables"]
    t = tabs["experiment"]
    ex = {c: [r[i] for r in t["rows"]] for i, c in enumerate(t["columns"])}
    rows = []
    for k, M in enumerate(ex["mach"]):
        tag = f"wingC_M{M:.3f}".replace(".", "p")
        pc = parse_config(os.path.join(HERE, f"config_{tag}.txt"))
        v, _ = resolve(pc)
        case = build_case(v, pc.base_dir, log=lambda *_: None)
        am = AeroModel(case.mesh, case.modes, case.mach, case.bref)
        tab = am.table(np.asarray(v["k_list"], float), gust=False, keep_cp=False)
        Ve, fe, rho = ex["V_ms"][k], ex["f_hz"][k], ex["rho_kgm3"][k]
        Vf, ff, br = flutter_speed(case, tab, rho, 2.2 * Ve)
        # matched point: bisection on the density (V_f decreases with density)
        lo, hi = 0.3 * rho, 6.0 * rho
        for _ in range(40):
            mid = np.sqrt(lo * hi)
            vm = flutter_speed(case, tab, mid, 2.2 * Ve)[0]
            if not np.isfinite(vm) or vm > Ve:
                lo = mid
            else:
                hi = mid
        rm = np.sqrt(lo * hi)
        vm, fm, _ = flutter_speed(case, tab, rm, 2.2 * Ve)
        mu_m = MU_RHO / rm
        vi_m = Ve / (B * 2 * np.pi * F2 * np.sqrt(mu_m))
        rows.append((M, Ve, Vf, 100 * (Vf / Ve - 1), fe, ff, 100 * (ff / fe - 1), rm, rho, 100 * (rm / rho - 1),
                     ex["mu"][k], mu_m, ex["v_index"][k], vi_m, fm / F2, ex["f_over_f2"][k], br))
        print(rows[-1], flush=True)
    L = ["% FLAAP vs NASA TN D-7544 wing C: flutter at the experimental density and at the matched point",
         "% V_f, f_f: flutter speed / frequency of the PK method at the experimental Freon density",
         "% rho_match: density at which FLAAP flutters at the experimental speed (report's matched-point method)",
         "% mu = 23.03 / rho (Table III), v_index = V / (b 2 pi f2 sqrt(mu)), b = 0.596 m, f2 = 16.4 Hz",
         "table comparison",
         "mach V_exp V_flaap dV_pct f_exp f_flaap df_pct rho_match rho_exp drho_pct mu_exp mu_flaap vindex_exp "
         "vindex_flaap f_f2_flaap f_f2_exp branch"]
    for r in rows:
        L.append(" ".join(f"{x:.5g}" if isinstance(x, float) else str(x) for x in r))
    L += ["end", "",
          "% report's own DLM (Fig. 9, read off the figure, matched point) for the same Mach numbers: see "
          "reference_tn_d7544.txt table report_dlm_fig9"]
    os.makedirs(os.path.join(HERE, "..", "output"), exist_ok=True)
    open(os.path.join(HERE, "..", "output", "comparison.txt"), "w", encoding="utf-8").write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
