"""Case 16 (second configuration): FLAAP PK flutter of the GAFA deck vs ZAERO gafa.out (frequency-domain table).

Run from the repository root:
  python -X utf8 validation/16_flutter_transonic_complex_f16/input/compare_gafa.py [run_dir_name]   (default gafa_m09_fins)
FLAAP branch b = ZAERO mode b + 1 (ZAERO mode 1 is the roll rigid-body mode, which FLAAP does not carry).
Writes output/comparison_<run>.txt
"""
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, REPO)
from flaap.io.results_txt import parse_txt  # noqa: E402

KG = 1.0687e7                    # kg/m3 per slinch/in3


def zaero(name):
    t = parse_txt(open(os.path.join(HERE, "reference_gafa_zaero_vgf.txt"), encoding="utf-8").read())["tables"][name]
    d = {}
    for r in t["rows"]:
        d.setdefault(int(r[0]), []).append((r[1] * KG, r[2], r[3]))
    return {m: np.array(v) for m, v in d.items()}


def flaap(run, cfg):
    s = [x for x in open(os.path.join(HERE, cfg), encoding="utf-8").read().splitlines() if x.startswith("sweep_pairs")][0]
    v = [float(x) for x in s.split(None, 1)[1].split(",")]
    rho = np.array(v[1::2])
    p = parse_txt(open(os.path.join(HERE, "..", "output", run, "flutter_pk.txt"), encoding="utf-8").read())["tables"]
    br = {}
    for k, t in p.items():
        m = re.fullmatch(r"branch\.(\d+)", k)
        if m:
            c = t["columns"]
            br[int(m.group(1))] = (np.array([r[c.index("g")] for r in t["rows"]], float),
                                   np.array([r[c.index("freq_hz")] for r in t["rows"]], float))
    return rho, br


def main(run, cfg="config_gafa_m09_pk.txt"):
    ref = zaero("fd")
    ss = zaero("ss")
    rho, br = flaap(run, cfg)
    o = np.argsort(rho)
    L = [f"% {run}: FLAAP (PK, g_struct 0.04) vs ZAERO gafa.out frequency-domain table, M 0.9, V 306.25 m/s, 13 densities",
         "% g_flaap is interpolated in density; hump = largest g of the branch that crosses zero upward",
         "table per_mode", "mode_zaero branch rms_dg max_abs_dg rms_df_pct max_abs_df_pct"]
    sumg = []
    for m in range(2, 29):
        b = m - 1
        if b not in br or m not in ref:
            continue
        g, f = br[b]
        gi = np.interp(ref[m][:, 0], rho[o], g[o])
        fi = np.interp(ref[m][:, 0], rho[o], f[o])
        dg = gi - ref[m][:, 1]
        df = 100 * (fi / np.where(ref[m][:, 2] > 0, ref[m][:, 2], np.nan) - 1)
        sumg.append(dg)
        if not np.isfinite(dg).any():
            continue
        L.append(f"{m} {b} {np.sqrt(np.nanmean(dg ** 2)):.4f} {np.nanmax(abs(dg)):.4f} "
                 f"{np.sqrt(np.nanmean(df ** 2)):.3f} {np.nanmax(abs(df)):.3f}")
    L.append("end")
    ok = np.concatenate([x[np.isfinite(x)] for x in sumg[:12]])
    L += [f"modes_2_13_rms_dg {np.sqrt(np.mean(ok ** 2)):.4f}", f"modes_2_13_max_abs_dg {np.max(abs(ok)):.4f}",
          "% branch labels of the higher modes differ between the codes (roots cross); the next block matches every "
          "ZAERO root (f < 40 Hz) to the FLAAP root of nearest frequency at the same density instead", ""]
    dg2, df2 = [], []
    for i, r0 in enumerate(ref[2][:, 0]):
        ip = int(np.argmin(abs(rho - r0)))
        if abs(rho[ip] / r0 - 1) > 3e-3:
            continue
        fl = np.array([(br[b][1][ip], br[b][0][ip]) for b in br if np.isfinite(br[b][1][ip]) and br[b][1][ip] > 1])
        for m in range(2, 29):
            zf, zg = ref[m][i][2], ref[m][i][1]
            if zf < 1 or zf > 40:
                continue
            j = int(np.argmin(abs(fl[:, 0] - zf)))
            dg2.append(fl[j, 1] - zg)
            df2.append(100 * (fl[j, 0] / zf - 1))
    dg2, df2 = np.array(dg2), np.array(df2)
    L += ["table nearest_frequency_match", "n_roots median_abs_dg rms_dg median_abs_df_pct rms_df_pct frac_dg_below_0.02",
          f"{dg2.size} {np.median(abs(dg2)):.4f} {np.sqrt(np.mean(dg2 ** 2)):.4f} {np.median(abs(df2)):.3f} "
          f"{np.sqrt(np.mean(df2 ** 2)):.3f} {np.mean(abs(dg2) < 0.02):.3f}", "end", ""]
    # flutter branch (ZAERO mode 2) in detail
    g, f = br[1]
    L += ["% ZAERO mode 2 (flutter / hump branch) vs FLAAP branch 1", "table hump",
          "rho_kgm3 g_zaero_fd g_zaero_ss g_flaap f_zaero_fd f_zaero_ss f_flaap"]
    gi = np.interp(ref[2][:, 0], rho[o], g[o])
    fi = np.interp(ref[2][:, 0], rho[o], f[o])
    for i, r in enumerate(ref[2]):
        L.append(f"{r[0]:.4f} {r[1]:.4f} {ss[2][i][1]:.4f} {gi[i]:.4f} {r[2]:.3f} {ss[2][i][2]:.3f} {fi[i]:.3f}")
    L.append("end")
    gm = g[o]
    imax = int(np.argmax(gm))
    up = [i for i in range(len(gm) - 1) if gm[i] < 0 <= gm[i + 1]]
    dn = [i for i in range(imax, len(gm) - 1) if gm[i] > 0 >= gm[i + 1]]
    def cross(i):
        t = -gm[i] / (gm[i + 1] - gm[i])
        return rho[o][i] + t * (rho[o][i + 1] - rho[o][i])
    zc = lambda arr: [arr[i][0] + (arr[i + 1][0] - arr[i][0]) * (-arr[i][1] / (arr[i + 1][1] - arr[i][1]))
                      for i in range(len(arr) - 1) if arr[i][1] < 0 <= arr[i + 1][1]]
    L += ["", f"flaap_max_g {gm[imax]:.4f} at rho {rho[o][imax]:.4f} kg/m3",
          f"flaap_rho_up_cross {cross(up[0]) if up else 'none'}",
          f"flaap_rho_down_cross {cross(dn[0]) if dn else 'none'}",
          f"zaero_fd_max_g {ref[2][:, 1].max():.4f}", f"zaero_ss_max_g {ss[2][:, 1].max():.4f}",
          f"zaero_fd_rho_up_cross {zc(ref[2])}", f"zaero_ss_rho_up_cross {zc(ss[2])}"]
    open(os.path.join(HERE, "..", "output", f"comparison_{run}.txt"), "w", encoding="utf-8").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "gafa_m09_fins")
