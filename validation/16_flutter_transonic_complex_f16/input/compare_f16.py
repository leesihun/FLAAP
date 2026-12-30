"""Case 16: FLAAP g-method V-g-f table vs the whole ZAERO table of f16ma41.out (12 modes x 14 altitudes).

Run from the repository root:
  python -X utf8 validation/16_flutter_transonic_complex_f16/input/compare_f16.py [run_dir_name ...]
Reads output/<run>/flutter_g.txt and input/reference_f16_zaero_vgf.txt, writes output/comparison_<run>.txt.
FLAAP branch m = ZAERO mode m (the three rigid modes are left out in both).
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, REPO)
from flaap.io.results_txt import parse_txt, read_result  # noqa: E402

FT = 0.3048
ALT = [50000, 45000, 40000, 35000, 30000, 25000, 20000, 15000, 10000, 5000, 0, -5000, -10000, -15000]


def load_ref():
    t = parse_txt(open(os.path.join(HERE, "reference_f16_zaero_vgf.txt"), encoding="utf-8").read())["tables"]["vgf"]
    c = t["columns"]
    G = np.zeros((12, 14))
    F = np.zeros((12, 14))
    for r in t["rows"]:
        m, a = int(r[c.index("mode")]) - 1, ALT.index(int(r[c.index("altitude_ft")]))
        G[m, a], F[m, a] = r[c.index("g")], r[c.index("freq_hz")]
    return G, F


def flaap_table(run):
    d = read_result(os.path.join(HERE, "..", "output", run, "flutter_g.txt"))
    alt = np.asarray(d["altitude"] if "altitude" in d else d["path"]["altitude"], float)
    alt = alt[:, 0] if alt.ndim == 2 else alt
    G, F = np.asarray(d["g"], float), np.asarray(d["freq"], float)
    V = np.asarray(d["V"], float)
    V = V[:, 0] if V.ndim == 2 else V
    o = np.argsort(alt)
    alt, G, F, V = alt[o], G[o], F[o], V[o]
    Gm = np.zeros((12, 14))
    Fm = np.zeros((12, 14))
    for m in range(12):
        for a, h in enumerate(ALT):
            Gm[m, a] = np.interp(h * FT, alt, G[:, m])
            Fm[m, a] = np.interp(h * FT, alt, F[:, m])
    return Gm, Fm, alt, G, F, V


def crossings(alt, G, F, V):
    out = []
    for b in range(G.shape[1]):
        g = G[:, b]
        for i in range(len(alt) - 1):
            if np.isfinite(g[i]) and np.isfinite(g[i + 1]) and g[i] > 0 >= g[i + 1]:   # altitude ascending: g falls through 0
                t = g[i] / (g[i] - g[i + 1])
                out.append((b + 1, alt[i] + t * (alt[i + 1] - alt[i]), V[i] + t * (V[i + 1] - V[i]),
                            F[i, b] + t * (F[i + 1, b] - F[i, b])))
    return out


def main(runs):
    Gr, Fr = load_ref()
    for run in runs:
        Gm, Fm, alt, G, F, V = flaap_table(run)
        L = [f"% {run}: FLAAP vs ZAERO f16ma41.out, 12 modes x 14 altitudes (50000 ... -15000 ft)",
             "% dg = g_FLAAP - g_ZAERO; df_pct = 100 (f_FLAAP / f_ZAERO - 1); rms over the 14 altitudes, max |.| and the "
             "altitude of the max", "table per_mode",
             "mode f_zaero_top f_flaap_top g_zaero_-15000 g_flaap_-15000 rms_dg max_abs_dg alt_max_dg_ft rms_df_pct "
             "max_abs_df_pct"]
        for m in range(12):
            dg = Gm[m] - Gr[m]
            df = 100 * (Fm[m] / Fr[m] - 1)
            L.append(f"{m + 1} {Fr[m, 0]:.3f} {Fm[m, 0]:.3f} {Gr[m, -1]:.4f} {Gm[m, -1]:.4f} "
                     f"{np.sqrt(np.mean(dg ** 2)):.4f} {np.max(abs(dg)):.4f} {ALT[int(np.argmax(abs(dg)))]} "
                     f"{np.sqrt(np.mean(df ** 2)):.3f} {np.max(abs(df)):.3f}")
        L.append("end")
        L.append("")
        dg, df = Gm - Gr, 100 * (Fm / Fr - 1)
        sign = np.sum(np.sign(Gm) == np.sign(Gr))
        L += [f"all_rms_dg {np.sqrt(np.mean(dg ** 2)):.4f}", f"all_max_abs_dg {np.max(abs(dg)):.4f}",
              f"all_rms_df_pct {np.sqrt(np.mean(df ** 2)):.3f}", f"all_max_abs_df_pct {np.max(abs(df)):.3f}",
              f"damping_sign_agree {sign} / {dg.size}", ""]
        L += ["% g = 0 upward crossings (increasing dynamic pressure); ZAERO: 27830 ft, 275.4 m/s, 5.4425 Hz (mode 1)",
              "table crossings", "branch alt_ft V_ms f_hz"]
        for b, h, v, f in crossings(alt, G, F, V):
            L.append(f"{b} {h / FT:.0f} {v:.2f} {f:.4f}")
        L.append("end")
        L += ["", "table vgf_flaap_vs_zaero", "mode altitude_ft g_zaero g_flaap f_zaero f_flaap"]
        for m in range(12):
            for a, h in enumerate(ALT):
                L.append(f"{m + 1} {h} {Gr[m, a]:.4f} {Gm[m, a]:.4f} {Fr[m, a]:.3f} {Fm[m, a]:.3f}")
        L.append("end")
        open(os.path.join(HERE, "..", "output", f"comparison_{run}.txt"), "w", encoding="utf-8").write("\n".join(L) + "\n")
        print("\n".join(L[:16 + 5 + 3 + 16]))


if __name__ == "__main__":
    main(sys.argv[1:] or ["f16_ma41_anti_M09_deck"])
