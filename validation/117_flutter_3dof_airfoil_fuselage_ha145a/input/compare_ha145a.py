"""FLAAP (PK) against the MSC Nastran HA145A printed PK Flutter Summary -> output/ha145a_compare.txt / .png.

Main result (since 2026-12-23): config_ha145a_strip_pk.txt = the deck's own aerodynamics (CAERO4 strip theory, PAERO4
CIRC 2 / AEFACT 13 W. P. Jones C(k)) and the deck's dampers (CDAMP2, nastran_dampers include), no tuning.
Second model: config_ha145a_dlm_pk_ar100_dampers.txt (DLM wing of aspect ratio 100 instead of the strip, deck dampers).
Sensitivities: config_ha145a_dlm_pk_ar100.txt (DLM, modal damping 0.015 instead of the dampers; the main result before
2026-12-23), _ar20, _ar40, _ar40_z0.0, _ar40_z0.02; K method config_ha145a_dlm_k_ar100.txt.
Run them first (repo root, 1 BLAS thread), then:
  python -X utf8 validation/117_flutter_3dof_airfoil_fuselage_ha145a/input/compare_ha145a.py
"""
import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from flaap.io.results_txt import read_txt, read_result       # noqa: E402

OUT = HERE.parent / "output"
FT = 0.3048
MAIN, DLM, OLD = "ha145a_strip_pk", "ha145a_pk_ar100_dampers", "ha145a_pk_ar100"
LABEL = {MAIN: "스트립 이론 (덱 CAERO4, Jones C(k)), 덱 감쇠기",
         DLM: "DLM 날개 종횡비 100, 덱 감쇠기",
         OLD: "DLM 날개 종횡비 100, 모드 감쇠 0.015 (민감도)"}


def pct(a, b):
    return 100.0 * (a - b) / abs(b)


def crossings(run):
    t = read_txt(OUT / run / "flutter_pk.txt")["tables"]["crossings"]
    c = t["columns"]
    return [dict(zip(c, r)) for r in t["rows"]]


def points(run):
    cr = crossings(run)
    d = [c for c in cr if c["branch"] == 2 and c["kind"] == "flutter"][0]
    f = [c for c in cr if c["branch"] == 3 and c["kind"] == "flutter"][0]
    return d["velocity"] / FT, d["freq_hz"], f["velocity"] / FT, f["freq_hz"], f


def curves(run):
    pk = read_result(OUT / run / "flutter_pk.txt")
    return np.asarray(pk["V"], float) / FT, np.asarray(pk["g"], float), np.asarray(pk["freq"], float)


def main():
    ref = read_txt(HERE / "reference_msc_nastran_ha145a.txt")
    rv = ref["values"]
    ref_tabs = {2: np.array(ref["tables"]["pk_point2"]["rows"], float), 3: np.array(ref["tables"]["pk_point3"]["rows"], float)}
    L = ["% FLAAP against MSC Nastran HA145A (strip theory, Jones C(k), viscous dampers CDAMP2), PK method, Mach 0, sea level",
         "%% main: %s = %s; second: %s = %s; diff = 100 (FLAAP - Nastran) / Nastran" % (MAIN, "deck strip theory + deck dampers", DLM, "DLM AR 100 + deck dampers")]
    rows = []
    res = {}
    for run in (MAIN, DLM, OLD):
        vd, fd, vf, ff, fc = points(run)
        res[run] = (vd, fd, vf, ff)
        L.append("")
        L.append("%% " % () + run)
        L.append("dynamic_divergence_speed_fts   FLAAP %8.2f   Nastran %8.2f   %+6.2f %%" % (vd, rv["pk_dynamic_divergence_speed_fts"], pct(vd, rv["pk_dynamic_divergence_speed_fts"])))
        L.append("dynamic_divergence_freq_hz     FLAAP %8.4f   Nastran %8.4f   %+6.2f %%" % (fd, rv["pk_dynamic_divergence_freq_hz"], pct(fd, rv["pk_dynamic_divergence_freq_hz"])))
        L.append("flutter_speed_fts              FLAAP %8.2f   Nastran %8.2f   %+6.2f %%   (crossing type %s)" % (vf, rv["pk_flutter_speed_fts"], pct(vf, rv["pk_flutter_speed_fts"]), fc.get("type", "")))
        L.append("flutter_freq_hz                FLAAP %8.4f   Nastran %8.4f   %+6.2f %%" % (ff, rv["pk_flutter_freq_hz"], pct(ff, rv["pk_flutter_freq_hz"])))
        if run == OLD:
            continue
        c = LABEL[run] + ", PK, 마하 0"
        rows += [("동적 발산 속도 (굽힘 모드 불안정)", c, "ft/s", vd, rv["pk_dynamic_divergence_speed_fts"], "MSC Nastran 안내서 2023.1 예제 HA145A, PDF p.427 (PK 요약 Point 2)"),
                 ("동적 발산 주파수", c, "Hz", fd, rv["pk_dynamic_divergence_freq_hz"], "같은 곳, PDF p.427"),
                 ("플러터 속도 (비틀림 모드)", c, "ft/s", vf, rv["pk_flutter_speed_fts"], "같은 곳, PDF p.427 (PK 요약 Point 3)"),
                 ("플러터 주파수", c, "Hz", ff, rv["pk_flutter_freq_hz"], "같은 곳, PDF p.427")]
    fr = read_txt(OUT / MAIN / "results.txt")["values"]["summary"]
    fm = np.atleast_1d(np.asarray(fr["frequencies_hz"], float))
    L.append("")
    L.append("elastic frequencies (FLAAP, Hz): %s   Nastran: %.6f %.6f" % (", ".join("%.6f" % x for x in fm[-2:]), rv["freq_elastic_1_hz"], rv["freq_elastic_2_hz"]))
    # curves at the printed speeds
    cv = {run: curves(run) for run in (MAIN, DLM, OLD)}
    L.append("")
    L.append("table vg_branches   % V-g and V-f of the bending (Point 2) and torsion (Point 3) branches at the printed speeds: strip (main), DLM + dampers, DLM + modal damping 0.015")
    L.append("  branch  v_fts  g_nastran  g_strip  g_dlm_dampers  g_dlm_z0015  f_nastran  f_strip  f_dlm_dampers  f_dlm_z0015")
    stats = {run: {2: ([], []), 3: ([], [])} for run in cv}
    for b in (2, 3):
        for r in ref_tabs[b]:
            vals = []
            for run in (MAIN, DLM, OLD):
                V, G, F = cv[run]
                j = int(np.argmin(abs(V[:, b - 1] - r[0])))
                vals.append((G[j, b - 1], F[j, b - 1]))
                stats[run][b][0].append(G[j, b - 1] - r[1])
                stats[run][b][1].append(100 * (F[j, b - 1] / r[2] - 1))
            L.append("  %d  %.0f  %.5f  %.5f  %.5f  %.5f  %.4f  %.4f  %.4f  %.4f" % (b, r[0], r[1], vals[0][0], vals[1][0], vals[2][0], r[2], vals[0][1], vals[1][1], vals[2][1]))
    L.append("end")
    for run in (MAIN, DLM, OLD):
        for b in (2, 3):
            g, f = np.array(stats[run][b][0]), np.array(stats[run][b][1])
            low = np.abs(g[:5]).max()
            L.append("%s branch %d: max |g difference| %.4f (20 - 100 ft/s: %.4f), max frequency difference %.2f %% (20 printed speeds)" % (run, b, np.abs(g).max(), low, np.abs(f).max()))
    # sensitivities
    L.append("")
    L.append("table sensitivity   % not results: DLM wing with other settings (speeds in ft/s)")
    L.append("  run  aspect_ratio  damping  div_speed  div_freq  flutter_speed  flutter_freq  flutter_diff_pct")
    for run, ar, z in ((DLM, 100, "dampers"), ("ha145a_pk_ar20", 20, "0.015"), ("ha145a_pk_ar40", 40, "0.015"), (OLD, 100, "0.015"),
                       ("ha145a_pk_ar40_z0.0", 40, "0.000"), ("ha145a_pk_ar40_z0.02", 40, "0.020")):
        vd, fd, vf, ff, _ = points(run)
        L.append("  %s  %d  %s  %.2f  %.4f  %.2f  %.4f  %+.2f" % (run, ar, z, vd, fd, vf, ff, pct(vf, rv["pk_flutter_speed_fts"])))
    L.append("end")
    kc = read_txt(OUT / "ha145a_k_ar100" / "flutter_k.txt")["tables"]["crossings"]
    kr = [dict(zip(kc["columns"], r)) for r in kc["rows"]]
    kd = [x for x in kr if x["branch"] == 1][0]
    L.append("")
    L.append("K method of FLAAP (DLM AR 100; the K method uses no structural damping): dynamic divergence %.2f ft/s, %.4f Hz (Nastran K %.1f ft/s, %.3f Hz: %+.2f %%); the Nastran K flutter speed 301.2 ft/s is a result with the damping of the deck and widely spaced k (the guide), not compared" % (
        kd["velocity"] / FT, kd["freq_hz"], rv["k_dynamic_divergence_speed_fts"], rv["k_dynamic_divergence_freq_hz"], pct(kd["velocity"] / FT, rv["k_dynamic_divergence_speed_fts"])))
    L.append("")
    L.append("table compare_rows")
    L.append("  quantity  condition  unit  flaap  reference  diff_pct  source")
    for q, c, u, a, b, s in rows:
        L.append('  "%s"  "%s"  %s  %.5g  %.5g  %.2f  "%s"' % (q, c, u, a, b, pct(a, b), s))
    L.append("end")
    (OUT / "ha145a_compare.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams["font.family"] = ["Malgun Gothic", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    GREY, GREEN, BLUE = "#7f7f7f", "#2e8b57", "#4a78b4"
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.8))
    for run, col, lw, nm in ((DLM, BLUE, 1.0, "FLAAP DLM (종횡비 100)"), (MAIN, GREEN, 1.8, "FLAAP 스트립 (덱 그대로)")):
        V, G, F = cv[run]
        for b, ls in ((2, "-"), (3, "--")):
            ax[0].plot(V[:, b - 1], G[:, b - 1], ls, color=col, lw=lw, label="%s, 가지 %d" % (nm, b))
            ax[1].plot(V[:, b - 1], F[:, b - 1], ls, color=col, lw=lw)
    for b, mk in ((2, "o"), (3, "s")):
        ax[0].plot(ref_tabs[b][:, 0], ref_tabs[b][:, 1], mk, color=GREY, ms=5, mfc="none", label="MSC Nastran, Point %d" % b)
        ax[1].plot(ref_tabs[b][:, 0], ref_tabs[b][:, 2], mk, color=GREY, ms=5, mfc="none")
    ax[0].axhline(0, color="k", lw=.6); ax[0].set_ylim(-0.8, 1.0); ax[0].set_xlim(0, 300)
    ax[1].set_xlim(0, 300); ax[1].set_ylim(0, 4.5)
    ax[0].set_title("V-g"); ax[1].set_title("V-f")
    ax[0].set_ylabel("g"); ax[1].set_ylabel("f [Hz]")
    for a in ax:
        a.set_xlabel("V [ft/s]"); a.grid(alpha=.3)
    ax[0].legend(fontsize=7, loc="upper left")
    fig.suptitle("3자유도 단면과 동체 (HA145A): FLAAP 스트립 (녹색), DLM (파랑), MSC Nastran (회색 표식), PK법, 마하 0, 덱 감쇠기")
    fig.tight_layout()
    fig.savefig(OUT / "ha145a_compare.png", dpi=130)


if __name__ == "__main__":
    main()
