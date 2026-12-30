"""FLAAP against the MSC Nastran HA145B (DLM, PK) and HA145C (strip theory, K, config run) printed results -> output/ha145_compare.txt / .png.

Run first (from the repo root, 1 BLAS thread):
  python -X utf8 FLAAP_main.py --config validation/116_flutter_bah_wing_dlm_strip_ha145bcd/input/config_ha145b_dlm_pk.txt
  ... config_ha145b_dlm_k.txt, config_ha145b_dlm_g.txt, config_ha145b_dlm_divergence.txt
  ... config_ha145c_strip_k.txt (strip theory, K), config_ha145c_strip_pk_jones.txt (strip, Jones C(k), PK)
  python -X utf8 validation/116_flutter_bah_wing_dlm_strip_ha145bcd/input/strip_theory_ha145c.py   (cross-check only)
then: python -X utf8 validation/116_flutter_bah_wing_dlm_strip_ha145bcd/input/compare_ha145.py
"""
import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from flaap.io.results_txt import read_txt, read_result       # noqa: E402

OUT = HERE.parent / "output"
FT = 0.3048


def tab(ref, name):
    t = ref["tables"][name]
    return np.array(t["rows"], float), t["columns"]


def pct(a, b):
    return 100.0 * (a - b) / abs(b)


def cross(v, g, lo, hi):
    """linear zero crossing of g(v) between the table speeds lo and hi (as the guide reads it)."""
    i = np.where((v >= lo - 1e-6) & (v <= hi + 1e-6))[0]
    v0, v1, g0, g1 = v[i[0]], v[i[-1]], g[i[0]], g[i[-1]]
    return v0 + (v1 - v0) * (0 - g0) / (g1 - g0), i


def main():
    ref = read_txt(HERE / "reference_msc_nastran_ha145.txt")
    rv = ref["values"]
    L = []
    rows = []                                   # (quantity, condition, unit, flaap, reference, source)

    # ------------------------------------------------------------------ HA145B: DLM PK
    pk = read_result(OUT / "ha145b_pk" / "flutter_pk.txt")
    V = np.asarray(pk["V"], float) / FT
    G, F = np.asarray(pk["g"], float), np.asarray(pk["freq"], float)
    pts = pk["points"]
    pt = [p for p in pts if p["kind"] == "flutter"][0]
    vf, ff = pt["velocity"] / FT, pt["freq_hz"]
    n1, _ = tab(ref, "ha145b_pk_point1")
    n2, _ = tab(ref, "ha145b_pk_point2")
    # Nastran flutter frequency at its interpolated speed (linear between the two table speeds, as the guide)
    vn, i = cross(n2[:, 0], n2[:, 1], 1000.0, 1100.0)
    fn = n2[i[0], 2] + (n2[i[-1], 2] - n2[i[0], 2]) * (vn - n2[i[0], 0]) / (n2[i[-1], 0] - n2[i[0], 0])
    # FLAAP on the same two speeds (linear read-off the way the guide does)
    j0, j1 = int(np.argmin(abs(V[:, 1] - 1000.0))), int(np.argmin(abs(V[:, 1] - 1100.0)))
    vlin = V[j0, 1] + (V[j1, 1] - V[j0, 1]) * (0 - G[j0, 1]) / (G[j1, 1] - G[j0, 1])
    L.append("% FLAAP against MSC Nastran HA145B (DLM, PK method, Mach 0, sea level, BAH wing, density ratio 1)")
    L.append("flutter_speed_fts          FLAAP %8.2f   Nastran %8.2f (guide text %g)  %+6.2f %%" % (vf, vn, rv["ha145b_flutter_speed_fts"], pct(vf, rv["ha145b_flutter_speed_fts"])))
    L.append("flutter_freq_hz            FLAAP %8.4f   Nastran %8.4f (linear interpolation of Point 2)  %+6.2f %%" % (ff, fn, pct(ff, fn)))
    L.append("flutter_speed_fts, FLAAP read off the same two speeds 1000 / 1100 ft/s (linear): %.2f ft/s (g %.5f / %.5f against Nastran -0.01342 / +0.01055)" % (vlin, G[j0, 1], G[j1, 1]))
    rows.append(("플러터 속도", "BAH 날개, DLM, PK, M 0", "ft/s", vf, rv["ha145b_flutter_speed_fts"], "MSC Nastran 항공탄성 해석 사용자 안내서 2023.1, 예제 HA145B, 본문 PDF p.444 (Listing 8-7 Point 2)"))
    rows.append(("플러터 주파수", "BAH 날개, DLM, PK, M 0", "Hz", ff, fn, "같은 표 Point 2의 1000 / 1100 ft/s 사이 선형 보간 (PDF p.456)"))
    # divergence
    dv = read_txt(OUT / "ha145b_divergence" / "results.txt")["values"]["summary"]["V_divergence"] / FT
    gm = read_txt(OUT / "ha145b_g" / "flutter_g.txt")
    div_g = [r for r in gm["tables"]["points"]["rows"] if r[gm["tables"]["points"]["columns"].index("kind")] == "divergence"]
    dg = (div_g[0][gm["tables"]["points"]["columns"].index("velocity")] / FT) if div_g else float("nan")
    vdn, _ = cross(n1[:, 0], n1[:, 1], 1600.0, 1700.0)
    L.append("divergence_speed_fts       FLAAP static (trim / divergence) %8.2f   FLAAP g method %8.2f   Nastran %8.2f (guide text %g)  %+6.2f %% / %+6.2f %%" % (dv, dg, vdn, rv["ha145b_divergence_speed_fts"], pct(dv, rv["ha145b_divergence_speed_fts"]), pct(dg, rv["ha145b_divergence_speed_fts"])))
    rows.append(("발산 속도", "BAH 날개, DLM, M 0 (정적 발산)", "ft/s", dv, rv["ha145b_divergence_speed_fts"], "같은 예제, PDF p.444 (Figure 8-5, Point 1)"))
    pkd = read_txt(OUT / "ha145b_pk" / "results.txt")["values"]["summary"]["V_divergence"] / FT
    kd = read_txt(OUT / "ha145b_k" / "results.txt")["values"]["summary"]["V_divergence"] / FT
    L.append("divergence_speed_fts       FLAAP PK run (static divergence listed by the PK route) %8.2f   K run %8.2f   Nastran %g  %+6.2f %%" % (pkd, kd, rv["ha145b_divergence_speed_fts"], pct(pkd, rv["ha145b_divergence_speed_fts"])))
    rows.append(("발산 속도", "BAH 날개, DLM, PK 실행이 함께 낸 정적 발산", "ft/s", pkd, rv["ha145b_divergence_speed_fts"], "같은 예제, PDF p.444 (Figure 8-5, Point 1)"))
    # frequencies
    m = tab(ref, "ha145b_modes")[0]
    fl = read_txt(OUT / "ha145b_pk" / "results.txt")["values"]["summary"]["frequencies_hz"]
    fl = np.asarray(fl, float)
    L.append("")
    L.append("table modal_frequencies   % clamped BAH wing (10 modes): FLAAP finite-element / GENEL model against the Nastran real eigenvalues")
    L.append("  mode  flaap_hz  nastran_hz  diff_pct")
    for k in range(len(m)):
        L.append("  %d  %.5f  %.5f  %+.4f" % (k + 1, fl[k], m[k, 3], pct(fl[k], m[k, 3])))
    L.append("end")
    rows.append(("1차 굽힘 주파수", "BAH 날개, 고정단", "Hz", float(fl[0]), float(m[0, 3]), "Listing 8-7 실수 고유값 표, PDF p.453"))
    rows.append(("1차 비틀림 주파수", "BAH 날개, 고정단", "Hz", float(fl[1]), float(m[1, 3]), "같은 표"))
    # V-g / V-f curve of the torsion branch at the printed speeds
    L.append("")
    L.append("table vg_torsion_branch   % V-g and V-f of the second branch: FLAAP against the Nastran PK table at the printed speeds")
    L.append("  v_fts  g_flaap  g_nastran  f_flaap  f_nastran")
    for r in n2:
        if r[0] > 1430:
            continue
        j = int(np.argmin(abs(V[:, 1] - r[0])))
        L.append("  %.0f  %.5f  %.5f  %.4f  %.4f" % (r[0], G[j, 1], r[1], F[j, 1], r[2]))
    L.append("end")
    sel = n2[(n2[:, 0] <= 1430)]
    gj = np.array([G[int(np.argmin(abs(V[:, 1] - v))), 1] for v in sel[:, 0]])
    fj = np.array([F[int(np.argmin(abs(V[:, 1] - v))), 1] for v in sel[:, 0]])
    L.append("torsion branch, 400-1400 ft/s: max |g difference| %.4f (Nastran g range %.3f .. %.3f); max frequency difference %.2f %%" % (np.abs(gj - sel[:, 1]).max(), sel[:, 1].min(), sel[:, 1].max(), np.abs(100 * (fj - sel[:, 2]) / sel[:, 2]).max()))

    # K method (DLM) consistency
    kk = read_txt(OUT / "ha145b_k" / "results.txt")["values"]["summary"]["flutter_k"]
    L.append("")
    L.append("FLAAP K method with the same DLM table: flutter %.2f ft/s (PK %.2f ft/s: %+.3f %%), f %.4f Hz" % (kk["velocity"] / FT, vf, pct(kk["velocity"] / FT, vf), kk["freq_hz"]))

    # ------------------------------------------------------------------ HA145C: strip theory K (config run)
    sk = read_txt(OUT / "ha145c_strip_k" / "results.txt")["values"]["summary"]
    kf, kfreq = sk["flutter_k"]["velocity"] / FT, sk["flutter_k"]["freq_hz"]
    d1 = sk["V_divergence"] / FT
    r2, _ = tab(ref, "ha145c_k_root2")
    L.append("")
    L.append("% FLAAP strip theory from a config (config_ha145c_strip_k.txt: aero_method strip, aero_deck ha145c.bdf CAERO4 / PAERO4, K method)")
    L.append("% against MSC Nastran HA145C (CAERO4 strip theory, exact Theodorsen function, K method)")
    L.append("flutter_speed_fts          FLAAP %8.2f   Nastran %g   %+6.2f %%   (Nastran Point 6 row 2: 1152.44, g -4.6e-5)" % (kf, rv["ha145c_flutter_speed_fts"], pct(kf, rv["ha145c_flutter_speed_fts"])))
    L.append("flutter_freq_hz            FLAAP %8.4f   Nastran %g   %+6.2f %%" % (kfreq, r2[5, 4], pct(kfreq, r2[5, 4])))
    L.append("divergence_speed_fts       FLAAP %8.2f   Nastran %g   %+6.2f %%   (static, Re Q(0) extrapolated from k = 0.0001)" % (d1, rv["ha145c_divergence_speed_fts"], pct(d1, rv["ha145c_divergence_speed_fts"])))
    rows.append(("플러터 속도", "BAH 날개, 스트립 이론 (설정 파일), K법, M 0", "ft/s", kf, rv["ha145c_flutter_speed_fts"], "예제 HA145C, 본문 PDF p.459 (Point 6, k = 0.090)"))
    rows.append(("플러터 주파수", "BAH 날개, 스트립 이론 (설정 파일), K법", "Hz", kfreq, float(r2[5, 4]), "같은 예제, Listing 8-10 Point 6, PDF p.469"))
    rows.append(("발산 속도", "BAH 날개, 스트립 이론 (설정 파일, k -> 0)", "ft/s", d1, rv["ha145c_divergence_speed_fts"], "같은 예제, PDF p.460 (Point 13)"))
    # K roots of branches 1 and 2 of the config run at the Nastran k (log-k interpolation of the branch tables)
    kt = read_result(OUT / "ha145c_strip_k" / "flutter_k.txt")
    def branch(j):
        a = np.column_stack([np.asarray(kt[c], float)[:, j - 1] for c in ("V", "g", "freq", "k")])
        return a[np.argsort(a[:, 3])]
    L.append("")
    L.append("table k_method_roots_vs_nastran   % first two roots of every K-method point (Listing 8-10): FLAAP config run (branch 1 / 2, interpolated in log k) against Nastran at the same k")
    L.append("  k  root  v_flaap  v_nastran  v_diff_pct  g_flaap  g_nastran  f_flaap  f_nastran")
    dvmax = dfmax = 0.0
    nroot = 0
    for rr, name in ((1, "ha145c_k_root1"), (2, "ha145c_k_root2")):
        ra, _ = tab(ref, name)
        bt = branch(rr)
        lk = np.log(bt[:, 3])
        for p in ra:
            k = p[1]
            if k < bt[:, 3].min() * 0.999:          # the branch tables of flutter_k.txt end at k = 0.001
                continue
            nroot += 1
            a = [float(np.interp(np.log(k), lk, bt[:, c])) for c in (0, 1, 2)]
            v = a[0] / FT
            L.append("  %.4f  %d  %.2f  %.2f  %+.3f  %.5f  %.5f  %.4f  %.4f" % (k, rr, v, p[2], pct(v, p[2]), a[1], p[3], a[2], p[4]))
            dvmax = max(dvmax, abs(pct(v, p[2])))
            dfmax = max(dfmax, abs(pct(a[2], p[4])))
    L.append("end")
    L.append("largest speed difference of these %d roots (k >= 0.001; the branch tables of the config run end at k = 0.001): %.3f %%, largest frequency difference %.3f %%" % (nroot, dvmax, dfmax))
    # cross-check: the Python-API strip script (same flaap.aero.strip) -> 2nd / 3rd divergence, which the config run does not list
    sp = OUT / "ha145c_strip" / "strip_results.txt"
    sv = {}
    for ln in sp.read_text(encoding="utf-8").splitlines():
        t = ln.split()
        if t and not ln.startswith(("%", " ", "table", "end")):
            sv.setdefault(t[0], []).append(ln)
    sf = float(sv["flutter_k_velocity_fts"][0].split()[1])
    d1s, d2, d3 = (float(sv["static_divergence_%d_velocity_fts" % n][0].split()[1]) for n in (1, 2, 3))
    L.append("")
    L.append("%% cross-check: Python-API script strip_theory_ha145c.py (same strip code, DLM mesh rows as strips): flutter %.2f ft/s (config %.2f), divergence %.2f ft/s (config %.2f)" % (sf, kf, d1s, d1))
    L.append("divergence_2nd_fts (script) FLAAP %8.2f   Nastran %g   %+6.2f %%" % (d2, rv["ha145c_divergence_2nd_fts"], pct(d2, rv["ha145c_divergence_2nd_fts"])))
    L.append("divergence_3rd_fts (script) FLAAP %8.2f   Nastran %g   %+6.2f %%" % (d3, rv["ha145c_divergence_3rd_fts"], pct(d3, rv["ha145c_divergence_3rd_fts"])))
    rows.append(("2차 발산 속도", "BAH 날개, 스트립 이론 (Python 호출, 교차 확인)", "ft/s", d2, rv["ha145c_divergence_2nd_fts"], "같은 예제, PDF p.460"))
    L.append("")
    L.append("DLM -> strip theory: flutter speed FLAAP %+.1f %% (guide +9.1 %%, Nastran 1056 -> 1152 ft/s); divergence speed FLAAP %+.1f %% (guide -14.0 %%)" % (pct(kf, vf), pct(d1, dv)))
    # HA145D: strip + Jones approximation (config_ha145c_strip_pk_jones.txt, PAERO4 CIRC 2 of the HA145D listing), no aileron
    sj = read_txt(OUT / "ha145c_strip_pk_jones" / "results.txt")["values"]["summary"]
    vj = sj["flutter_pk"]["velocity"] / FT
    L.append("HA145D check without aileron: strip theory, PK, Jones C(k) (config_ha145c_strip_pk_jones.txt): flutter %.2f ft/s against Nastran HA145D %g ft/s (%+.2f %%); HA145D also has an aileron with hinge-flap strip terms, which FLAAP's strip theory lacks" % (vj, rv["ha145d_flutter_speed_fts"], pct(vj, rv["ha145d_flutter_speed_fts"])))
    rows.append(("플러터 속도 (Jones 근사 C(k), 조종면 없음)", "BAH 날개, 스트립 이론 (설정 파일), PK", "ft/s", vj, rv["ha145d_flutter_speed_fts"], "예제 HA145D (조종면 포함), PDF p.471; FLAAP은 조종면 자유도 없이 계산"))
    L.append("")
    L.append("table compare_rows")
    L.append("  quantity  condition  unit  flaap  reference  diff_pct  source")
    for q, c, u, a, b, s in rows:
        L.append('  "%s"  "%s"  %s  %.4g  %.4g  %.2f  "%s"' % (q, c, u, a, b, pct(a, b), s))
    L.append("end")
    (OUT / "ha145_compare.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))

    # ------------------------------------------------------------------ figure
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams["font.family"] = ["Malgun Gothic", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    fig, ax = plt.subplots(2, 2, figsize=(12, 8))
    GREY, GREEN = "#7f7f7f", "#2e8b57"
    ok = V[:, 0] > 0
    for a_, (yc, lab) in zip(ax[0], ((G, "g"), (F, "f [Hz]"))):
        for b_, ls in ((0, "-"), (1, "--")):
            a_.plot(V[:, b_], yc[:, b_], ls, color=GREEN, lw=1.6, label="FLAAP, 모드 %d" % (b_ + 1))
        a_.set_xlabel("V [ft/s]"); a_.set_ylabel(lab); a_.grid(alpha=.3)
    for r, mk in ((n1, "o"), (n2, "s")):
        ax[0, 0].plot(r[:, 0], r[:, 1], mk, color=GREY, ms=5, mfc="none", label="MSC Nastran, Point %d" % (1 if mk == "o" else 2))
        ax[0, 1].plot(r[:, 0], r[:, 2], mk, color=GREY, ms=5, mfc="none")
    ax[0, 0].set_ylim(-0.3, 0.12); ax[0, 0].set_xlim(300, 2100); ax[0, 1].set_xlim(300, 2100); ax[0, 1].set_ylim(0, 4.2)
    ax[0, 0].axhline(0, color="k", lw=.6)
    ax[0, 0].set_title("DLM, PK법 (HA145B): V-g")
    ax[0, 1].set_title("DLM, PK법 (HA145B): V-f")
    ax[0, 0].legend(fontsize=8, loc="lower left")
    for rr, name, mk in ((1, "ha145c_k_root1", "o"), (2, "ha145c_k_root2", "s")):
        ra, _ = tab(ref, name)
        ax[1, 0].plot(ra[:, 2], ra[:, 3], mk, color=GREY, ms=5, mfc="none", label="MSC Nastran, 근 %d" % rr)
        ax[1, 1].plot(ra[:, 2], ra[:, 4], mk, color=GREY, ms=5, mfc="none")
    for jb, ls in ((0, "-"), (1, "--")):
        bt = branch(jb + 1)
        ax[1, 0].plot(bt[:, 0] / FT, bt[:, 1], ls, color=GREEN, lw=1.6, label="FLAAP (설정 파일), 근 %d" % (jb + 1))
        ax[1, 1].plot(bt[:, 0] / FT, bt[:, 2], ls, color=GREEN, lw=1.6)
    ax[1, 0].set_xlim(300, 1600); ax[1, 0].set_ylim(-1.0, 0.1); ax[1, 1].set_xlim(300, 1600); ax[1, 1].set_ylim(0, 4.2)
    ax[1, 0].axhline(0, color="k", lw=.6)
    ax[1, 0].set_title("스트립 이론, K법 (HA145C): V-g"); ax[1, 1].set_title("스트립 이론, K법 (HA145C): V-f")
    for a_ in ax[1]:
        a_.set_xlabel("V [ft/s]"); a_.grid(alpha=.3)
    ax[1, 0].set_ylabel("g"); ax[1, 1].set_ylabel("f [Hz]")
    ax[1, 0].legend(fontsize=8, loc="lower right")
    fig.suptitle("BAH 날개: FLAAP (녹색) 과 MSC Nastran (회색 표식), 해면 밀도, 마하 0")
    fig.tight_layout()
    fig.savefig(OUT / "ha145_compare.png", dpi=130)


if __name__ == "__main__":
    main()
