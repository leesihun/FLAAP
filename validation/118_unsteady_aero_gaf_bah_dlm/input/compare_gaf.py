"""FLAAP DLM generalized aerodynamic force matrices Q(k) against the QHH matrices of MSC Nastran (bah_plane_qhh.op4).

Run first (repo root, 1 BLAS thread):
  python -X utf8 FLAAP_main.py --config validation/118_unsteady_aero_gaf_bah_dlm/input/config_bah_gaf_M00.txt
  python -X utf8 FLAAP_main.py --config validation/118_unsteady_aero_gaf_bah_dlm/input/config_bah_gaf_M02.txt
then: python -X utf8 validation/118_unsteady_aero_gaf_bah_dlm/input/compare_gaf.py   -> output/gaf_compare.txt / .png

Reading of the reference: the op4 holds 30 QHH matrices (10 x 10, complex, ASCII 1P,5E16.9): the two MKAERO1 cards give Mach 0 and 0.2
with 8 + 7 reduced frequencies; matrices 1-15 are Mach 0 in the k order of the cards, 16-30 Mach 0.2.  The 10 modes of Nastran
are the 8 real modes of EIGR 401 and 2 residual-vector modes (f06: 'AFTER AUGMENTATION OF RESIDUAL VECTORS'); the residual shapes are
not available, so the 8 x 8 block of the real modes is compared.
Mode-shape gauge: the eigenvectors of both programs are mass-normalised (generalised mass 1) but their sign is arbitrary; the two
rigid-body modes are a basis of the plunge / pitch subspace.  The sign vector S (8 entries +-1) that minimises ||S Q_FLAAP S - Q_Nastran||
over all 30 matrices is used for the comparison (a gauge choice, not a fit of the aerodynamics: 2^7 candidates, one per mode sign).
"""
import itertools
import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output"
NM = 8


def read_op4(path):
    L = Path(path).read_text().split("\n")
    mats, i = [], 0
    while i < len(L):
        if "QHH" in L[i]:
            nc, nr = int(L[i].split()[0]), int(L[i].split()[1])
            M = np.zeros((nr, nc), complex)
            i += 1
            for _ in range(nc):
                col, r0, nw = (int(x) for x in L[i].split())
                i += 1
                vals = []
                while len(vals) < nw:
                    s = L[i].rstrip("\n")
                    i += 1
                    vals += [float(s[j:j + 16]) for j in range(0, len(s.rstrip()), 16)]
                v = np.array(vals[:nw])
                M[r0 - 1:r0 - 1 + nw // 2, col - 1] = v[0::2] + 1j * v[1::2]
            mats.append(M)
        else:
            i += 1
    return mats


def main():
    ops = read_op4(HERE / "sources" / "bah_plane_qhh.op4")
    kref = np.array([0.001, 0.05, 0.10, 0.20, 0.50, 1.0, 1.2, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 10.0])
    tabs = {0.0: np.load(OUT / "bah_gaf_M00" / "gaf_table.npz"), 0.2: np.load(OUT / "bah_gaf_M02" / "gaf_table.npz")}
    for t in tabs.values():
        assert np.allclose(t["k"], kref)
    N = {0.0: np.array([m[:NM, :NM] for m in ops[0:8] + ops[16:23]]), 0.2: np.array([m[:NM, :NM] for m in ops[8:16] + ops[23:30]])}
    F = {m: tabs[m]["Q"] for m in tabs}
    names = [str(x) for x in tabs[0.0]["names"]]
    # sign gauge over all 30 matrices
    best = None
    for s in itertools.product([1, -1], repeat=NM - 1):
        S = np.diag((1,) + s).astype(float)
        e = sum(np.linalg.norm(S @ F[m][i] @ S - N[m][i]) ** 2 for m in F for i in range(15))
        if best is None or e < best[0]:
            best = (e, S)
    S = best[1]
    sg = np.diag(S).astype(int)
    L = ["% FLAAP DLM generalized aerodynamic forces against MSC Nastran QHH (bah_plane_qhh.op4), 8 x 8 block of the real modes",
         "% gauge: mode signs FLAAP -> Nastran = " + " ".join("%+d" % x for x in sg) + "  (modes: " + ", ".join(names) + ")",
         "% k = omega b / V with b = REFC / 2 = 2 m; Q per unit dynamic pressure; the elements of mode 5 (a mode with no vertical motion) are numerical zeros (1e-20) in both programs and are left out of the term statistics"]
    L.append("")
    L.append("table norm_by_k   % relative Frobenius norm ||Q_FLAAP - Q_Nastran|| / ||Q_Nastran||, per Mach and k")
    L.append("  mach  k  norm_diff_pct  norm_diff_elastic_pct  max_term_mag_pct  max_term_phase_deg")
    rows = []
    stats = {}
    for m in (0.0, 0.2):
        for i, k in enumerate(kref):
            Fi = S @ F[m][i] @ S
            Ni = N[m][i]
            e = np.linalg.norm(Fi - Ni) / np.linalg.norm(Ni)
            el = slice(2, NM)
            ee = np.linalg.norm(Fi[el, el] - Ni[el, el]) / np.linalg.norm(Ni[el, el])
            big = np.abs(Ni) > 1e-2 * np.abs(Ni).max()
            big[4, :] = big[:, 4] = False
            mag = 100 * (np.abs(Fi[big]) / np.abs(Ni[big]) - 1)
            ph = np.degrees(np.angle(Fi[big] / Ni[big]))
            L.append("  %.1f  %.3f  %.3f  %.3f  %.3f  %.3f" % (m, k, 100 * e, 100 * ee, np.abs(mag).max(), np.abs(ph).max()))
            stats[(m, k)] = (e, ee, np.abs(mag).max(), np.abs(ph).max(), big.sum())
    L.append("end")
    L.append("")
    for m in (0.0, 0.2):
        es = np.array([stats[(m, k)][0] for k in kref])
        L.append("Mach %.1f: norm difference over the 15 reduced frequencies: max %.3f %% (k = %g), mean %.3f %%; terms above 1 %% of the largest: %d" % (
            m, 100 * es.max(), kref[int(es.argmax())], 100 * es.mean(), stats[(m, 0.001)][4]))
    # per-term table at a few k (Mach 0)
    L.append("")
    L.append("table terms_mach0   % the 8 largest terms of the matrix at Mach 0 (index i = force row, j = motion column, 1-based): magnitude and phase at k = 0.1, 0.5, 1.5, 5.0")
    L.append("  k  i  j  mag_nastran  mag_flaap  mag_diff_pct  phase_nastran_deg  phase_flaap_deg  phase_diff_deg")
    i5 = int(np.argmin(abs(kref - 0.5)))
    big_idx = np.dstack(np.unravel_index(np.argsort(-np.abs(N[0.0][i5]).ravel()), (NM, NM)))[0]
    sel = [tuple(p) for p in big_idx if p[0] != 4 and p[1] != 4][:8]
    term_rows = []
    for k in (0.1, 0.5, 1.5, 5.0):
        i = int(np.argmin(abs(kref - k)))
        Fi = S @ F[0.0][i] @ S
        for (a, b) in sel:
            n_, f_ = N[0.0][i][a, b], Fi[a, b]
            md = 100 * (abs(f_) / abs(n_) - 1)
            pd = np.degrees(np.angle(f_ / n_))
            L.append("  %.2f  %d  %d  %.4e  %.4e  %+.3f  %+.2f  %+.2f  %+.3f" % (k, a + 1, b + 1, abs(n_), abs(f_), md, np.degrees(np.angle(n_)), np.degrees(np.angle(f_)), pd))
            term_rows.append((k, a, b, md, pd))
    L.append("end")
    tm = np.array([[r[3], r[4]] for r in term_rows])
    L.append("these 32 terms: magnitude difference within %+.2f .. %+.2f %%, phase difference within %+.2f .. %+.2f deg" % (tm[:, 0].min(), tm[:, 0].max(), tm[:, 1].min(), tm[:, 1].max()))
    # compare rows for case.txt
    L.append("")
    e0 = np.array([stats[(0.0, k)][0] for k in kref]); e2 = np.array([stats[(0.2, k)][0] for k in kref])
    mg = np.array([stats[(0.0, k)][2] for k in kref]); ph = np.array([stats[(0.0, k)][3] for k in kref])
    lo = kref <= 1.5
    L.append("k <= 1.5 (the range of flutter analysis): norm difference max %.3f %% (Mach 0), %.3f %% (Mach 0.2); large terms: magnitude max %.2f %%, phase max %.2f deg (Mach 0)" % (
        100 * e0[lo].max(), 100 * e2[lo].max(), mg[lo].max(), ph[lo].max()))
    L.append("headline: Mach 0 norm difference max %.3f %%, Mach 0.2 max %.3f %%; largest term magnitude difference %.2f %%, phase %.2f deg (Mach 0)" % (100 * e0.max(), 100 * e2.max(), mg.max(), ph.max()))
    (OUT / "gaf_compare.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))

    import matplotlib
    import matplotlib.ticker
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams["font.family"] = ["Malgun Gothic", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["mathtext.fontset"] = "dejavusans"
    GREY, GREEN = "#7f7f7f", "#2e8b57"
    fig, ax = plt.subplots(2, 2, figsize=(12, 8))
    kk = np.array(kref)
    for (a, b), c in zip(sel[:2] + [(3, 3), (6, 6)], range(4)):
        pass
    show = [(5, 5), (6, 6), (3, 3), (6, 2)]
    for (a, b) in show:
        nm_ = np.array([N[0.0][i][a, b] for i in range(15)])
        fm_ = np.array([(S @ F[0.0][i] @ S)[a, b] for i in range(15)])
        ax[0, 0].semilogx(kk, np.abs(nm_), "o", color=GREY, ms=5, mfc="none")
        ax[0, 0].semilogx(kk, np.abs(fm_), "-", lw=1.3, label="Q%d,%d" % (a + 1, b + 1))
        ax[0, 1].semilogx(kk, np.degrees(np.angle(nm_)), "o", color=GREY, ms=5, mfc="none")
        ax[0, 1].semilogx(kk, np.degrees(np.angle(fm_)), "-", lw=1.3)
    ax[0, 0].set_yscale("log"); ax[0, 0].set_title("크기 |Q| (선: FLAAP, 회색 표식: MSC Nastran), 마하 0"); ax[0, 0].legend(fontsize=8)
    ax[0, 1].set_title("위상 [deg], 마하 0")
    for m, mk in ((0.0, "o-"), (0.2, "s--")):
        ax[1, 0].semilogx(kk, [100 * stats[(m, k)][0] for k in kref], mk, color=GREEN, label="마하 %.1f" % m)
    ax[1, 0].set_title("행렬 전체 상대 차이 ||ΔQ|| / ||Q|| [%]"); ax[1, 0].legend(); ax[1, 0].set_ylim(bottom=0)
    ax[1, 1].semilogx(kk, [stats[(0.0, k)][2] for k in kref], "o-", color=GREEN, label="크기 최대 차이 [%]")
    ax[1, 1].semilogx(kk, [stats[(0.0, k)][3] for k in kref], "s--", color="#c0504d", label="위상 최대 차이 [deg]")
    ax[1, 1].set_title("큰 항 (최대의 1 % 이상) 의 최대 차이, 마하 0"); ax[1, 1].legend(); ax[1, 1].set_ylim(bottom=0)
    for a_ in ax.ravel():
        a_.set_xlabel("감소 진동수 k"); a_.grid(alpha=.3)
        a_.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: "%g" % v))
    ax[0, 0].yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: "%g" % v))
    fig.suptitle("BAH 날개 + 꼬리: DLM 일반화 공력 행렬, FLAAP 과 MSC Nastran (QHH)")
    fig.tight_layout()
    fig.savefig(OUT / "gaf_compare.png", dpi=130)


if __name__ == "__main__":
    main()
