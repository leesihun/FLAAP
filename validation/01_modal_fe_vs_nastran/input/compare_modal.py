"""FLAAP FE modes against the real eigenvalues and eigenvectors in the MSC / Simcenter Nastran f06 of each deck.

    python -X utf8 input/compare_modal.py          (from the case folder or anywhere; writes ../output/comparison_modal.*)

Reference numbers are read from the f06 files in this folder (not typed in):
  * REAL EIGENVALUES table (frequency in cycles = Hz), page number found in the file;
  * GRID POINT WEIGHT GENERATOR total mass (when the run had PARAM,GRDPNT);
  * REAL EIGENVECTOR tables (translations, rotations), through make_test_modes_from_f06.py -> test_modes/*.txt.
FLAAP numbers are read from output/<case>/results.txt and output/<case>/modes.txt (route modal / analysis, run
with the configs of this folder).  Total mass comes from the finite-element object (route results print the mass of
a free-free model only).

MAC: shapes of the Nastran grids that are in both files; translations, or rotations for a mode whose translations
vanish (torsion of a beam that has all its grids on one line).  One-to-one pairing of the modes by the largest MAC;
a group of Nastran modes with equal frequency (a degenerate pair, any rotation of the pair is a valid mode) is
compared with the plane the two paired FLAAP modes span ("subspace MAC").
"""
import sys
import warnings
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

HERE = Path(__file__).resolve().parent
CASE = HERE.parent
ROOT = CASE.parents[1]
sys.path.insert(0, str(ROOT))
from flaap.io import nastran as N  # noqa: E402
from flaap.io import nastran_fe as nf  # noqa: E402
from flaap.io.results_txt import read_result, write_result  # noqa: E402

# name, deck, f06, route output folder, test modes file (or None), unsupported cards, mode numbers of the f06 to use
CASES = [
    ("cofe_bar", "cofe_bar/modes.dat", "cofe_bar/modes.f06", "cofe_bar", "cofe_bar", "error", None),
    ("cofe_beam", "cofe_beam/modes.dat", "cofe_beam/modes.f06", "cofe_beam", "cofe_beam", "error", None),
    ("pyn_beam_modes", "pyn_beam_modes/beam_modes.dat", "pyn_beam_modes/beam_modes.f06", "pyn_beam_modes",
     "pyn_beam_modes", "error", None),
    ("bah_plane", "bah_plane/bah_plane.bdf", "bah_plane/bah_plane.f06", "bah_plane", None, "error", None),
    ("fmondsp_glider", "fmondsp_glider/fmondsp.dat", "fmondsp_glider/fmondsp.f06", "fmondsp_glider",
     "fmondsp_glider", "ignore", (7, 18)),
    ("plate_0012", "plate_0012/0012_flutter.bdf", "plate_0012/0012_flutter.f06", "plate_0012", None, "error", None),
    ("pazy_flex", "pazy_flex/sol103.dat", "pazy_flex/sol103.f06", "pazy_flex", "pazy_flex", "error", None),
    ("pazy_rigid", "pazy_rigid/sol103.dat", "pazy_rigid/sol103.f06", "pazy_rigid", "pazy_rigid", "error", None),
    # pt145 (since 2026-12-23): SOL 145 deck, swept CBAR + CMASS2, PARAM COUPMASS 1; f06 has no eigenvectors;
    # modes 1 - 6 of the table before augmentation (modes 7+ have zero generalized mass)
    ("pt145", "pt145/pt145.bdf", "pt145/pt145.f06", "pt145", None, "error", (1, 6)),
]
UNMATCHED = 0.5            # best MAC below this: the Nastran mode has no counterpart among the FLAAP modes
DEGENERATE = 5e-4          # relative frequency distance of Nastran modes that count as one degenerate group


def page_of(f06, marker="R E A L   E I G E N V A L U E S", last=False):
    """Page number printed in the header line before the first (or last) occurrence of ``marker``."""
    page, hit = None, None
    with open(f06, encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if "PAGE" in ln:
                t = ln.split("PAGE")[-1].split()
                if t and t[0].isdigit():
                    page = int(t[0])
            if marker in ln:
                hit = page
                if not last:
                    return hit
    return hit


def ref_frequencies(f06, rng):
    ev = N.read_eigenvalues(str(f06))
    keep = [(int(m), float(f), float(g)) for m, f, g in zip(ev.mode, ev.freq_hz, ev.gen_mass) if f > 1e-3
            and (rng is None or rng[0] <= m <= rng[1])]
    return keep


def flaap_frequencies(out):
    d = read_result(str(out / "results.txt"), "results")
    f = d["summary"]["frequencies_hz"] if "summary" in d else None
    f = [float(x) for x in (f if isinstance(f, (list, tuple)) else str(f).replace(",", " ").split())]
    return [x for x in f if x > 0.01]


def vectors(d):
    ids = np.asarray(d["node_ids"], int)
    u = np.asarray(d["shapes"], float)                   # (nm, nn, 3)
    r = np.asarray(d["rotations"], float) if "rotations" in d and d["rotations"] is not None else None
    return ids, u, r


def mac_analysis(out, test):
    """Pairing and MAC of the test modes (Nastran) against the FLAAP modes of ``out``."""
    ft = read_result(str(test), "modes")
    ff = read_result(str(out / "modes.txt"), "modes")
    ti, tu, tr = vectors(ft)
    fi, fu, fr = vectors(ff)
    keep = np.asarray(ff["freq_hz"], float) > 0.01           # rigid-body modes of a free-free run are not compared
    fu, fr = fu[keep], (fr[keep] if fr is not None else None)
    common = np.intersect1d(ti, fi)
    ti_sort, fi_sort = np.argsort(ti), np.argsort(fi)
    it = ti_sort[np.searchsorted(ti[ti_sort], common)]
    jf = fi_sort[np.searchsorted(fi[fi_sort], common)]
    nt, nf_ = tu.shape[0], fu.shape[0]

    def vec(u, r, idx, i, use_rot):
        a = (r[i][idx] if use_rot else u[i][idx]).ravel()
        return a / (np.linalg.norm(a) or 1.0)
    kind = []
    for i in range(nt):
        tn = np.linalg.norm(tu[i][it])
        rn = np.linalg.norm(tr[i][it]) if tr is not None else 0.0
        kind.append("rotation" if (tn < 1e-9 * max(rn, 1e-30) and rn > 0 and fr is not None) else "translation")
    M = np.zeros((nt, nf_))
    for i in range(nt):
        a = vec(tu, tr, it, i, kind[i] == "rotation")
        for j in range(nf_):
            b = vec(fu, fr, jf, j, kind[i] == "rotation")
            M[i, j] = float(a @ b) ** 2
    ri, cj = linear_sum_assignment(-M)
    pair = dict(zip(ri.tolist(), cj.tolist()))
    f_t = np.asarray(ft["freq_hz"], float)
    # degenerate groups of test modes: MAC against the plane of the paired FLAAP modes
    mac = {i: M[i, pair[i]] for i in range(nt)}
    note = {i: "" for i in range(nt)}
    seen = set()
    for i in range(nt):
        if i in seen:
            continue
        grp = [k for k in range(nt) if abs(f_t[k] - f_t[i]) <= DEGENERATE * f_t[i]]
        seen.update(grp)
        if len(grp) > 1:
            cols = [pair[k] for k in grp]
            use_rot = kind[i] == "rotation"
            B = np.array([vec(fu, fr, jf, c, use_rot) for c in cols]).T
            Q, _ = np.linalg.qr(B)
            for k in grp:
                a = vec(tu, tr, it, k, use_rot)
                mac[k] = float(np.linalg.norm(Q.T @ a) ** 2)
                note[k] = "subspace"
    return dict(pair=pair, mac=mac, note=note, kind=kind, f_test=f_t, M=M, n_common=len(common))


def main():
    out_dir = CASE / "output"
    rows, mrows, cases = [], [], []
    for name, deck, f06, outname, test, unsup, rng in CASES:
        deck_p, f06_p, out = HERE / deck, HERE / f06, out_dir / outname
        ref = ref_frequencies(f06_p, rng)
        fl = flaap_frequencies(out)
        n = min(len(ref), len(fl))
        macres = mac_analysis(out, HERE / "test_modes" / f"{test}_nastran_modes.txt") if test else None
        page = page_of(f06_p, last=(name == "fmondsp_glider"))
        # total mass: FLAAP object against the GRID POINT WEIGHT GENERATOR of the f06
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fe = nf.build_nastran_fe(str(deck_p), unsupported=unsup)
        m_f = float(fe.gpwg(0)["mass"])
        mm = N.read_f06_mass(str(f06_p), str(deck_p)) if True else {}
        m_n = mm.get("gpwg_mass")
        cases.append((name, m_f, m_n, page, n))
        for k in range(n):
            mode_n, f_n, gm = ref[k]
            f_f = fl[k]
            pairk = k
            mac, note, kind = None, "", ""
            if macres is not None:
                pj = macres["pair"].get(k)
                kind = macres["kind"][k]
                if pj is not None and pj < len(fl):
                    pairk, f_f = pj, fl[pj]
                mac = macres["mac"][k]
                note = macres["note"][k]
                if mac < UNMATCHED and macres["M"][k].max() < UNMATCHED:                      # no FLAAP mode looks like this Nastran mode: no frequency pair
                    mac = float(macres["M"][k].max())    # best MAC over all FLAAP modes of the run
                    pairk, f_f, note = -1, float("nan"), f"no match (best MAC {mac:.2f} < {UNMATCHED})"
            rows.append((name, k + 1, mode_n, f_n, pairk + 1, f_f, 100 * (f_f / f_n - 1) if f_f == f_f else float("nan"), mac if mac is not None else float("nan"),
                         kind or "-", note or "-", page))
    # text file in the config grammar
    data = {"kind_note": "FLAAP FE (model modal) against the real eigenvalues / eigenvectors of the Nastran f06 of each deck"}
    tbl = {"case": [r[0] for r in rows], "order": [r[1] for r in rows], "nastran_mode": [r[2] for r in rows],
           "nastran_hz": [r[3] for r in rows], "flaap_mode": [r[4] for r in rows], "flaap_hz": [r[5] for r in rows],
           "diff_percent": [r[6] for r in rows], "mac": [r[7] for r in rows], "mac_basis": [r[8] for r in rows],
           "mac_note": [r[9] for r in rows], "f06_page": [r[10] for r in rows]}
    txt = ["% FLAAP FE modes against the Nastran f06 of each deck (compare_modal.py). diff_percent = 100 (FLAAP - Nastran) / Nastran.",
           "% Pairing: by the largest MAC when the f06 prints eigenvectors (test_modes/), else by order. mac_basis: shape part used.",
           ""]
    txt.append("table modes")
    txt.append("  case  order  nastran_mode  nastran_hz  flaap_mode  flaap_hz  diff_percent  mac  mac_basis  mac_note  f06_page")
    for r in rows:
        mac = "nan" if r[7] != r[7] else f"{r[7]:.5f}"
        txt.append(f"  {r[0]}  {r[1]}  {r[2]}  {r[3]:.7g}  {r[4]}  {r[5]:.7g}  {('%+.5f' % r[6]) if r[6] == r[6] else 'nan'}  {mac}  {r[8]}  \"{r[9]}\"  {r[10]}")
    txt.append("end")
    txt.append("")
    txt.append("table mass")
    txt.append("  case  flaap_kg  nastran_gpwg_kg  diff_percent  f06_page_of_eigenvalues  n_modes_compared")
    for name, m_f, m_n, page, n in cases:
        d = f"{100 * (m_f / m_n - 1):+.5f}" if m_n else "nan"
        txt.append(f"  {name}  {m_f:.7g}  {('%.7g' % m_n) if m_n else 'nan'}  {d}  {page}  {n}")
    txt.append("end")
    (out_dir / "comparison_modal.txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt))
    figure(rows, out_dir / "comparison_modal.png")
    return rows, cases


LABEL = {"cofe_bar": "CBAR cantilever", "cofe_beam": "CBEAM cantilever", "pyn_beam_modes": "CBAR/CBEAM + CONM2",
         "bah_plane": "half airplane, RBE2/RBAR", "fmondsp_glider": "free-free glider, CBEAM/RBAR",
         "plate_0012": "CQUAD4 plate", "pazy_flex": "Pazy wing, flexible tip rod", "pazy_rigid": "Pazy wing, rigid tip rod",
         "pt145": "swept CBAR + CMASS2 (pt145)"}


def figure(rows, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    names = [c[0] for c in CASES][::-1]
    fig, (a, b) = plt.subplots(1, 2, figsize=(13, 5.0), sharey=True)
    for k, n in enumerate(names):
        rr = [r for r in rows if r[0] == n]
        d = np.maximum(np.abs([r[6] for r in rr]), 1e-5)
        a.plot(d, np.full(len(d), k), "o", ms=6, alpha=0.75, color="#2e9e5b", mec="k", mew=0.4)
        mm = [r[7] for r in rr if r[7] == r[7]]
        if mm:
            b.plot(np.maximum(1 - np.asarray(mm), 1e-6), np.full(len(mm), k), "s", ms=6, alpha=0.75, color="#2e9e5b", mec="k", mew=0.4)
        else:
            b.text(2e-6, k, "f06 has no eigenvectors", va="center", fontsize=8, color="#666")
    a.set_xscale("log")
    a.set_xlim(5e-6, 300)
    a.axvline(5, color="#c0392b", lw=1, ls="--")
    a.text(5.5, len(names) - 0.45, "5 %", color="#c0392b", fontsize=8)
    a.set_yticks(range(len(names)))
    a.set_yticklabels([LABEL[n] + f"  ({sum(1 for r in rows if r[0] == n)} modes)" for n in names], fontsize=8)
    a.set_xlabel("|FLAAP - Nastran| frequency [%]   (one dot per mode, floor 1e-5)")
    a.set_title("Frequency", fontsize=10)
    a.grid(alpha=0.3, which="both", axis="x")
    b.set_xscale("log")
    b.set_xlim(5e-7, 1)
    b.set_xlabel("1 - MAC with the Nastran eigenvector   (one dot per mode, floor 1e-6)")
    b.set_title("Mode shape", fontsize=10)
    b.grid(alpha=0.3, which="both", axis="x")
    fig.suptitle("FLAAP finite-element modes against MSC Nastran SOL 103 / 145 / 146 (left: frequency, right: MAC)", fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=140)


if __name__ == "__main__":
    main()
