"""NASTRAN-95 D11-03-1A (BAH wing, random gust): FLAAP RMS and N0 against d11031a.out p.114-116.
Run after:  python FLAAP_main.py --config .../config_d11031a_random_gust.txt  and  ..._dense_k.txt   (outputs in ../output/d11031a_k3, d11031a_dense).
Writes output/d11031a_compare.txt.  Units: deck lb / in; FLAAP results are SI (1 in = 0.0254 m, 1 in-lb = 0.112984829 N m)."""
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))
from flaap.io.results_txt import read_result                  # noqa: E402

OUT = HERE.parent / "output"
# d11031a.out (validation/research/benchmark_search_2026-12-13/2X_gust/NASTRAN95_D11031A_BAH_random/d11031a.out): line 3679/3680, 3731/3732, 3783/3784
REF = {"node11.uz": (3.099176E-01, 2.961935E-01, 0.0254, "DISPLACEMENT 11(3), p.114 lines 3679-3680 [in]"),
       "node9.uz": (2.961114E-01, 3.120188E-01, 0.0254, "DISPLACEMENT 9(3), p.115 lines 3731-3732 [in]"),
       "reaction11.mz": (1.665699E+04, 1.692268E+00, 0.0254 * 4.4482216152605, "SPCF 11(6), p.116 lines 3783-3784 [in-lb]")}
lines = ["% FLAAP vs NASTRAN-95 D11-03-1A printed XY-OUTPUT SUMMARY (RMS, N ZERO), per run"]
for run, desc in (("d11031a_k3", "MKAERO1 k = .02 .10 .50 of the deck, direct, cubic in k"), ("d11031a_dense", "18 k (0.005 .. 0.55), direct")):
    s = read_result(OUT / run / "results.txt")["summary"]
    lines.append(f"[{run}] {desc}")
    for key, (rms, n0, sc, what) in REF.items():
        v, r = s["rms"][key] / sc, s["N0"][key]
        lines.append(f"  {key:14s} RMS FLAAP {v:.6g}  Nastran-95 {rms:.6g}  ({100 * (v / rms - 1):+.2f} %)   N0 FLAAP {r:.6g}  Nastran-95 {n0:.6g}  ({100 * (r / n0 - 1):+.2f} %)   {what}")
(OUT / "d11031a_compare.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
print("\n".join(lines))
