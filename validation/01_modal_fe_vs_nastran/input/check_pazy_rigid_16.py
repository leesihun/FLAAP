"""MAC of the ten Nastran modes of the rigid-tip-rod Pazy deck against the first 16 FLAAP modes (output/pazy_rigid_16).

    python -X utf8 check_pazy_rigid_16.py   -> ../output/pazy_rigid_mac16.txt

Question: does a FLAAP mode look like the Nastran mode 8 (215.7 Hz, a local trailing-edge panel mode)? Translations at all
6991 grids, MAC = (a.b)^2 / (a.a b.b), no pairing, no subspace.
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from flaap.io.results_txt import read_result  # noqa: E402

t = read_result(str(HERE / "test_modes/pazy_rigid_nastran_modes.txt"), "modes")
f = read_result(str(HERE.parent / "output/pazy_rigid_16/modes.txt"), "modes")
ti, fi = np.asarray(t["node_ids"]), np.asarray(f["node_ids"])
c = np.intersect1d(ti, fi)
a, b = np.argsort(ti), np.argsort(fi)
ia, ib = a[np.searchsorted(ti[a], c)], b[np.searchsorted(fi[b], c)]
T = np.asarray(t["shapes"], float)[:, ia].reshape(len(t["freq_hz"]), -1)
F = np.asarray(f["shapes"], float)[:, ib].reshape(len(f["freq_hz"]), -1)
T /= np.linalg.norm(T, axis=1)[:, None]
F /= np.linalg.norm(F, axis=1)[:, None]
M = (T @ F.T) ** 2
lines = ["% MAC of the Nastran modes (rows, f06 of the rigid-tip-rod Pazy deck) against the first 16 FLAAP modes (columns)",
         "% flaap_hz: " + " ".join(f"{x:.2f}" for x in f["freq_hz"]),
         "", "table mac16", "  nastran_mode  nastran_hz  best_flaap_mode  best_mac  " + "  ".join(f"f{j + 1}" for j in range(M.shape[1]))]
for i in range(M.shape[0]):
    lines.append(f"  {i + 1}  {t['freq_hz'][i]:.4f}  {int(M[i].argmax()) + 1}  {M[i].max():.4f}  " + "  ".join(f"{x:.3f}" for x in M[i]))
lines.append("end")
(HERE.parent / "output/pazy_rigid_mac16.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
print("\n".join(lines))
