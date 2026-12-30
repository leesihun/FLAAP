"""Turn the eigenvectors that an MSC Nastran SOL 103 / 145 / 146 f06 prints into a FLAAP modes.txt.

The file is read by FLAAP's modal / correlation route as the "test" modes (test_modes_file), so the route
computes MAC, pairs and frequency errors between the Nastran shapes and FLAAP's own finite-element shapes.

    python -X utf8 make_test_modes_from_f06.py <deck> <f06> <out modes.txt> [max_mode]

Only grid points that carry eigenvectors in the f06 are written (all of them for VECTOR = ALL; the printed
set for a SET request).  Grid coordinates come from the bulk deck (basic system, which is the output
system of every deck of this case).  Translations (and rotations for models of up to 100 grids); rigid-body modes (f = 0) are left out.  Nothing
here changes a number of the f06: eigenvalues and eigenvectors are copied as printed.
"""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
from flaap.io import nastran as N  # noqa: E402
from flaap.io.results_txt import write_result  # noqa: E402


def main(deck, f06, out, max_mode=None):
    ev = N.read_eigenvalues(f06)
    vec = N.read_eigenvectors(f06)
    grids = N.read_grids(deck)
    modes = [int(m) for m, f in zip(ev.mode, ev.freq_hz) if f > 1e-3 and (max_mode is None or m <= max_mode)
             and int(m) in vec]
    ids = vec[modes[0]][0]
    nodes = np.array([grids[int(g)] for g in ids])
    shapes = np.array([vec[m][1][:, :3] for m in modes])             # (nm, nn, 3)
    f_hz = np.array([ev.freq_hz[list(ev.mode).index(m)] for m in modes])
    gm = np.array([ev.gen_mass[list(ev.mode).index(m)] for m in modes])
    rot = np.array([vec[m][1][:, 3:] for m in modes])                # (nm, nn, 3)
    data = {"name": "nastran_f06", "structure": "nastran f06 eigenvectors", "sig": 7,
            "labels": [f"nastran mode {m}" for m in modes], "freq_hz": f_hz, "gen_mass": gm, "nodes": nodes,
            "shapes": shapes, "shape_scale": np.ones(len(modes)), "node_ids": ids.astype(int),
            "shape_scaling": "eigenvectors as printed in the f06 (not normalised)"}
    if len(ids) <= 100:                                              # small models: keep rotations (torsion modes)
        data["rotations"] = rot
    write_result(out, "modes", data, "Nastran eigenvectors from the f06 (test modes for the correlation route)")
    print(f"{out}: {len(modes)} modes (Nastran numbers {modes}), {len(ids)} grid points")


if __name__ == "__main__":
    a = sys.argv[1:]
    main(a[0], a[1], a[2], int(a[3]) if len(a) > 3 else None)
