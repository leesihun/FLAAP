"""Modes and grid point forces straight from a Nastran bulk deck (the shipped example configs/modal/ex19)."""
import csv
import math
from collections import defaultdict
from pathlib import Path

import numpy as np

from flaap.launcher import run_config

CFG = Path(__file__).resolve().parents[1] / "configs/modal/ex19/config_nastran_deck_modes.txt"


def test_modes_and_grid_forces_of_a_deck(tmp_path):
    s = run_config(CFG, output_dir=tmp_path, verbose=False)
    assert s["status"] == "ok"
    b = s["summary"]["grid_force_balance"] if "summary" in s else s["grid_force_balance"]
    theory = [1.875104 ** 2 / (2 * math.pi) * math.sqrt(EI / (4.05 * 2.0 ** 4)) for EI in (7875.0, 21875.0)]
    assert np.allclose(b["frequency_Hz"][:2], theory, rtol=2e-4)
    assert max(b["relative_residual"]) < 1e-9
    # the rows of a free grid add up to zero without the constraint rows; at the support the constraint closes the sum
    total, spc = defaultdict(lambda: np.zeros(6)), set()
    big = 0.0
    with (tmp_path / b["file"]).open() as f:
        for r in csv.DictReader(f):
            if r["sample"] != "1" or r["source"] == "residual":
                continue
            v = np.array([float(r[c]) for c in ("Fx", "Fy", "Fz", "Mx", "My", "Mz")])
            total[r["grid"]] += v
            big = max(big, np.abs(v).max())
            if r["source"] == "spc":
                spc.add(r["grid"])
    assert spc == {"1"}
    assert max(np.abs(v).max() for v in total.values()) < 1e-9 * big


def test_guyan_reduction_of_the_example_raises_the_frequencies_a_little(tmp_path):
    f = {}
    for red in ("none", "guyan"):
        txt = (CFG.parents[1] / "ex20/config_guyan_study.txt").read_text(encoding="utf8")
        txt = "\n".join(ln for ln in txt.splitlines() if not ln.startswith(("study_", "output_dir")))
        txt = txt.replace("spar_aset.bdf", (CFG.parents[1] / "ex20/spar_aset.bdf").as_posix())
        cfg = tmp_path / f"{red}.txt"
        cfg.write_text(txt + f"\nnastran_reduction {red}\n", encoding="utf8")
        s = run_config(cfg, output_dir=tmp_path / red, verbose=False)
        f[red] = np.array(s["summary"]["frequencies_hz"] if "summary" in s else s["frequencies_hz"])
    ratio = f["guyan"][:4] / f["none"][:4]
    assert np.all(ratio >= 1.0 - 1e-9) and np.all(ratio < 1.002) and ratio[3] > ratio[0]


def test_second_names_of_a_spline_are_the_same_function():
    """words_spec.SAME_CHOICE: Studio offers ips once, a case file may still say tps or rbf."""
    from flaap.launcher import words_spec as W
    from flaap.geometry import Surface, build_mesh
    from flaap.structures.spline import surface_spline

    same = W.SAME_CHOICE["spline"]
    assert set(same) | set(same.values()) <= set(W.values("spline"))
    mesh = build_mesh([Surface("w", [0, 0, 0], 0.5, [0.35, 1, 0], 0.3, nchord=4, nspan=6)])
    rng = np.random.default_rng(1)
    nodes = np.column_stack([0.8 * rng.random(15), rng.random(15), np.zeros(15)])
    for name, of in same.items():
        a, b = (surface_spline(mesh, nodes, m) for m in (name, of))
        for attr in ("h_colloc", "hx_colloc", "h_force"):
            assert np.allclose(getattr(a, attr), getattr(b, attr), atol=1e-5), (name, attr)
