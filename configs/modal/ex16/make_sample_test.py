"""Writes gvt_sample.unv, the made-up ground vibration test of the examples modal/ex16 and ex17 (not a measurement).

The "tested" plate differs from the model of the configs: Young's modulus 65 GPa instead of 70 GPa and a root fixture
of 9000 instead of 20000 N m/rad per metre.  24 accelerometers measure the motion normal to the plate, with 2 % noise;
the file is in millimetres and in the axes of the test rig (x along the span, y upstream).

    python configs/modal/ex16/make_sample_test.py
"""
from pathlib import Path

import numpy as np

from flaap.io.unv import write_unv
from flaap.launcher.builder import build_structure
from flaap.structures.modal import ModalModel

HERE = Path(__file__).resolve().parent
PLATE = {"structure": "plate", "plate_root_le": [0.0, 0.0, 0.0], "plate_tip_le": [0.25, 0.8, 0.0],
         "plate_root_chord": 0.40, "plate_tip_chord": 0.25, "thickness": 0.004, "clamp": ["y", 0.0],
         "plate_nchord": 8, "plate_nspan": 12, "poisson": 0.33, "material_density": 2700.0}


def main():
    m = build_structure({**PLATE, "young": 65e9, "clamp_spring": 9000.0, "nmodes": 5}, HERE, lambda *_: None)[0]
    rng = np.random.default_rng(7)
    X, pts = m.nodes, []
    for y in np.linspace(0.1, 0.8, 8):                                   # 8 rows of 3 sensors
        for c in (0.08, 0.5, 0.92):
            le, ch = 0.25 * y / 0.8, 0.40 - 0.15 * y / 0.8
            pts.append(int(np.argmin(np.hypot(X[:, 0] - le - c * ch, X[:, 1] - y))))
    w = m.shapes[pts, 2, :]
    w = w / np.abs(w).max(axis=0)
    w = w + 0.02 * rng.standard_normal(w.shape)
    sh = np.zeros((len(pts), 6, m.nmodes))
    sh[:, 2, :] = w
    rig = np.column_stack([X[pts, 1], -X[pts, 0], X[pts, 2]])            # rig axes: x along the span
    t = ModalModel(rig, sh, m.omega * (1 + 0.002 * rng.standard_normal(m.nmodes)), np.ones(m.nmodes),
                   node_ids=np.arange(101, 101 + len(pts)))
    write_unv(t, str(HERE / "gvt_sample.unv"), units="mm_kg_s", zeta=[0.008, 0.007, 0.010, 0.009, 0.012])


if __name__ == "__main__":
    main()
