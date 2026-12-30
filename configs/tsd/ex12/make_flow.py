"""Write flow_M0954.txt, the steady flow file of this example, with FLAAP's own steady TSD solver (no outside data).

    python make_flow.py            # rewrites flow_M0954.txt next to this script (under a minute)

A CFD program would write such a file in a real case: x y z and the pressure coefficient at points around the wing.
The flow is that of config_agard_direct.txt (AGARD 445.6, M 0.954, 1 deg, NACA 65A004), so the two configs must give
the same flutter point.
"""
from pathlib import Path

import numpy as np

from flaap.aero.tsd_background import FlowField, field_of, write_field
from flaap.aero.tsd_lifting import LiftingTSDSolver
from flaap.launcher.builder import build_case
from flaap.launcher.parser import parse_config
from flaap.launcher.runner import _tsd_surface, tsd_grid_options, tsd_steady_options, tsd_thickness
from flaap.launcher.specs import resolve

HERE = Path(__file__).resolve().parent


def flow():
    """``(solver, flow field, cp, points near the wing)``."""
    pc = parse_config(HERE / "config_agard_direct.txt")
    v, _ = resolve(pc)
    case = build_case(v, HERE)
    surf = _tsd_surface(case)
    solver = LiftingTSDSolver(surf, case.mach, tsd_thickness(v["tsd_thickness"]), alpha_deg=v["tsd_alpha"],
                              **tsd_grid_options(v))
    solver.steady(**tsd_steady_options(v))
    fld = field_of(solver)
    m2, g = solver.mach ** 2, solver.gamma
    ratio = (1 + 0.5 * (g - 1) * m2) / (1 + 0.5 * (g - 1) * (m2 + solver.beta_x * fld.value))
    cp = (ratio ** (g / (g - 1)) - 1) * 2 / (g * m2)               # isentropic, local Mach number^2 = M^2 + beta_x phi_x
    p, c = fld.points, surf.root_chord
    near = (p[:, 0] > -2 * c) & (p[:, 0] < 5 * c) & (p[:, 1] < 3.5 * c) & (np.abs(p[:, 2]) < 3 * c)
    return solver, fld, cp, near


def main():
    solver, fld, cp, near = flow()
    write_field(HERE / "flow_M0954.txt", FlowField(solver.mach, fld.points[near], cp[near], "cp"),
                "Steady flow around the AGARD 445.6 wing (NACA 65A004) at M 0.954 and 1 deg, x y z in m\n"
                "computed by FLAAP's steady TSD solver with make_flow.py; stands for a CFD result")
    print(near.sum(), "points, CL", round(float(solver.mean_flow.CL), 5))


if __name__ == "__main__":
    main()
