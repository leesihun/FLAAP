"""Write flow_M0954.xyz and flow_M0954.q: the flow of make_flow.py as a PLOT3D grid and solution file.

    python make_plot3d.py          # rewrites the two files next to this script (under a minute)

As in many CFD models the length is in mm and the y axis points up (z to the left wing), so the config has to turn and
scale the file: tsd_mean_axes, tsd_mean_scale.  Two blocks (above and below the wing plane), Fortran unformatted,
4-byte reals; points far from the wing are blanked (IBLANK 0).  The solution holds density, momentum and total energy
in the usual PLOT3D units (free-stream density and speed of sound 1).
"""
import numpy as np
from make_flow import HERE, flow

from flaap.io import plot3d


def main():
    solver, fld, cp, near = flow()
    shape = (2, len(solver.u) - 1, len(solver.a), -1)                # blocks above and below, chordwise, spanwise, up
    pts, cp, near = fld.points.reshape(*shape, 3), cp.reshape(shape), near.reshape(shape)
    keep = np.ix_(*(np.flatnonzero(near.any(axis=tuple({0, 1, 2, 3} - {k}))) for k in (0, 1, 2, 3)))
    pts, cp, near = pts[keep], cp[keep], near[keep]
    m, g = solver.mach, solver.gamma
    p = 1 / g + 0.5 * m ** 2 * cp
    rho = (g * p) ** (1 / g)                                        # isentropic
    u = np.sqrt(np.maximum(m ** 2 + 2 / (g - 1) * (1 - g * p / rho), 0))
    q = np.stack([rho, rho * u, 0 * u, 0 * u, p / (g - 1) + 0.5 * rho * u ** 2])
    grid = np.stack([pts[..., 0], pts[..., 2], -pts[..., 1]]) * 1000.0         # x aft, y up, z to the left; mm
    plot3d.write(HERE / "flow_M0954.xyz", list(grid.swapaxes(0, 1)), dtype="f4", iblank=list(near))
    plot3d.write(HERE / "flow_M0954.q", list(q.swapaxes(0, 1)), dtype="f4", mach=m)
    print(near.sum(), "of", near.size, "points, blocks", near.shape[1:])


if __name__ == "__main__":
    main()
