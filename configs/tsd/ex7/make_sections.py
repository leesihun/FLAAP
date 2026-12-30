"""Write the section files of this example from FLAAP's own NACA 4-digit formulas (no outside data).

    python make_sections.py        # rewrites root.dat, mid.dat, tip.dat next to this script

upper = z_c + t/2 and lower = z_c - t/2 at the same chord fraction x (vertical thickness, as the TSD solver uses
it), with t = flaap.aero.tsd.naca4_thickness (closed trailing edge) and z_c = flaap.aero.tsd_lifting.naca4_camber.
80 points per surface at cosine spacing.
"""
from pathlib import Path

import numpy as np

from flaap.aero.tsd import naca4_thickness
from flaap.aero.tsd_lifting import naca4_camber

HERE = Path(__file__).resolve().parent
N = 80


def surfaces(m, p, tc):
    x = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, N)))
    t = naca4_thickness(tc)(x)
    zc = naca4_camber(m, p)(x) if m > 0 else np.zeros_like(x)
    return x, zc + t / 2, zc - t / 2


def write_loop(path, name, m, p, tc):
    """One loop: trailing edge -> upper surface -> leading edge -> lower surface -> trailing edge."""
    x, zu, zl = surfaces(m, p, tc)
    rows = list(zip(x[::-1], zu[::-1])) + list(zip(x[1:], zl[1:]))
    path.write_text(name + "\n" + "".join(f"{a:.6f} {b:.6f}\n" for a, b in rows))


def write_blocks(path, name, m, p, tc):
    """Two blocks: upper surface leading edge -> trailing edge, blank line, lower surface leading edge -> trailing edge."""
    x, zu, zl = surfaces(m, p, tc)
    up = "".join(f"{a:.6f} {b:.6f}\n" for a, b in zip(x, zu))
    lo = "".join(f"{a:.6f} {b:.6f}\n" for a, b in zip(x, zl))
    path.write_text(f"{name}\n{N}. {N}.\n\n{up}\n{lo}")


if __name__ == "__main__":
    write_loop(HERE / "root.dat", "root: NACA 2412 from FLAAP formulas", 0.02, 0.4, 0.12)
    write_blocks(HERE / "mid.dat", "mid: NACA 1410 from FLAAP formulas", 0.01, 0.4, 0.10)
    write_loop(HERE / "tip.dat", "tip: NACA 0008 from FLAAP formulas", 0.0, 0.0, 0.08)
