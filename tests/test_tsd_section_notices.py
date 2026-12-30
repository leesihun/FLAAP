"""The 'chord line inclined' notice of a section file (CFG-TSD-010) appears only above 0.01 deg."""
import numpy as np

from flaap.launcher.main import preflight


def _section_file(path, tilt_deg):
    x = 0.5 * (1 - np.cos(np.linspace(0, np.pi, 61)))
    t = 0.6 * 0.12 * (0.2969 * np.sqrt(x) - 0.126 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1036 * x**4)
    tilt = -x * np.tan(np.radians(tilt_deg))
    rows = [f"{a:.6f} {b + c:.6f}" for a, b, c in zip(x, t, tilt)]
    rows += [f"{a:.6f} {-b + c:.6f}" for a, b, c in zip(x, t, tilt)]
    path.write_text("naca0012 tilted\n" + "\n".join(rows) + "\n")


def _cfg(tmp_path, tilt_deg):
    _section_file(tmp_path / "sec.dat", tilt_deg)
    p = tmp_path / "c.txt"
    p.write_text("model tsd\nmode steady\nsymmetry symmetric\n"
                 "surface1 wing, 0,0,0, 0.14, 0.06,0.07,0, 0.05, 12, 8\n"
                 "mach 0.8\nalpha 1.0\ntsd_sections 0 sec.dat 1 sec.dat\ntsd_nx 24\ntsd_ny 8\n")
    return p


def _codes(p):
    return [d.code for d in preflight(p)[-1].diagnostics]


def test_negligible_chord_inclination_is_not_reported(tmp_path):
    assert "CFG-TSD-010" not in _codes(_cfg(tmp_path, 0.0005))


def test_real_chord_inclination_is_reported(tmp_path):
    assert "CFG-TSD-010" in _codes(_cfg(tmp_path, 1.0))
