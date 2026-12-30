"""Time-linearised TSD pitch response of the BSCW, with or without the turbulent boundary layer (tsd_reynolds).
The launcher runs the same viscous response (input/config_bscw_tab863_ames_viscous.txt, tsd_pitch_order 0; equal to
output/lin_viscous_nx24.npz); this script calls the solver directly for the sensitivity runs (Re, transition, grid),
the same way as run_fine156.py (small-oscillation response
per radian, written per degree).  Conditions: M 0.70, alpha 3 deg, 10 Hz, axis 0.30 c, gamma 1.113, ames coefficients,
sections of input/sections.  Writes output/lin_<tag>.npz, read by compare_bscw.py.
usage: python run_viscous.py NX [inviscid | viscous [RE [TRANSITION]]]    (NX = chordwise cells, 24 = the config grid)
  viscous: Re_c 3.418e6 on the chord 0.4064 m, transition at 0.075 c (same values as input/config_bscw_tab863_ames_viscous.txt)
"""
import sys
from pathlib import Path
import numpy as np
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[1]))
from flaap.aero.tsd_lifting import LiftingTSDSolver
from flaap.aero.tsd_viscous import ViscousOptions
from flaap.aero.sections import read_section_file, SectionField
from flaap.geometry import Surface

nx = int(sys.argv[1]) if len(sys.argv) > 1 else 24
visc = len(sys.argv) > 2 and sys.argv[2] == "viscous"
RE = float(sys.argv[3]) if len(sys.argv) > 3 else 3.418e6
TRANS = float(sys.argv[4]) if len(sys.argv) > 4 else 0.075
c = .4064; b = c / 2
k = 0.10814469769568202                                # = 2 pi 10 Hz b / U, as in the configs
grid = Surface("BSCW", (0, 0, 0), c, (0, 2 * c, 0), c)
sec = lambda y: read_section_file(str(here / f"input/sections/bscw_y{y}.dat"))
fld = SectionField([(0., sec(.5)), (.5 / 32, sec(.5)), (.6, sec(19.2)), (30 / 32, sec(30.)), (1., sec(30.))])
extra = {} if nx <= 24 else dict(n_up=15, n_down=17, n_out=10)          # launcher defaults 12 / 14 / 10 at nx 24
s = LiftingTSDSolver(grid, .70, None, sections=fld, alpha_deg=3., gamma=1.113, nchord=nx, nspan=10, nz=22,
                     conservative_thickness=False, coefficients="ames", flux_scheme="eo",
                     viscous=ViscousOptions(reynolds=RE, length=c, transition=TRANS) if visc else None, **extra)
st = s.steady(maxiter=26, ptc_maxiter=35, verbose=True)
s.require_converged_mean_flow()
pitch = lambda x, y: (.3 * c - x, -np.ones_like(x))
u, l = s.unsteady_surfaces(k, b, pitch)                # per radian of pitch
tag = f"{'viscous' if visc else 'inviscid'}_nx{nx}" + (f"_re{RE:g}_tr{TRANS:g}" if visc and len(sys.argv) > 3 else "")
(here / "output").mkdir(exist_ok=True)
np.savez_compressed(here / f"output/lin_{tag}.npz", upper=u * np.pi / 180, lower=l * np.pi / 180, x=s.wing_xi[0],
                    eta=s.wing_eta, k=k, steady=st.residuals, linear=s.last_linear_residual, CL=st.CL,
                    cp_steady=st.cp)
print(tag, "steady residual", st.residuals[-1], "linear residual", s.last_linear_residual, "CL", st.CL)
