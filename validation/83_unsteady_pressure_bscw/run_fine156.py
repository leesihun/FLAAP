"""Time-linearised TSD pitch response of the BSCW with 156 chordwise cells (resolves the nose taps; the launcher's
finite-amplitude periodic solver is too heavy for it).  Writes output/fine156.npz for compare_bscw.py.
usage: python run_fine156.py [nchord=156] [coefficients=ames]"""
import sys
from pathlib import Path
import numpy as np
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[1]))
from flaap.aero.tsd_lifting import LiftingTSDSolver
from flaap.aero.sections import read_section_file, SectionField
from flaap.geometry import Surface

nx = int(sys.argv[1]) if len(sys.argv) > 1 else 156
coef = sys.argv[2] if len(sys.argv) > 2 else "ames"
c = .4064; b = c / 2
k = 2 * np.pi * 10 * b / (387.332 * .3048)
grid = Surface("BSCW", (0, 0, 0), c, (0, 2 * c, 0), c)
sec = lambda y: read_section_file(str(here / f"input/sections/bscw_y{y}.dat"))
fld = SectionField([(0., sec(.5)), (.5 / 32, sec(.5)), (.6, sec(19.2)), (30 / 32, sec(30.)), (1., sec(30.))])
s = LiftingTSDSolver(grid, .70, None, sections=fld, alpha_deg=3., gamma=1.113, nchord=nx, nspan=10, nz=22,
                     conservative_thickness=False, coefficients=coef, flux_scheme="eo", n_up=15, n_down=17, n_out=10)
st = s.steady(maxiter=26, ptc_maxiter=35, verbose=True)
s.require_converged_mean_flow()
pitch = lambda x, y: (.3 * c - x, -np.ones_like(x))
u, l = s.unsteady_surfaces(k, b, pitch)           # per radian of pitch
(here / "output").mkdir(exist_ok=True)
np.savez_compressed(here / f"output/fine{nx}_{coef}.npz", upper=u * np.pi / 180, lower=l * np.pi / 180, x=s.wing_xi[0],
                    eta=s.wing_eta, k=k, steady=st.residuals, linear=s.last_linear_residual)
print("steady residual", st.residuals[-1], "linear residual", s.last_linear_residual)
