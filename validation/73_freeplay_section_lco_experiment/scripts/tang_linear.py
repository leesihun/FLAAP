"""Linear checks of the Tang & Dowell 2016 section (Table 4 -> FLAAP): coupled in-vacuo frequencies and the linear flutter speed
and frequency (flap stiffness K_beta, no freeplay) for the main case and the two input sensitivities.  Writes output/tang_linear.json.
Python API on the same plant as config_tang_*.txt (the freeplay route reports the flutter speed but not its frequency).
Usage (repo root): python -X utf8 validation/73_freeplay_section_lco_experiment/scripts/tang_linear.py"""
import sys, os, json
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", ".."))); sys.path.insert(0, HERE)
import numpy as np, scipy.linalg as sl
from scipy.optimize import brentq
import tang_params as T
from flaap.models.typical_section import section_system
from flaap.nonlinear import NonlinearAeroelastic, Freeplay

out = {}
for tag, mt, rho in (("main", 3.525, 1.225), ("mh3625", 3.625, 1.225), ("rho1.18", 3.525, 1.18), ("rho1.20", 3.525, 1.20)):
    sec = T.section(m_total=mt, rho=rho)
    M, C, K = sec.matrices()
    w = np.sqrt(np.sort(sl.eigh(K, M, eigvals_only=True))) / 2 / np.pi
    sysm, _ = section_system(sec, flap="structural")
    m = NonlinearAeroelastic(sysm, "beta", Freeplay(sec.K_beta, np.radians(T.DELTA_DEG)))
    f = lambda V: m.stability(V, rho, [sec.K_beta])[0][0]
    Vf = brentq(f, 15, 40, xtol=1e-5)
    ff = m.stability(Vf, rho, [sec.K_beta])[1][0] / 2 / np.pi
    out[tag] = dict(m_total=mt, rho=rho, vacuum_hz=[float(x) for x in w], Vf=float(Vf), f_flutter_hz=float(ff))
    print(tag, out[tag])
json.dump(out, open(os.path.join(HERE, "..", "output", "tang_linear.json"), "w"), indent=1)
