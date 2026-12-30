import sys; sys.path.insert(0, r"c:/Users/Lee/Desktop/Huni/FLAAP/validation/research/run_2026-12-16/freeplay3d/scripts")
import numpy as np
from calib import *
tgt = np.array([4.0, 25.1, 27.75])
def res(p, d_fixed=None):
    m, It, d = p
    f = freqs(nmodes=4, m=m, I_theta=It, d=d, I_hub=0.0, clamp_root=True, nel=40)
    return f[:3] - tgt
for d0 in (0.0, 0.01, 0.02, 0.04):
    for It0 in (5e-4, 1e-3):
        try:
            r = least_squares(lambda p: res([p[0], p[1], abs(p[2])]) / tgt, [0.5, It0, d0 + 1e-3], x_scale=[0.5, 5e-4, 0.01], xtol=1e-12, ftol=1e-12)
            print(d0, It0, r.x, r.cost, res([r.x[0], r.x[1], abs(r.x[2])]))
        except Exception as e:
            print('fail', d0, It0, e)
