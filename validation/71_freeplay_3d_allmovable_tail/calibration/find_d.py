import sys; sys.path.insert(0, r"c:/Users/Lee/Desktop/Huni/FLAAP/validation/71_freeplay_3d_allmovable_tail")
import numpy as np, tail_deck as T, tail_run as TR
from scipy.optimize import brentq
cfg = r"c:/Users/Lee/Desktop/Huni/FLAAP/validation/71_freeplay_3d_allmovable_tail/input/config_tail_flutter_lco_df.txt"
Itot = T.KS / (2 * np.pi * 7.5) ** 2
def vf(d):
    p = r"c:/tmp/find_d.bdf"
    open(p, "w").write(T.deck(0.59292, 2.7961e-3, d, Itot - 2.7961e-3 * T.L, nel=40, J_scale=5.5611, I_flap_scale=0.998))
    m, rho, v, case = TR.get_plant(cfg, r"c:/tmp/vf_x", overrides={"structure_file": p, "animation": False})
    K = np.array([e.K_nom for e in m.elements])
    x = m.flutter_speed(rho, K, (2, 60), 200)[0]
    print(d, x, flush=True); return x - 23.0
d = brentq(vf, 0.004, 0.007, xtol=2e-5)
print("D_FOR_23", d)
