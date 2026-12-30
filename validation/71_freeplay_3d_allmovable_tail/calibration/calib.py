import sys, os, tempfile, numpy as np
sys.path.insert(0, r'c:/Users/Lee/Desktop/Huni/FLAAP/validation/71_freeplay_3d_allmovable_tail')
sys.path.insert(0, r'c:/Users/Lee/Desktop/Huni/FLAAP')
import tail_deck as T
from flaap.io.nastran_fe import build_nastran_fe
from scipy.optimize import brentq, least_squares
tmp = tempfile.mkdtemp(dir='c:/tmp')
def freqs(nmodes=8, **kw):
    p = os.path.join(tmp, 'd.bdf'); open(p, 'w').write(T.deck(**kw))
    fe = build_nastran_fe(p)
    mm = fe.modes(nmodes)
    return np.asarray(mm.omega) / (2*np.pi)  # check units
if __name__ == '__main__':
    A, I1, I2, J = T.section_constants()
    print('EI', T.E_STEEL*I1, 'GJ', T.G_STEEL*J)
    f = freqs(m=0.5, I_theta=5e-4, d=0.0, I_hub=0.0, clamp_root=True, nel=40)
    print(f)
