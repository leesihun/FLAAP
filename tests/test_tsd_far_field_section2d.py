"""TSD far-field cell limit (far_cell / far_growth) and the true 2-D section mode (section2d)."""
import numpy as np
import pytest

from flaap.aero.tsd import TSDSolver, rigid_mode_funcs, _cells_for_growth, _stretch
from flaap.geometry import Surface


def _wing(semispan):
    return Surface("w", (0, 0, 0), 1.0, (0, semispan, 0), 1.0, nchord=10, nspan=4)


def test_default_domain_keeps_its_grid_and_a_large_one_gets_more_cells():
    # AGARD 445.6 proportions (semispan 1.37 root chords): the default far-field cells are not touched
    base = TSDSolver(_wing(1.37), 0.8, None, far_cell=None).shape
    assert TSDSolver(_wing(1.37), 0.8, None).shape == base == (51, 20, 22)
    big = TSDSolver(_wing(10.0), 0.8, None)
    off = TSDSolver(_wing(10.0), 0.8, None, far_cell=None)
    assert big.shape[2] > off.shape[2] and big.shape[1] > off.shape[1]
    assert np.diff(big.zeta)[-1] <= 1.5 + 1e-9 and np.diff(off.zeta)[-1] > 3.0      # 4.6-chord outer cell before


def test_far_growth_bounds_the_ratio_and_validates():
    n = _cells_for_growth(0.025, 20.0, 21, 1.1)
    s = _stretch(0.025, 20.0, n)
    assert s[1] / s[0] <= 1.1 + 1e-9 and n > 21
    assert _cells_for_growth(0.025, 3.0, 21, None, None) == 21
    with pytest.raises(ValueError):
        TSDSolver(_wing(1.0), 0.5, None, far_growth=1.0)
    with pytest.raises(ValueError):
        TSDSolver(_wing(1.0), 0.5, None, far_cell=-1.0)


def test_section2d_rejects_swept_or_tapered_wings():
    with pytest.raises(ValueError, match="section2d"):
        TSDSolver(Surface("w", (0, 0, 0), 1.0, (0.3, 1.0, 0), 1.0, nchord=4, nspan=2), 0.5, None, section2d=True)
    with pytest.raises(ValueError, match="section2d"):
        TSDSolver(Surface("w", (0, 0, 0), 1.0, (0, 1.0, 0), 0.5, nchord=4, nspan=2), 0.5, None, section2d=True)


def test_section2d_matches_theodorsen_and_is_independent_of_y():
    from scipy.special import kv
    sol = TSDSolver(_wing(1.0), 0.01, None, section2d=True, nchord=32, nspan=3, nz=30, z_top=30.0,
                    x_up=12.0, x_down=20.0, n_up=20, n_down=20)
    funcs, _ = rigid_mode_funcs(-0.5)
    k, b, a = 0.3, 0.5, -2.0
    Q, _, dcp = sol.generalized_forces(k, b, funcs)
    assert np.abs(dcp[0] - dcp[-1]).max() < 1e-9 * np.abs(dcp).max()               # no spanwise variation
    z = 1j * k
    C = kv(1, z) / (kv(0, z) + kv(1, z))
    w, q = k / b, 0.5
    # Theodorsen lift per unit span for pitch about x = b a from mid-chord (e^{i w t}); TSD sign convention of Q
    ad, add = 1j * w, -w * w
    L = np.pi * b * b * (1 * ad - b * a * add) + 2 * np.pi * b * C * (1 + b * (0.5 - a) * ad)
    assert abs(Q[0, 1] - L / q) / abs(L / q) < 0.03
    assert Q.shape == (2, 2)
