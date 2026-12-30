"""PK method: a branch whose reduced frequency is above the GAF table at low speed is found again where it enters the table."""
import numpy as np

from flaap.aero.gaf import GAFTable
from flaap.flutter import pk_method


def test_branch_above_the_table_is_recovered():
    # Two modes (3 and 25 Hz), table up to k = 3: mode 2 is above it below 2 pi 25 / 3 = 52 m/s, where the extrapolated
    # cubic GAFs have no root.  (Without the recovery 7 of the 46 speeds above 70 m/s stayed lost.)
    r = np.random.default_rng(76)
    A0, A1, A2, A3 = [r.normal(size=(2, 2)) for _ in range(4)]
    k = np.array([0.001, .5, 1, 1.5, 2, 2.5, 3.])
    Q = np.array([2 * A0 + 1j * x * (-2 * np.eye(2) + .3 * A1) - x**2 * A2 + 2 * (1j * x)**3 * A3 for x in k])
    w = 2 * np.pi * np.array([3.0, 25.0])
    res = pk_method(10 * np.eye(2), np.diag(10 * w**2), GAFTable(k, Q, None, 0.0, 1.0, ["a", "b"]), 1.2, np.arange(10, 301, 5.0))
    V = res.V[:, 0]
    assert not res.converged[V < 50, 1].all()          # the precondition of this test
    assert res.converged[V > 70].all()
