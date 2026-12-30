"""Analytic regression: a divergence pole is not a control-reversal zero.

Run from any directory with ``python validation/check_reversal.py``.
This checks the root search, not the aerodynamic model's experimental accuracy.
"""
from pathlib import Path
import json
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from flaap.trim import reversal


def main():
    k = np.array([[1.0]])
    qe = np.array([1.0])
    cases = [
        # eta_delta=q/(1-q); effectiveness=1/(1-q), a pole only.
        ("pole_only", k, np.array([1.0]), 2.0, None),
        ("endpoint_at_divergence", k, np.array([1.0]), 1.0, None),
        # effectiveness=(1-2q)/(1-q), true reversal at q=0.5.
        ("zero_before_pole", k, np.array([-1.0]), 2.0, 0.5),
        ("zero_outside_sweep", k, np.array([-1.0]), 0.4, None),
        # Qee=-1: effectiveness=(1-q)/(1+q), no positive divergence.
        ("zero_without_divergence", -k, np.array([-2.0]), 2.0, 1.0),
        ("zero_pressure_range", k, np.array([-1.0]), 0.0, None),
    ]
    results = []
    for name, qee, row_e, q_max, expected in cases:
        actual = reversal(k, qee, qe, row_e, 1.0, q_max)
        ok = actual is None if expected is None else actual is not None and abs(actual - expected) < 1e-9
        results.append(dict(case=name, expected=expected, actual=actual, passed=bool(ok)))
        assert ok, results[-1]
    print(json.dumps(dict(passed=len(results), cases=results), indent=2))


if __name__ == "__main__":
    main()
