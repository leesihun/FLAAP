"""Convergence of the DLM section model: plunge peak of the worst gust (rms plunge, filter read as in README) and the lift-curve
slope for the saved GAF tables of different aspect ratio, box counts and reduced-frequency lists.  CONSISTENCY CHECK.
Evaluated with check_hybrid.sigma (fine frequency grid), so the numbers are free of the line spacing of the FLAAP route.

usage: python -X utf8 check_convergence.py name=gaf_file:AR [...]
"""
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import check_hybrid as CH                                         # noqa: E402

if __name__ == "__main__":
    print("# table                      AR   boxes(chord x half span)  nk   CL_alpha/2pi   rms plunge 3 DOF [m]   2 DOF [m]")
    for arg in sys.argv[1:]:
        name, rest = arg.split("=")
        path, AR = rest.rsplit(":", 1)
        AR = int(AR)
        s = AR * 2 * CH.b / 2
        CH.tab = CH.Table(path, s)
        Q = CH.tab.Qs(0.0)
        cla = Q[0, 1].real / (2 * CH.b) / (2 * np.pi)
        print(f"  {name:26s} {AR:4d}  {len(CH.tab.k):4d}   {cla:10.4f}     {CH.sigma('dlm', ndof=3):.6f}          {CH.sigma('dlm', ndof=2):.6f}")
