"""Decode the Goland controller (MATLAB ss object) straight from data/Goland_Cont_nO4_lpf.mat.

The .mat holds an MCOS object; the A, B, C, D doubles sit uncompressed in the __function_workspace__ byte
stream, column-major, behind miMATRIX headers that carry the dimensions (A 5x5, B 5x1, C 1x5, D 1x1).
Run with:  python -I make_controller.py <mat> <out.npz>
Nothing from the .mat is executed; only numbers are read.
"""
import sys
import numpy as np
import scipy.io as sio

mat, out = sys.argv[1], sys.argv[2]
fw = sio.loadmat(mat)["__function_workspace__"].tobytes()
i32 = np.frombuffer(fw, dtype="<i4")


def find_dims(rows, cols):
    """byte offsets of the data of the miMATRIX elements whose dims element is (rows, cols)."""
    hits = []
    for i in range(len(i32) - 12):
        # dims sub-element: int32 (5), 8 bytes, rows, cols; empty name (1, 0); data tag 9 (miDOUBLE), n*8 bytes
        if (i32[i] == 5 and i32[i + 1] == 8 and i32[i + 2] == rows and i32[i + 3] == cols
                and i32[i + 4] == 1 and i32[i + 5] == 0 and i32[i + 6] == 9 and i32[i + 7] == rows * cols * 8):
            hits.append((i + 8) * 4)
    return hits


res = {}
for name, (r, c) in {"A": (5, 5), "B": (5, 1), "C": (1, 5), "D": (1, 1)}.items():
    h = find_dims(r, c)
    print(name, (r, c), "candidates at byte offsets", h)
    res[name] = [np.frombuffer(fw, dtype="<f8", count=r * c, offset=o).reshape((r, c), order="F") for o in h]

# stream order of the ss properties is A, B, C, D, ...: take the first hit of each (later hits are other fields)
assert all(res[k] for k in "ABCD")
A, B, C, D = (res[k][0] for k in "ABCD")
np.set_printoptions(precision=12, linewidth=160)
print("A")
print(A)
print("B^T", B.T)
print("C", C)
print("D", D)
np.savez(out, A=A, B=B, C=C, D=D)
print("wrote", out)
