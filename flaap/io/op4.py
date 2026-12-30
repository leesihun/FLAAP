"""Nastran OUTPUT4 (``.op4``) matrix files: writer (dense) and reader (dense and sparse) for the formatted
(ASCII) format.

Supported variant
-----------------
* formatted (ASCII) file, **non-sparse** column records (``BIGMAT = FALSE``): one string per column from
  the first to the last non-zero row, null columns left out;
* reader only: the **sparse** column records (``IROW = 0``) with their strings, ``BIGMAT`` FALSE (header ``IS``:
  ``L = IS // 65536 - 1`` words from row ``IS - 65536 (L + 1)``) and TRUE (negative NROW; header ``L + 1, IROW``);
* real and complex matrices; the writer always writes **double precision** (type 2 / type 4) with the
  ``1P,3E23.16`` format, the reader also takes single precision files (type 1 / 3, ``1P,5E16.9``);
* several matrices per file (the way ``OUTPUT4`` / ``INPUTT4`` handle one unit).

Binary files are read by :func:`flaap.aero.gaf_io.read_op4_binary`.  The sparse reader was checked against the
dense / sparse / BIGMAT twins Nastran wrote for pyNastran's tests (all nine matrices equal).

Layout (MSC Nastran DMAP Programmer's Guide, module OUTPUT4, "format of the formatted file"; the same
layout is what the open-source pyNastran ``op4`` reader / writer uses)::

    record 1      NCOL NR NF NTYPE NAME FORMAT        (4I8, 2A4, format of the values)
    per column    ICOL IROW NW                        (3I8)
                  A(IROW) ... A(IROW + n - 1)         (1P,3E23.16: three values per line)
    last record   NCOL+1  1  1                        (3I8)
                  1.0                                 (one value)

``NF`` = form (1 square, 2 rectangular, 6 symmetric), ``NTYPE`` = 1 real single, 2 real double, 3 complex
single, 4 complex double.  ``NW`` counts the values of the record: the number of rows of the string for a
real matrix, twice that for a complex one (real and imaginary parts alternate).  Exponents of three digits
are written the Fortran way without the letter (``1.0000000000000000+100``) so that every value keeps its
23 columns.
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

__all__ = ["OP4Matrix", "write_op4", "read_op4", "read_op4_matrices", "op4_form"]

FORMS = {1: "square", 2: "rectangular", 3: "diagonal", 4: "lower triangular", 5: "upper triangular",
         6: "symmetric", 8: "identity"}
_VALUE_FORMAT = "1P,3E23.16"
_PER_LINE, _WIDTH = 3, 23


@dataclass
class OP4Matrix:
    name: str
    data: np.ndarray          # (nrow, ncol) float64 or complex128
    form: int = 2
    type: int = 2


def op4_form(a) -> int:
    """Form code written for ``a``: 6 symmetric, 1 square, 2 rectangular."""
    a = np.asarray(a)
    if a.ndim == 2 and a.shape[0] == a.shape[1]:
        return 6 if a.shape[0] > 0 and np.array_equal(a, a.T) else 1
    return 2


def _check_name(name: str) -> str:
    n = str(name).strip().upper()
    if not (1 <= len(n) <= 8) or not n[0].isalpha() or not n.isalnum():
        raise ValueError(f"OP4 matrix name {name!r}: 1 to 8 letters / digits, starting with a letter")
    return n


def _e23(x: float) -> str:
    s = "%23.16E" % x
    mant, ex = s.split("E")
    if len(ex) > 3:                               # three-digit exponent: Fortran drops the 'E'
        s = (mant.strip() + ex).rjust(_WIDTH)
    return s


def _values(v: np.ndarray) -> str:
    """Values in ``1P,3E23.16`` records (three per line)."""
    a = np.abs(v)
    wide = bool(np.any((a >= 1e100) | ((a > 0) & (a < 1e-99))))
    f = _e23 if wide else (lambda x: "%23.16E" % x)
    return "".join("".join(f(x) for x in v[i:i + _PER_LINE]) + "\n" for i in range(0, v.size, _PER_LINE))


def _matrix_text(name: str, a, form: int | None) -> str:
    a = np.asarray(a)
    if a.ndim == 1:
        a = a[:, None]
    if a.ndim != 2:
        raise ValueError(f"OP4 matrix {name}: a 2-D array is needed, got shape {a.shape}")
    cplx = np.iscomplexobj(a)
    a = a.astype(np.complex128 if cplx else np.float64)
    if not np.all(np.isfinite(a)):
        raise ValueError(f"OP4 matrix {name}: non-finite values cannot be written")
    nrow, ncol = a.shape
    form = op4_form(a) if form is None else int(form)
    nr = -nrow if nrow > 65535 else nrow
    out = ["%8i%8i%8i%8i%-8s%s\n" % (ncol, nr, form, 4 if cplx else 2, _check_name(name), _VALUE_FORMAT)]
    for j in range(ncol):
        nz = np.flatnonzero(a[:, j])
        if nz.size == 0:
            continue                                               # null column: no record
        i0, i1 = int(nz[0]), int(nz[-1]) + 1
        seg = a[i0:i1, j]
        if cplx:
            v = np.empty(2 * seg.size)
            v[0::2], v[1::2] = seg.real, seg.imag
        else:
            v = seg
        out.append("%8i%8i%8i\n" % (j + 1, i0 + 1, v.size))
        out.append(_values(v))
    out.append("%8i%8i%8i\n" % (ncol + 1, 1, 1))
    out.append(_values(np.array([1.0])))
    return "".join(out)


def write_op4(path, matrices, forms: dict | None = None) -> Path:
    """Write matrices to a formatted OUTPUT4 file.

    ``matrices``: ``{name: array}`` or a list of ``(name, array)`` / :class:`OP4Matrix` (written in that
    order).  ``forms``: optional ``{name: form code}``; default from the matrix (:func:`op4_form`)."""
    items = []
    if isinstance(matrices, dict):
        matrices = list(matrices.items())
    for m in matrices:
        if isinstance(m, OP4Matrix):
            items.append((m.name, m.data, m.form))
        else:
            items.append((m[0], m[1], (forms or {}).get(m[0])))
    path = Path(path)
    with open(path, "w", encoding="ascii", newline="\n") as f:
        for name, a, form in items:
            f.write(_matrix_text(name, a, form))
    return path


_FIX_EXP = re.compile(r"(?<=[0-9.])([+-]\d+)$")


def _float(s: str) -> float:
    s = s.strip().replace("D", "E").replace("d", "E")
    if "E" not in s and "e" not in s:
        s = _FIX_EXP.sub(r"E\1", s)                # 1.0000000000000000+100
    return float(s)


def _ints(line: str, n: int):
    try:
        return [int(line[8 * i:8 * i + 8]) for i in range(n)]
    except ValueError:
        v = line.split()
        return [int(x) for x in v[:n]]


def read_op4_matrices(path, sparse: bool = False) -> list[OP4Matrix]:
    """All matrices of a formatted OUTPUT4 file (in file order).  ``sparse``: ``data`` is a scipy CSC matrix."""
    lines = Path(path).read_text(encoding="ascii", errors="replace").splitlines()
    res, p = [], 0
    while p < len(lines):
        head = lines[p]
        p += 1
        if not head.strip():
            continue
        ncol, nrow, form, typ = _ints(head, 4)
        name = head[32:40].strip()
        spec = re.search(r"(\d+)\s*[EDed]\s*(\d+)\.(\d+)", head[40:])
        per, width = (int(spec.group(1)), int(spec.group(2))) if spec else ((3, 23) if typ in (2, 4) else (5, 16))
        if ncol < 0:
            raise NotImplementedError(f"{path}: matrix {name}: negative NCOL is not supported")
        if typ not in (1, 2, 3, 4):
            raise ValueError(f"{path}: matrix {name}: unknown type {typ}")
        big = nrow < 0 or abs(nrow) > 65535
        nrow = abs(nrow)
        cplx = typ in (3, 4)
        words = 2 if typ in (2, 4) else 1                         # words per real number
        parts = []                                                # (column, first row, values)

        def take(n, p0):
            """``n`` real numbers from line ``p0`` on, and the line after them."""
            m = -(-n // per)
            x = []
            for line in lines[p0:p0 + m]:
                x.extend(_float(line[i:i + width]) for i in range(0, len(line.rstrip()), width))
            if len(x) < n:
                raise ValueError(f"{path}: matrix {name}: column {icol} has {len(x)} of {n} values")
            v = np.asarray(x[:n])
            return (v[0::2] + 1j * v[1::2] if cplx else v), p0 + m

        def put(row, v):
            if not 1 <= icol <= ncol or row < 1 or row - 1 + v.size > nrow:
                raise ValueError(f"{path}: matrix {name}: column {icol} rows {row}..{row - 1 + v.size} > {nrow}")
            parts.append((icol - 1, row - 1, v))
        while True:
            if p >= len(lines):
                raise ValueError(f"{path}: matrix {name}: end of file before the closing record")
            icol, irow, nw = _ints(lines[p], 3)
            p += 1
            if icol > ncol:                                        # closing record (one value 1.0)
                p += -(-nw // per)
                break
            if irow != 0:
                v, p = take(nw, p)
                put(irow, v)
                continue
            while nw > 0:                                          # strings of a sparse column
                if p >= len(lines):
                    raise ValueError(f"{path}: matrix {name}: end of file inside column {icol}")
                if big:
                    L, r = _ints(lines[p], 2)
                    L -= 1
                    nw -= 2
                else:
                    IS = int(lines[p])
                    L = IS // 65536 - 1
                    r = IS - 65536 * (L + 1)
                    nw -= 1
                p += 1
                if L <= 0:
                    raise ValueError(f"{path}: matrix {name}: column {icol}: string header {lines[p - 1].strip()!r}")
                v, p = take(L // words, p)
                put(r, v)
                nw -= L
        dt = np.complex128 if cplx else np.float64
        if sparse:
            import scipy.sparse as sp
            c = np.concatenate([np.full(v.size, j) for j, _, v in parts]) if parts else np.zeros(0, int)
            i = np.concatenate([np.arange(r, r + v.size) for _, r, v in parts]) if parts else np.zeros(0, int)
            x = np.concatenate([v for *_, v in parts]) if parts else np.zeros(0, dt)
            a = sp.csc_matrix((x, (i, c)), shape=(nrow, ncol), dtype=dt)
            a.eliminate_zeros()
        else:
            a = np.zeros((nrow, ncol), dtype=dt)
            for j, r, v in parts:
                a[r:r + v.size, j] = v
        res.append(OP4Matrix(name, a, form, typ))
    return res


def read_op4(path) -> dict:
    """``{name: array}`` of a formatted OUTPUT4 file (dense arrays)."""
    return {m.name: m.data for m in read_op4_matrices(path)}
