"""PLOT3D grid and solution files of a structured CFD run (three-dimensional, single or multi block).

Accepted: formatted (text), Fortran unformatted (4-byte record marks) and C binary (no record marks); 4- or 8-byte reals;
either byte order; whole-block order; grid with or without IBLANK.  Which of these a file is follows from its record
lengths or its total size, nothing has to be stated.

Solution (Q) file: per block the line ``mach alpha re time``, then density, the three momenta and the stagnation energy
per volume.  The standard normalisation is by the free-stream density and speed of sound, so the free-stream pressure is
``1 / gamma`` and the free-stream momentum the Mach number.  Files with more or fewer than five variables (OVERFLOW q
files, function files) are refused.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

MAX_BLOCKS = 100000


class Plot3dError(ValueError):
    """The file is not a PLOT3D file that can be read."""


def is_text(path) -> bool:
    with open(path, "rb") as fh:
        head = fh.read(4096)
    return bool(head) and all(b in b"\t\n\r\f" or 32 <= b < 127 for b in head)


def _text_numbers(path) -> np.ndarray:
    text = Path(path).read_text(encoding="ascii", errors="replace").replace(",", " ")
    try:
        if "*" in text or "d" in text or "D" in text:            # Fortran: 3*0.0 (repeat count), 1.0D+00
            out = []
            for w in text.lower().replace("d", "e").split():
                n, _, x = w.rpartition("*")
                out += [float(x)] * (int(n) if n else 1)
            return np.array(out)
        return np.array(text.split(), dtype=float)
    except ValueError as exc:
        raise Plot3dError(f"{Path(path).name}: not a PLOT3D file ({exc})") from None


def _records(raw: np.ndarray, order: str):
    """The Fortran records (start, stop) of the file, or None when it does not consist of records."""
    out, i, n = [], 0, raw.size
    while i < n:
        if i + 8 > n or len(out) > 3 * MAX_BLOCKS:
            return None
        size = int(raw[i:i + 4].view(order + "i4")[0])
        if size < 0 or i + 8 + size > n or int(raw[i + 4 + size:i + 8 + size].view(order + "i4")[0]) != size:
            return None
        out.append((i + 4, i + 4 + size))
        i += 8 + size
    return out


def _dims_ok(d) -> bool:
    return len(d) > 0 and all(x >= 1 and x == int(x) for x in d)


def _shapes(ints) -> np.ndarray:
    return np.asarray(ints, dtype=np.int64).reshape(-1, 3)


def _headers(first):
    """Possible starts ``(words used, block shapes)`` of a file without record marks, from its leading integers."""
    if len(first) >= 3 and _dims_ok(first[:3]):
        yield 3, _shapes(first[:3])
    n = int(first[0]) if len(first) else 0
    if 1 <= n <= MAX_BLOCKS and len(first) >= 1 + 3 * n and _dims_ok(first[1:1 + 3 * n]):
        yield 1 + 3 * n, _shapes(first[1:1 + 3 * n])


def _read(path, kind: str):
    """``(shapes, blocks)``; a block is ``(header reals or None, reals (variables, points), iblank or None)``."""
    path = Path(path)
    nvar, head = (3, 0) if kind == "grid" else (5, 4)
    fail = Plot3dError(f"{path.name}: not a three-dimensional PLOT3D {'grid' if kind == 'grid' else 'solution (Q)'} file"
                       + ("" if kind == "grid" else " with the five flow variables (density, momentum x y z, energy)"))
    try:
        text = is_text(path)
    except OSError as exc:
        raise Plot3dError(f"cannot read {path}: {exc.strerror or exc}") from None
    blanks = (0, 1) if kind == "grid" else (0,)

    if text:
        num = _text_numbers(path)
        for used, shapes in _headers(num[:1 + 3 * min(MAX_BLOCKS, num.size)]):
            pts = shapes.prod(1)
            for ib in blanks:
                if used + int((head + (nvar + ib) * pts).sum()) != num.size:
                    continue
                out, i = [], used
                for n in pts:
                    h, i = num[i:i + head], i + head
                    x, i = num[i:i + nvar * n].reshape(nvar, n), i + nvar * n
                    b = num[i:i + n] if ib else None
                    i += ib * n
                    out.append((h, x, b))
                return shapes, out
        raise fail

    raw = np.memmap(path, dtype=np.uint8, mode="r")
    for order in "<>":
        rec = _records(raw, order)
        if not rec:
            continue
        i = 1 if rec[0][1] - rec[0][0] == 4 else 0
        a, b = rec[i] if i < len(rec) else (0, 0)
        if b == a or (b - a) % 12:
            raise fail
        shapes = _shapes(raw[a:b].view(order + "i4"))
        per = 1 if kind == "grid" else 2
        if not _dims_ok(shapes.ravel()) or len(rec) != i + 1 + per * len(shapes):
            raise fail
        out = []
        for j, n in enumerate(shapes.prod(1)):
            body = rec[i + 1 + per * j:i + 1 + per * (j + 1)]
            a, b = body[-1]
            size = {p * nvar * n + 4 * ib * n: (p, ib) for p in (4, 8) for ib in blanks}.get(b - a)
            if size is None or (head and body[0][1] - body[0][0] != head * size[0]):
                raise fail
            p, ib = size
            h = np.array(raw[slice(*body[0])].view(f"{order}f{p}"), float) if head else None
            x = np.array(raw[a:a + p * nvar * n].view(f"{order}f{p}"), float).reshape(nvar, n)
            out.append((h, x, np.array(raw[b - 4 * n:b].view(order + "i4")) if ib else None))
        return shapes, out
    for order in "<>":
        lead = raw[:raw.size // 4 * 4][:4 * (1 + 3 * MAX_BLOCKS)].view(order + "i4")
        for used, shapes in _headers(lead):
            pts = shapes.prod(1)
            for p in (4, 8):
                for ib in blanks:
                    if 4 * used + int((p * head + (p * nvar + 4 * ib) * pts).sum()) != raw.size:
                        continue
                    out, i = [], 4 * used
                    for n in pts:
                        h, i = np.array(np.frombuffer(raw[i:i + p * head].tobytes(), f"{order}f{p}"), float), i + p * head
                        x = np.array(np.frombuffer(raw[i:i + p * nvar * n].tobytes(), f"{order}f{p}"), float)
                        i += p * nvar * n
                        b = np.frombuffer(raw[i:i + 4 * n].tobytes(), order + "i4") if ib else None
                        i += 4 * ib * n
                        out.append((h, x.reshape(nvar, n), b))
                    return shapes, out
    raise fail


def read_mach(path) -> float:
    """Free-stream Mach number of a solution file."""
    return _mach(Path(path), _read(path, "q")[1])


def _mach(path, blocks) -> float:
    m = np.array([h[0] for h, _, _ in blocks])
    if not np.isfinite(m).all() or np.ptp(m) > 1e-6:
        raise Plot3dError(f"{path.name}: the blocks do not have one free-stream Mach number")
    return float(m[0])


def read_flow(grid, solution, gamma: float = 1.4):
    """``(mach, points (n, 3), Cp (n,), facts)`` of a PLOT3D pair.  Blanked points (IBLANK 0) and repeated points of
    block interfaces are left out."""
    grid, solution = Path(grid), Path(solution)
    sg, g = _read(grid, "grid")
    sq, q = _read(solution, "q")
    if sg.shape != sq.shape or (sg != sq).any():
        raise Plot3dError(f"{grid.name} and {solution.name} do not have the same blocks: "
                          f"{_say(sg)} and {_say(sq)}")
    mach = _mach(solution, q)
    if not mach > 0:
        raise Plot3dError(f"{solution.name}: the free-stream Mach number in the file is {mach:g}")
    pts, cp, blanked = [], [], 0
    for (_, x, ib), (_, w, _) in zip(g, q):
        use = np.ones(x.shape[1], bool) if ib is None else ib != 0
        blanked += int(np.count_nonzero(~use))
        rho, mom, e = w[0, use], w[1:4, use], w[4, use]
        if not (rho > 0).all():
            raise Plot3dError(f"{solution.name}: a density is not positive")
        p = (gamma - 1) * (e - 0.5 * (mom ** 2).sum(0) / rho)
        pts.append(x[:, use].T)
        cp.append((p - 1 / gamma) * 2 / mach ** 2)
    pts, cp = np.vstack(pts), np.concatenate(cp)
    if not (np.isfinite(pts).all() and np.isfinite(cp).all()):
        raise Plot3dError(f"{solution.name}: some values are not finite numbers")
    n = len(pts)
    if n == 0:
        raise Plot3dError(f"{grid.name}: every point is blanked")
    pts, first = np.unique(pts, axis=0, return_index=True)
    cp = cp[first]
    # far from the body the pressure must be the free-stream one, 1 / gamma in the standard normalisation
    far = np.abs((pts - np.median(pts, 0)) / np.maximum(np.ptp(pts, axis=0), 1e-30)).max(1)
    edge = float(np.median(cp[far >= np.quantile(far, 0.98)])) * 0.5 * gamma * mach ** 2 + 1
    if not 0.95 < edge < 1.05:
        raise Plot3dError(f"{solution.name}: the pressure at the outer points is {edge / gamma:.4g}, the free-stream "
                          f"pressure of a PLOT3D file is 1/gamma = {1 / gamma:.4g} (density and speed of sound of the "
                          "free stream as units). Write the solution with these units")
    return mach, pts, cp, dict(blocks=len(sg), blanked=blanked, repeated=n - len(pts))


def _say(shapes) -> str:
    text = ", ".join("x".join(map(str, s)) for s in shapes[:3])
    return f"{len(shapes)} block{'s' if len(shapes) > 1 else ''} ({text}{', ...' if len(shapes) > 3 else ''})"


def write(path, blocks, *, kind="fortran", dtype="f8", order="<", mach=None, iblank=None) -> None:
    """Write a grid (``mach`` None; blocks (3, ni, nj, nk)) or a solution file (blocks (5, ni, nj, nk)), multi-block."""
    ints = lambda a: np.asarray(a, dtype=order + "i4").tobytes()
    reals = lambda a: np.asarray(a, dtype=order + dtype).tobytes()
    rec = (lambda b: ints([len(b)]) + b + ints([len(b)])) if kind == "fortran" else (lambda b: b)
    flat = [np.asarray(b, float).reshape(len(b), -1, order="F") for b in blocks]
    dims = [n for b in blocks for n in np.shape(b)[1:]]
    if kind == "text":
        rows = [str(len(blocks)), " ".join(map(str, dims))]
        for i, b in enumerate(flat):
            rows += [] if mach is None else [f"{mach:.17g} 0 0 0"]
            rows += [" ".join(f"{x:.17g}" for x in v) for v in b]
            rows += [] if iblank is None else [" ".join(str(int(x)) for x in np.ravel(iblank[i], order="F"))]
        Path(path).write_text("\n".join(rows) + "\n", encoding="ascii")
        return
    out = rec(ints([len(blocks)])) + rec(ints(dims))
    for i, b in enumerate(flat):
        if mach is not None:
            out += rec(reals([mach, 0, 0, 0]))
        out += rec(reals(b) + (b"" if iblank is None else ints(np.ravel(iblank[i], order="F"))))
    Path(path).write_bytes(out)
