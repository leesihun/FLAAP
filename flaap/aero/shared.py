"""Aerodynamics shared in memory by runs that follow each other: the runs of a parameter study.

Most settings of a study (stiffness, density, damping, gains) leave the aerodynamics as they are.  Inside
``with shared():`` the influence matrices of the DLM (:meth:`flaap.aero.dlm.DLM.aic`) and the GAF tables of the other
methods (:mod:`flaap.launcher.aero_db`) are kept, and a run with the same boxes, Mach number and reduced frequency
takes them from here.  The keys are exact, so the numbers are those of a separate run.  Nothing is written to disk
(that is what the key ``aero_cache`` does), and outside the ``with`` block nothing is kept.
"""
from __future__ import annotations

import hashlib
from collections import OrderedDict
from contextlib import contextmanager
from contextvars import ContextVar

import numpy as np

MAX_BYTES = 1 << 30            # 1 GB

_ACTIVE: ContextVar = ContextVar("flaap_shared_aero", default=None)


class AeroStore:
    """Arrays or bytes under ``(group, key)``; ``group`` is what belongs together (one geometry and Mach number).

    When the memory is full the groups that were not used for the longest time go first.  The group in use never
    makes room for itself: what does not fit is not kept (runs that repeat the same frequencies would otherwise throw
    out each matrix just before it is needed again)."""

    def __init__(self, max_bytes: int = MAX_BYTES):
        self.max_bytes, self.bytes = int(max_bytes), 0
        self._groups: OrderedDict = OrderedDict()
        self.counts: dict = {}               # kind -> [used again, computed]

    def get(self, kind: str, group, key):
        """The stored value or None; counted under ``kind``."""
        g = self._groups.get(group)
        value = None if g is None else g.get(key)
        self.counts.setdefault(kind, [0, 0])[0 if value is not None else 1] += 1
        if g is not None:
            self._groups.move_to_end(group)
        return value

    def put(self, group, key, value):
        size = _size(value)
        while self.bytes + size > self.max_bytes:
            old = next((g for g in self._groups if g != group), None)
            if old is None:
                return
            self.bytes -= sum(map(_size, self._groups.pop(old).values()))
        g = self._groups.setdefault(group, {})
        self.bytes += size - (_size(g[key]) if key in g else 0)
        g[key] = value
        self._groups.move_to_end(group)


def _size(value) -> int:
    return value.nbytes if isinstance(value, np.ndarray) else len(value)


def current() -> AeroStore | None:
    """The store of the running study, else None."""
    return _ACTIVE.get()


@contextmanager
def shared(max_bytes: int = MAX_BYTES):
    """Keep the aerodynamics computed inside the block; the store of an outer block is used when there is one."""
    outer = _ACTIVE.get()
    if outer is not None:
        yield outer
        return
    token = _ACTIVE.set(AeroStore(max_bytes))
    try:
        yield _ACTIVE.get()
    finally:
        _ACTIVE.reset(token)


def exact_hash(*items) -> str:
    """Hash of arrays (every bit) and of the ``repr`` of anything else."""
    h = hashlib.sha256()
    for x in items:
        if isinstance(x, np.ndarray):
            h.update(f"{x.dtype.str}{x.shape}".encode())
            h.update(np.ascontiguousarray(x).tobytes())
        else:
            h.update(repr(x).encode())
        h.update(b"|")
    return h.hexdigest()
