"""Check of a config file that another config refers to (``initial_trim``, ``trim_other_half``, ``asym_other_half``)."""
from __future__ import annotations

from pathlib import Path

from .diagnostics import Severity


def first_error(path: Path, drop=()):
    """The first error of the preflight check of ``path`` as a Diagnostic, or None.  ``drop``: keys of that file which
    the run leaves out, and always the key that may name the first file again (no endless loop)."""
    from .parser import parse_config
    from .specs import _resolve_one
    pc = parse_config(path)
    for k in drop:
        pc.values.pop(k, None)
    _, rep = _resolve_one(pc)
    return next((d for d in rep.roots() if d.severity is Severity.ERROR), None)


def error_text(path: Path, d) -> str:
    return f"{path.name} has an error: {d.message}"
