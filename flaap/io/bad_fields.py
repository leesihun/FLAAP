"""Where the text of a "not a number" error stands in an input file.

The readers convert fields with ``float`` / ``int``; Python's own message ("could not convert string to float: 'abc'")
says neither the file nor the line.  :func:`explain` finds the field again and words the message for the user."""
from __future__ import annotations

import os
import re

_PY = re.compile(r"(?:could not convert string to float|invalid literal for int\(\) with base \d+): "
                 r"(?:'([^']*)'|\"([^\"]*)\")")


def _norm(s: str) -> str:
    return s.strip().replace("D", "E").replace("d", "e")          # as the readers do before the conversion


def _fields(line: str) -> set:
    """Every text that a reader may take as one field: words, comma fields, 8- and 16-column fields."""
    s = line.rstrip("\r\n").expandtabs(8)
    out = set(s.split()) | {t for t in s.split(",")} | {s[i:i + 8] for i in range(0, len(s), 8)}
    out |= {s[i:i + 16] for i in range(8, len(s), 16)}
    return {_norm(t) for t in out}


def _lines(path: str, seen: set):
    """``(file, line number, text)`` of the file and of the files a Nastran deck includes; no comments."""
    from .nastran import _INCLUDE, _find_include
    path = os.path.abspath(path)
    if path in seen or not os.path.isfile(path):
        return
    seen.add(path)
    with open(path, encoding="utf-8", errors="replace") as fh:
        for no, raw in enumerate(fh, 1):
            line = raw.split("$", 1)[0]
            if not line.strip() or line.startswith("**"):
                continue
            inc = _INCLUDE.match(line.rstrip("\r\n"))
            if inc:
                sub = _find_include(path, inc.group(1))
                if sub:
                    yield from _lines(sub, seen)
                continue
            yield path, no, line


def explain(path, exc: BaseException) -> str | None:
    """The message of ``exc`` with Python's conversion error replaced by a sentence that names the line, or None
    when ``exc`` is not such an error."""
    text = str(exc)
    m = _PY.search(text)
    if not m:
        return None
    tok = _norm(m.group(1) if m.group(1) is not None else m.group(2))
    try:
        float(tok)
        what, number = "is not a whole number", True
    except ValueError:
        what, number = "is not a number", False
    hits = []
    if tok:
        for f, no, line in _lines(str(path), set()):
            if tok in _fields(line):
                hits.append((f, no, line))
                if not number or len(hits) > 3:
                    break
    if not tok:
        said = "a field that needs a number is empty"
    elif len(hits) == 1:
        f, no, line = hits[0]
        same = os.path.abspath(str(path)) == f
        said = f"{m.group(1) or m.group(2)!s} {what}: line {no}" + ("" if same else f" of {os.path.basename(f)}") \
            + f", '{' '.join(line.split())[:80]}'"
    elif 1 < len(hits) <= 3:
        said = f"{m.group(1) or m.group(2)!s} {what} (line {' or '.join(str(h[1]) for h in hits)})"
    else:
        said = f"{m.group(1) or m.group(2)!s} {what}"
    return text[:m.start()] + said + text[m.end():]
