"""Preflight diagnostics (AI-CAE4ALL style): code, severity, field, location, hint."""
from __future__ import annotations

import json
import re
from dataclasses import dataclass, field as dc_field, replace
from enum import Enum
from pathlib import Path
from typing import Any, Iterable


class Severity(str, Enum):
    ERROR = "error"
    WARNING = "warning"
    NOTICE = "notice"


@dataclass(frozen=True)
class SourceLocation:
    path: Path
    line: int
    column: int = 1

    def to_dict(self) -> dict[str, Any]:
        return {"path": str(self.path), "line": self.line, "column": self.column}


@dataclass(frozen=True)
class Diagnostic:
    code: str
    severity: Severity
    message: str
    field: str | None = None
    location: SourceLocation | None = None
    hint: str | None = None
    promote_in_strict: bool = False
    caused_by: str | None = None     # code of the diagnostic that is the root cause of this one (a consequence)

    def effective_severity(self, strict: bool) -> Severity:
        if strict and self.promote_in_strict and self.severity is Severity.WARNING:
            return Severity.ERROR
        return self.severity

    def to_dict(self, strict: bool = False) -> dict[str, Any]:
        d: dict[str, Any] = {"code": self.code, "severity": self.effective_severity(strict).value,
                             "message": self.message}
        if self.field is not None:
            d["field"] = self.field
        if self.location is not None:
            d["location"] = self.location.to_dict()
        if self.hint is not None:
            d["hint"] = self.hint
        if self.caused_by is not None:
            d["caused_by"] = self.caused_by
        return d


class BuildConsequence(ValueError):
    """A build error that is the consequence of a preflight finding, not a second problem.

    ``caused_by`` is the preflight code that already names the cause (``CFG-PLATE-001``), ``field`` the
    key the user has to change, ``hint`` the config syntax.  ``str(exc)`` is the message, so every
    ``except ValueError`` keeps working.  A caller tells root cause from consequence by ``caused_by``
    (``Diagnostic.caused_by`` for diagnostics, this attribute for exceptions)."""

    def __init__(self, message: str, *, caused_by: str, field: str | None = None, hint: str | None = None):
        super().__init__(message)
        self.caused_by, self.field, self.hint = caused_by, field, hint


def _named_setting(msg: str) -> tuple[str, str] | None:
    """(key, sentence with the label) when ``msg`` starts with ``<setting>:`` or ``<setting_name> ``, else ``None``."""
    m = re.match(r"([a-z]\w*)(:| )(?=\s*\S)", msg)
    if not m or (m[2] == " " and "_" not in m[1]):          # "mode shapes ..." is not about the key mode
        return None
    key, colon, rest = m[1], m[2], msg[m.end():]
    from .specs import INDEXED_PATTERNS, ROUTES
    from . import words_spec as W
    if any(rx.match(key) for rx, *_ in INDEXED_PATTERNS.values()):
        return key, W.row_label(key) + colon + rest
    if any(key in spec.known_keys for spec in ROUTES.values()):
        return key, W.label(key) + colon + rest
    return None


def _own_raise(exc: BaseException) -> bool:
    """``exc`` comes from a ``raise`` statement of FLAAP itself (its sentence was written for the user), not from
    numpy, the standard library or a failed conversion in a line of FLAAP."""
    import linecache
    from pathlib import Path
    tb = exc.__traceback__
    if tb is None:
        return False
    while tb.tb_next is not None:
        tb = tb.tb_next
    name = tb.tb_frame.f_code.co_filename
    if Path(__file__).resolve().parents[1] not in Path(name).resolve().parents:
        return False
    return linecache.getline(name, tb.tb_lineno).strip().startswith("raise ")


def _setting_in(msg: str) -> str | None:
    """The first setting named inside a sentence (names with an underscore or a row number; "mode" is a word)."""
    from .specs import INDEXED_PATTERNS, ROUTES
    for word in re.findall(r"[a-z]\w*", msg):
        if any(rx.match(word) for rx, *_ in INDEXED_PATTERNS.values()):
            return word
        if "_" in word and any(word in spec.known_keys for spec in ROUTES.values()):
            return word
    return None


def from_exception(exc: BaseException) -> dict | None:
    """The preflight-style record of an input-caused failure, or ``None`` for an unexpected exception.

    Input-caused: a plain ``ValueError`` whose text starts with the name of a setting or that FLAAP raised itself,
    :class:`flaap.errors.InputError` (``field_name``, ``hint``, ``caused_by``),
    :class:`BuildConsequence` (``field``, ``hint``, ``caused_by``) and ``structure_probe.StructureReadError``
    (``key``, ``message``, ``hint``).  The record has the shape of ``Diagnostic.to_dict``:
    ``{code, severity: "error", message, field, hint, caused_by}`` (``field`` / ``hint`` / ``caused_by`` only when
    known); ``message`` is the sentence without an exception class name.  ``code`` is the preflight code that
    names the same problem (``caused_by``), ``CFG-STRUCT-005`` for a structure file, ``RUN-INPUT`` when only the
    run could find it.  Used by the run log, ``results.txt`` / ``progress.txt`` (``error_field``) and a GUI that
    shows why a case cannot be built."""
    from ..errors import InputError
    if isinstance(exc, InputError):
        field_, hint, cause, msg = exc.field_name, exc.hint, exc.caused_by, exc.message
    elif isinstance(exc, BuildConsequence):
        field_, hint, cause, msg = exc.field, exc.hint, exc.caused_by, str(exc)
    elif type(exc).__name__ == "StructureReadError" and hasattr(exc, "key"):
        field_, hint, cause, msg = exc.key, exc.hint, "CFG-STRUCT-005", str(exc)
    elif type(exc) is ValueError and _named_setting(str(exc)):         # "trim_free: 'abc' is not a trim variable"
        (field_, msg), hint, cause = _named_setting(str(exc)), None, None
    elif type(exc) is ValueError and str(exc) and _own_raise(exc):       # "mode margins needs a control law (...)"
        msg = re.sub(r"^[a-z_]+/[a-z_]+: ", "", str(exc))                # "trim/static: ...": the route is known
        field_, hint, cause = _setting_in(msg), None, None
        msg = msg[:1].upper() + msg[1:] if field_ is None or not msg.startswith(field_) else msg
    elif isinstance(exc, MemoryError):
        field_, hint, cause = None, "Use fewer panels, elements, modes or time steps.", None
        msg = "This case needs more memory than the computer has free."
    else:
        return None
    d: dict[str, Any] = {"code": cause or "RUN-INPUT", "severity": Severity.ERROR.value, "message": msg}
    if field_:
        d["field"] = field_
    if hint:
        d["hint"] = hint
    if cause:
        d["caused_by"] = cause
    return d


@dataclass
class DiagnosticReport:
    diagnostics: list[Diagnostic] = dc_field(default_factory=list)

    def add(self, code: str, severity: Severity, message: str, *, field_name: str | None = None,
            location: SourceLocation | None = None, hint: str | None = None,
            promote_in_strict: bool = False, caused_by: str | None = None) -> None:
        """Add a diagnostic.  ``caused_by`` is the code of the diagnostic that is the root cause of this one:
        a message with ``caused_by`` is a consequence (shown under its cause, never as a second problem)."""
        self.diagnostics.append(Diagnostic(code, severity, message, field_name, location, hint,
                                           promote_in_strict, caused_by))

    def roots(self, *, strict: bool = False) -> list[Diagnostic]:
        """The diagnostics that are root causes: those without ``caused_by`` (consequences left out)."""
        return [x for x in self.sorted(strict=strict) if x.caused_by is None]

    def mark_consequences(self) -> None:
        """One wrong value is one problem: when a field holds text for a number, a value that is no choice, or a
        number out of its range, the other messages about the same field get that one as ``caused_by``.  A message
        that says more than the plain range (``_SAYS_MORE``) is the cause instead of the range message."""
        by_field: dict[str, list[Diagnostic]] = {}
        for d in self.diagnostics:
            if d.field and d.severity is not Severity.NOTICE:
                by_field.setdefault(d.field, []).append(d)
        for ds in by_field.values():
            errors = [d for d in ds if d.severity is Severity.ERROR and d.caused_by is None]
            if len(ds) < 2 or not errors:
                continue
            root = next((d for d in errors if d.code in _NOT_READABLE or "is not an available choice" in d.message), None)
            if root is None and any(d.code in _OUT_OF_RANGE for d in errors):
                root = next((d for d in errors if d.code in _SAYS_MORE),
                            next(d for d in errors if d.code in _OUT_OF_RANGE))
            if root is not None:
                follow = {id(d) for d in ds if d is not root and d.caused_by is None}
                self.diagnostics = [replace(d, caused_by=root.code) if id(d) in follow else d for d in self.diagnostics]

    def consequences_of(self, root: Diagnostic) -> list[Diagnostic]:
        return [d for d in self.diagnostics if d.caused_by == root.code and d.field == root.field and d is not root]

    def extend(self, diags: Iterable[Diagnostic]) -> None:
        self.diagnostics.extend(diags)

    def count(self, severity: Severity, *, strict: bool = False) -> int:
        return sum(d.effective_severity(strict) is severity for d in self.diagnostics)

    def root_counts(self, *, strict: bool = False) -> dict[str, int]:
        """Problems by severity, a consequence not counted beside its cause."""
        sev = [d.effective_severity(strict) for d in self.diagnostics if d.caused_by is None]
        return {"errors": sev.count(Severity.ERROR), "warnings": sev.count(Severity.WARNING),
                "notices": sev.count(Severity.NOTICE)}

    def has_errors(self, *, strict: bool = False) -> bool:
        return self.count(Severity.ERROR, strict=strict) > 0

    def sorted(self, *, strict: bool = False) -> list[Diagnostic]:
        rank = {Severity.ERROR: 0, Severity.WARNING: 1, Severity.NOTICE: 2}
        return sorted(self.diagnostics, key=lambda d: (rank[d.effective_severity(strict)],
                                                       d.location.line if d.location else 0, d.code))

    def to_dict(self, *, strict: bool = False) -> dict[str, Any]:
        return {"summary": self.root_counts(strict=strict),
                "diagnostics": [d.to_dict(strict) for d in self.sorted(strict=strict)]}

    def write_json(self, path, *, strict: bool = False) -> None:
        p = Path(path)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps(self.to_dict(strict=strict), indent=2), encoding="utf-8")


_NOT_READABLE = ("CFG-TYPE-001", "CFG-TYPE-002")
_OUT_OF_RANGE = ("CFG-RANGE-002", "CFG-RANGE-010", "CFG-RANGE-012", "CFG-RANGE-013", "CFG-COUNT-001")
_SAYS_MORE = ("CFG-HEAT-001", "CFG-NODE-001", "CFG-SECTION-002", "CFG-GUST-001", "CFG-NASTRAN-001")

_RESET = "\x1b[0m"
_COLOR = {Severity.ERROR: "\x1b[31m", Severity.WARNING: "\x1b[33m", Severity.NOTICE: "\x1b[2m"}


def render_report(report: DiagnosticReport, *, strict=False, show_notices=False, color=False) -> str:
    def paint(t, a):
        return f"{a}{t}{_RESET}" if color else t
    e, w, n = report.root_counts(strict=strict).values()
    verdict = paint("FAILED", "\x1b[31m") if report.has_errors(strict=strict) else paint("PASSED", "\x1b[32m")
    lines = [f"Preflight: {verdict} ({e} errors, {w} warnings, {n} notices)"]
    diags = report.roots(strict=strict)
    for sev, title in ((Severity.ERROR, "ERRORS"), (Severity.WARNING, "WARNINGS"), (Severity.NOTICE, "NOTICES")):
        sel = [d for d in diags if d.effective_severity(strict) is sev]
        if not sel:
            continue
        if sev is Severity.NOTICE and not show_notices:
            lines.append(f"{title}: {len(sel)} (use --show-defaults or --explain-config to expand)")
            continue
        lines += ["", paint(f"{title} ({len(sel)})", _COLOR[sev])]
        for d in sel:
            where = f" ({d.location.path.name}:{d.location.line})" if d.location else ""
            fld = f" [{d.field}]" if d.field else ""
            lines.append(f"  {paint('[' + d.code + ']', _COLOR[sev])}{fld}{where} {d.message}")
            if d.hint:
                lines.append(f"    Hint: {d.hint}")
            lines += [f"    Follows from it: {c.message}" for c in report.consequences_of(d)]
    return "\n".join(lines)
