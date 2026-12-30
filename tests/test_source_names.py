"""Every name a function reads is defined somewhere: an error message with a missing import fails only when it is needed."""
import builtins
import symtable
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
KNOWN = set(dir(builtins)) | {"__file__", "__name__", "__doc__", "__path__", "__class__", "__spec__", "__package__"}


def _tables(table):
    yield table
    for child in table.get_children():
        yield from _tables(child)


def undefined(source, name):
    """'file:line function: name' of every global name that the module never defines."""
    top = symtable.symtable(source, name, "exec")
    have = {s.get_name() for s in top.get_symbols() if s.is_assigned() or s.is_imported() or s.is_namespace()}
    have |= {s.get_name() for t in _tables(top) for s in t.get_symbols() if s.is_declared_global() and s.is_assigned()}
    return [f"{name}:{t.get_lineno()} {t.get_name()}: {s.get_name()}" for t in _tables(top) for s in t.get_symbols()
            if s.is_global() and s.is_referenced() and s.get_name() not in have | KNOWN]


def test_the_check_finds_a_missing_import():
    assert undefined("def f():\n    raise InputError('x')\n", "m.py") == ["m.py:1 f: InputError"]


def test_no_undefined_names():
    files = [p for d in ("flaap", "studio", "tools") for p in sorted((ROOT / d).rglob("*.py"))]
    assert len(files) > 100
    found = [x for p in files for x in undefined(p.read_text(encoding="utf-8-sig"), p.relative_to(ROOT).as_posix())]
    assert not found, "\n".join(found)
