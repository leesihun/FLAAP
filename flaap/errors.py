"""Exceptions for inputs the user has to change.

:class:`InputError` is a ``ValueError`` (so every ``except ValueError`` keeps working) that carries what a
person needs at the field: the sentence (``str(exc)``), the key of the field to change (``field_name``) and the
config syntax example (``hint``).  The solver modules raise it where a value of the config is the cause; the
launcher turns it into a preflight-style diagnostic (``launcher.diagnostics.from_exception``), the run log (no
traceback) and ``error_field`` of ``results.txt`` / ``progress.txt``.

No launcher import here: the numerical modules use it.
"""
from __future__ import annotations


class InputError(ValueError):
    """An input-caused failure: ``field_name`` is the setting to change, ``hint`` the config syntax,
    ``caused_by`` the preflight code that names the same problem (``None`` when only the run finds it)."""

    def __init__(self, message: str, *, field_name: str | None = None, hint: str | None = None,
                 caused_by: str | None = None):
        super().__init__(message)
        self.message, self.field_name, self.hint, self.caused_by = message, field_name, hint, caused_by

    def relabel(self, field_name: str | None = None, who: str | None = None, hint: str | None = None):
        """The same error with the field of the row that holds the value and a ``who: `` prefix."""
        msg = f"{who}: {self.message}" if who else self.message
        return type(self)(msg, field_name=field_name or self.field_name, hint=hint or self.hint,
                          caused_by=self.caused_by)


class UnconvergedFlow(InputError, RuntimeError):
    """A non-linear mean flow that did not converge, with the setting that helps (also a ``RuntimeError``)."""


def in_row(key: str, exc: BaseException, who: str | None = None):
    """``exc`` as an :class:`InputError` of the row / key ``key`` (field to change; ``who`` the row's name in
    the words of the form), or ``None`` when ``exc`` is not an input error (the caller keeps its own wording)."""
    if isinstance(exc, InputError):
        return exc.relabel(field_name=key, who=who or key)
    return None


def missing_node_sentence(node, ids) -> str:
    """The one sentence for a structural node id that the model does not have (preflight and run)."""
    import numpy as np
    ids = np.asarray(ids, int).ravel()
    if ids.size == 0:
        return f"structural node {int(node)} does not exist; the model has no nodes."
    return (f"structural node {int(node)} does not exist; the nodes of this model are numbered {int(ids.min())} to "
            f"{int(ids.max())} ({ids.size} nodes).")


def node_hint(ids) -> str:
    """What to type instead of a missing node id."""
    import numpy as np
    ids = np.asarray(ids, int).ravel()
    return (f"Use a node number from {int(ids.min())} to {int(ids.max())}" if ids.size else "Use a node number")


def plain(x):
    """``x`` as a plain Python value: numpy scalars and arrays become int / float / list, tuples and sets lists
    (so an f-string never prints ``np.int64(3)`` or ``array([...])``)."""
    import numpy as np
    if isinstance(x, np.ndarray):
        return [plain(t) for t in x.tolist()]
    if isinstance(x, np.generic):
        return x.item()
    if isinstance(x, (list, tuple, set, frozenset)):
        return [plain(t) for t in (sorted(x) if isinstance(x, (set, frozenset)) else x)]
    return x


def _item_text(t) -> str:
    return f"{t:g}" if isinstance(t, float) else str(t)


def number_list(values, limit: int | None = None, joiner: str = "and") -> str:
    """Plain list text of numbers or names: ``3, 4`` (two: ``3 and 4``), ``3, 4, 5 and 7 more`` over ``limit``.
    No brackets, no numpy repr."""
    items = plain(values)
    items = items if isinstance(items, list) else [items]
    n = len(items)
    shown = items if limit is None or n <= limit else items[:limit]
    txt = [_item_text(t) for t in shown]
    if len(shown) < n:
        return f"{', '.join(txt)} {joiner} {n - len(shown)} more"
    if n > 1:
        return f"{', '.join(txt[:-1])} {joiner} {txt[-1]}" if n == 2 else f"{', '.join(txt)}"
    return txt[0] if txt else ""


def id_phrase(noun: str, values, limit: int = 5) -> str:
    """``grid 3`` / ``grids 3, 4`` / ``grids 3, 4, 5, 6, 7 and 12 more`` (``noun`` singular)."""
    items = plain(values)
    items = items if isinstance(items, list) else [items]
    return f"{noun}{'' if len(items) == 1 else 's'} {number_list(items, limit)}"
