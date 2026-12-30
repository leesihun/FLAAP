"""``config_resolved.txt``: the resolved config of a run, written so that it re-runs the same case.

Read back with ``--check`` / ``run_config`` it gives no errors and no warnings and the same resolved values:

* path keys (``structure_file``, ``output_dir`` ...) are written **relative to the folder of the resolved
  file itself** (absolute only when no relative path exists, e.g. another Windows drive), so the file and
  the tree it points into can be moved together;
* only the keys that the route / mode actually run reads are written (defaults included): keys of other
  modes, of another ``aero_method`` or of another ``structure`` and unknown keys are left out (they were
  ignored by the run). A left-out key whose value was not the default is named in the header;
* the ``mode`` is one of the modes of the ``model`` that ran: a run whose model was overridden (e.g. the
  ``model modal`` side runs of a flutter deck) gets the default mode of that model, as the route ran;
* values that the parser would read differently (``#`` or ``,`` inside text) are double-quoted.
"""
from __future__ import annotations

import os
import re
from pathlib import Path

from .parser import PATH_KEYS, format_value
from .specs import AERO_METHOD_KEYS, INDEXED_PATTERNS, KEY_STRUCTURES, ROUTES, reads_zona7
from .study_spec import STUDY_KEYS, join_values

_SECTION_KEYS = ("tsd_thickness", "tsd_camber", "tsd_sections")
_NOT_A_PATH = {"", "none", "auto", "default", "false", "true"}
_AIRFOIL_N = re.compile(r"^airfoil\d+$")


def _rebase(value: str, base: Path, dest_dir: Path) -> str:
    """A path as resolved by the run (relative to the config folder ``base``) -> relative to ``dest_dir``."""
    p = Path(os.path.expanduser(value))
    if not p.is_absolute():
        p = Path(os.path.normpath(Path(base) / p))
    try:
        return Path(os.path.relpath(p, Path(dest_dir).resolve())).as_posix()
    except ValueError:                              # another drive on Windows: no relative path exists
        return str(p)


def _mean_line(spec, base, dest_dir):
    """A mean-line field (flat / nacaMPXX / file relative to the config folder, as builder._mean_line_spec)."""
    s = str(spec).strip()
    low = s.lower()
    if low in ("", "flat", "none", "0") or (low.startswith("naca") and low[4:].isdigit()):
        return spec
    return _rebase(s, Path(base), Path(dest_dir))


def _section_value(key, x, base, dest_dir):
    """tsd_thickness / tsd_camber (name or section file) and tsd_sections (pairs: span fraction, name or file): the
    names stay, the section files are made relative to ``dest_dir``."""
    from ..aero.sections import is_analytic_name

    def one(s):
        return s.lower() if is_analytic_name(s) else _rebase(s, Path(base), Path(dest_dir))

    if key != "tsd_sections":
        return one(str(x).strip())
    tok = [p for p in str(x).replace(",", " ").split() if p]
    return " ".join(t if i % 2 == 0 else one(t) for i, t in enumerate(tok))


def _rebased(k: str, x, base, dest_dir):
    """The value ``x`` of key ``k`` with its file names relative to ``dest_dir``."""
    if k in _SECTION_KEYS and isinstance(x, str):
        return _section_value(k, x, base, dest_dir)
    if k in PATH_KEYS and isinstance(x, str) and x.strip().lower() not in _NOT_A_PATH:
        return _rebase(x.strip(), Path(base), Path(dest_dir))
    if k == "airfoil":                              # global mean line: flat | nacaMPXX | file
        return _mean_line(x, base, dest_dir)
    if _AIRFOIL_N.match(k) and isinstance(x, list):     # airfoilN surface, root [, tip]
        return x[:1] + [_mean_line(f, base, dest_dir) for f in x[1:]]
    return x


def _line_value(key: str, x) -> str:
    s = format_value(x)
    if key in STUDY_KEYS:                           # the text as it was written: a list of values, never one string
        return s
    if isinstance(x, str) and ("#" in s or (key not in PATH_KEYS and "," in s) or s != s.strip()):
        return f'"{s}"'
    return s


def reproducible_values(values: dict, base, dest_dir) -> tuple[dict, list[str]]:
    """(values to write, header notes) for a resolved config written into ``dest_dir``."""
    model = values.get("model")
    spec = ROUTES.get(model)
    notes: list[str] = []
    if spec is None:                                # not a route: write as is (the check reports it)
        return {k: x for k, x in values.items() if not k.startswith("_")}, notes
    vals = dict(values)
    mode = vals.get("mode")
    if mode not in spec.modes:
        new = next(iter(spec.modes))
        notes.append(f"mode {mode!r} is not a mode of model {model} (model overridden for this run); "
                     f"the {model} route ran as mode {new!r}")
        vals["mode"] = mode = new
    known = spec.known_keys
    am = str(vals.get("aero_method", spec.defaults.get("aero_method", "auto"))).lower()
    used_am = spec.mode_keys.get("aero_method")
    am_applies = "aero_method" in known and (used_am is None or mode in used_am)
    s_eff = str(vals.get("structure") or "goland").lower()
    out, dropped = {}, []
    for k, x in vals.items():
        if k.startswith("_"):
            continue
        indexed = any(rx.match(k) for rx, _ in INDEXED_PATTERNS.values())
        if not indexed:
            used = spec.mode_keys.get(k)
            need = AERO_METHOD_KEYS.get(k)
            only = KEY_STRUCTURES.get(k)
            if (k not in known or (used is not None and mode not in used)
                    or (need and am_applies and am not in need and not ("zona7" in need and reads_zona7(vals)))
                    or (only and "structure" in known and s_eff not in only)):
                if k not in known or x != spec.defaults.get(k):
                    dropped.append(k)
                continue
        if k == "aero_deck_flutter":                # its flight points are written as keys of their own
            if values.get("_deck_flutter"):
                notes.append("flight points of " + values["_deck_flutter"]["text"])
            continue
        if k in ("aero_deck_ase", "aero_deck_gloads"):   # ZAERO ASE / GLOADS cards: written as keys of their own
            if values.get("_" + k):
                notes.append("from " + values["_" + k]["text"])
            continue
        if x is None:
            continue                                # an unset optional key: the default is None again
        if k in ("tsd_thickness", "tsd_camber") and values.get("tsd_sections"):
            continue                                # tsd_sections gives both; the default of these two is not written
        if k in ("tsd_thickness", "tsd_camber") and values.get("tsd_mean_file"):
            continue                                # the steady flow comes from the file
        out[k] = _rebased(k, x, base, dest_dir)
    if dropped:
        notes.append(f"not read by {model}/{mode}, left out: " + ", ".join(dropped))
    return out, notes


def study_values(values: dict, base, dest_dir) -> dict:
    """The config of a parameter study: the keys as given (no defaults: which key is read may change from run to run),
    the values set after the config was read, and the study keys."""
    from .study_routes import _overrides
    st = values["_study"]
    given = {**st["given"], **_overrides(values, st, st["settings"])}
    out = {"model": values["model"], "mode": values["mode"], **given, "output_dir": values["output_dir"]}
    out = {k: _rebased(k, x, base, dest_dir) for k, x in out.items() if x is not None}
    out.update(st["raw"])
    for s, key in zip(st["settings"], ("study_values", "study_values2")):
        file_like = s.key in PATH_KEYS or s.key in _SECTION_KEYS or s.key == "airfoil"
        if file_like or (_AIRFOIL_N.match(s.key) and s.index):
            one = "airfoil" if s.index else s.key      # one mean line of a row is written like the global one
            out[key] = join_values(_rebased(one, x, base, dest_dir) for x in s.values)
    return out


def _render(out: dict, notes, source) -> str:
    width = max((len(k) for k in out), default=8) + 2
    lines = [f"% FLAAP resolved config ({source or 'in-memory'}) - defaults included",
             "% re-runnable: paths are relative to this file's folder; only the keys this route/mode reads"]
    lines += [f"% note: {n}" for n in notes]
    lines += [f"{k:<{width}s}{_line_value(k, x)}" for k, x in out.items()]
    return "\n".join(lines) + "\n"


# preflight warnings that say a written key is ignored by this case (e.g. velocities of an altitude sweep,
# damping next to damping_table): such a key is left out, the run did not read it
_IGNORED_CODES = ("CFG-KEY-001", "CFG-KEY-002", "CFG-KEY-003", "CFG-CONFLICT-002")


def write_resolved_config(values: dict, base, path, source=None) -> None:
    """Write ``config_resolved.txt`` (see the module docstring for the conventions)."""
    from .parser import parse_text
    from .specs import resolve
    path = Path(path)
    if values.get("_study"):
        out = study_values(values, base, path.parent)
        text = _render(out, [], source).replace(" - defaults included", ": parameter study", 1).replace(
            "; only the keys this route/mode reads", "; the keys as given; every run has its own file in cases/", 1)
        path.write_text(text, encoding="utf-8")
        return
    out, notes = reproducible_values(values, base, path.parent)
    pruned = []
    for _ in range(3):                              # a key the preflight calls ignored is left out
        try:
            _, rep = resolve(parse_text(_render(out, notes, source), path))
        except Exception:                           # noqa: BLE001 - the file is still written as is
            break
        drop = {d.field for d in rep.diagnostics
                if d.severity.name == "WARNING" and d.code in _IGNORED_CODES and d.field in out
                and d.field not in ("model", "mode")
                and (d.code != "CFG-CONFLICT-002" or "ignored" in d.message)}
        if not drop:
            break
        pruned += sorted(drop)
        out = {k: x for k, x in out.items() if k not in drop}
    if pruned:
        notes = notes + [f"ignored by this case (preflight), left out: {', '.join(pruned)}"]
    path.write_text(_render(out, notes, source), encoding="utf-8")
