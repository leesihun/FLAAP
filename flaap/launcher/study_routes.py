"""Parameter study: run the cases of a study (:mod:`flaap.launcher.study_spec`) and compare their results.

``runner.run`` calls :func:`route_study` instead of the route of the model when the config has study keys.  Every case
is a complete run of its own in ``cases/<setting>_<value>/`` (without figures); the study folder gets

* ``study.txt``: the settings, one row per run with its main results, and every result that changes from run to run;
* ``figures/study_<result>.png``: one chart per main result;
* ``results.txt``: the range of every main result, and the warnings of the runs, each once.

``study.txt`` is rewritten after every run, so a study that is stopped keeps the runs that are finished.
A run that fails does not stop the study; the study fails only when no run gives a result.
"""
from __future__ import annotations

import difflib
import math
import re
import shutil
import traceback
from pathlib import Path

from ..aero.shared import shared
from ..errors import InputError
from ..io.results_txt import write_result
from . import progress as _progress
from . import result_names as N
from . import study_spec as S
from .diagnostics import Severity

STAGE = "Parameter study"
MAX_OUTPUTS = 8                # results chosen without study_outputs
LIST_SHOWN, LIST_KEPT = 6, 30  # values of a list: offered as a main result / kept for study_outputs

# ----------------------------------------------------------------- which results
_ALWAYS = 2                    # so many main results are shown also when they are the same in every run
# what belongs to a flutter point; no main result of a study by itself
_NOT_CHOSEN = re.compile(r".*\.(mode|density|mach|flight_mach|altitude|k|q)\Z")


BELOW = "an instability may lie below (a mode is unstable where it enters the GAF table)"


def flatten(summary: dict) -> tuple[dict, dict]:
    """The numbers of ``summary`` as ``{path: number or None}`` and ``{path: note}``.

    ``path:n`` is value n of a list.  A flutter entry without a flutter point (``None``, or unstable from the first
    speed on) has the speed and frequency None and a note, so the run shows as "no value" and not as missing."""
    out: dict = {}
    notes: dict = {}

    def add(path, v):
        if isinstance(v, dict):
            for k, x in v.items():
                add(f"{path}.{k}" if path else str(k), x)
        elif isinstance(v, (list, tuple)):
            if v and all(S._is_num(x) or x is None for x in v):
                for i, x in enumerate(v[:LIST_KEPT]):
                    out[f"{path}:{i + 1}"] = _finite(x)
        elif v is None or S._is_num(v):
            out[path] = _finite(v)

    for key, v in summary.items():
        if key in ("warnings", "notices"):
            continue
        if key == "element_response":
            _elements(v, out, notes)
            continue
        if re.fullmatch(r"flutter_[a-z]\w*", key) and N.is_result(key):
            kind = str(v.get("kind", "flutter")) if isinstance(v, dict) else ""
            if v is None or kind == "unstable-at-start":
                out[f"{key}.velocity"] = out[f"{key}.freq_hz"] = None
                notes[f"{key}.velocity"] = ("no flutter in the speed range" if v is None
                                            else "unstable from the first speed on")
                continue
            if kind and kind != "flutter":
                notes[f"{key}.velocity"] = kind.replace("-", " ")
        add(key, v)
    # a mode already unstable where it enters the GAF table (runner._unstable_entry): the speed of the run, or
    # its "no flutter", is not the whole answer
    for key in summary:
        if key.startswith("flutter_") and key.endswith("_unstable_entry"):
            p = key[:-len("_unstable_entry")] + ".velocity"
            notes[p] = f"{notes[p]}; {BELOW}" if p in notes else BELOW
    return out, notes


def _elements(rows, out, notes) -> None:
    """The motion of each nonlinear element (rows of ``element_response``): largest deflection and load, and the motion
    left after the last load (0 when it dies out, no value when it grows)."""
    for r in rows if isinstance(rows, (list, tuple)) else ():
        head, env = f"element_response.{r.get('name')}", "envelope_" if "envelope_max" in r else ""
        for name, pre, unit in (("peak", "", "unit"), ("load_peak", "load_", "load_unit")):
            u = str(r.get(unit) or "").replace(" ", "")
            x = [abs(r[c]) for c in (f"{pre}{env}max", f"{pre}{env}min") if S._is_num(r.get(c))]
            out[f"{head}.{name}" + (f"_{u}" if u else "")] = _finite(max(x, default=None))
        state = r.get("after_load")
        if state:
            path = f"{head}.motion_left_{r.get('unit') or ''}".rstrip("_")
            a = r.get("after_load_amplitude_limit", r.get("after_load_amplitude"))
            out[path] = 0.0 if state == "decays" else None if state == "grows" or not S._is_num(a) else _finite(a)
            if state != "decays":
                notes[path] = str(state)


def _finite(x):
    return None if x is None or not math.isfinite(x) else x


def _column(runs, path):
    return [r["flat"].get(path) for r in runs]


def varies(col) -> bool:
    x = [v for v in col if v is not None]
    if not x:
        return False
    return len(x) < len(col) or max(x) - min(x) > 1e-9 * max(abs(max(x)), abs(min(x)))


def _index(path: str) -> int:
    """n of ``path:n`` (value n of a list), else 0; a name may hold a colon itself (``peak.eta:mode 1``)."""
    m = re.search(r":(\d+)\Z", path)
    return int(m.group(1)) if m else 0


def choose_outputs(runs, model: str, asked=()) -> tuple[list[dict], list[str]]:
    """(outputs, messages): the results that are compared, ``[{path, label, unit}]``.  ``asked``: ``study_outputs``."""
    ok = [r for r in runs if r["status"] == "ok"]
    paths = list(dict.fromkeys(p for r in ok for p in r["flat"]))
    msgs: list[str] = []
    if asked:
        chosen = []
        low = {p.lower(): p for p in paths}
        for a in asked:
            t = str(a).strip().lower().removeprefix("summary.")
            hit = [low[t]] if t in low else [p for q, p in low.items() if q.startswith((t + ".", t + ":"))]
            hit = [p for p in hit if p not in chosen]
            if not hit and not any(p.lower() == t for p in chosen):
                near = difflib.get_close_matches(t, list(low), n=3, cutoff=0.5)
                msgs.append(f"{a} is not a result of these runs, so it is left out."
                            + (f" Similar results: {', '.join(low[n] for n in near)}." if near else ""))
            chosen += hit
        if chosen:
            return _named(chosen[:4 * MAX_OUTPUTS], ok, model), msgs
    ranked = sorted(((h[0], _index(p), n, p) for n, p in enumerate(paths) if (h := N.headline(p, model))
                     and _index(p) <= LIST_SHOWN), key=lambda t: t[:3])
    chosen, seen = [], []
    for _, _, _, p in ranked:
        col = _column(ok, p)
        flutter = N.FLUTTER.match(p) is not None
        if all(v is None for v in col) and not (flutter and p.endswith("velocity")):
            continue
        if len(ok) > 1 and not varies(col) and (len(chosen) >= _ALWAYS or col[0] == 0):
            continue                                                # zero in every run: CL of a symmetric flow
        if (m := re.match(r"root_loads\.(Mx|Fz)", p)) and any(
                re.match(rf"(peak|loads|peak_loads)\.root\w*\.{m.group(1)}(\.\w+)?\Z", q) for q in chosen):
            continue                                                # the load station at the root says it already
        if (m := re.match(r"(.+)\.(fsm|mdm|mam)\Z", p)) and any(q.startswith(m.group(1) + ".") for q in chosen):
            continue                                                # the same load by another method
        same = (N.describe(p)[1], col)
        if same in seen and any(v is not None for v in col):       # V_f_open = flutter_open.velocity
            continue
        chosen.append(p)
        seen.append(same)
        if len(chosen) == MAX_OUTPUTS:
            break
    if not any(varies(_column(ok, p)) for p in chosen):
        more = [p for p in _others(paths, chosen, ok) if not _NOT_CHOSEN.match(p)]
        chosen += more[:max(LIST_SHOWN - len(chosen), 0)]
    return _named(chosen, ok, model), msgs


def _others(paths, main, ok) -> list[str]:
    """The further results that change from run to run, without one that repeats another number."""
    seen = [(N.describe(p)[1], _column(ok, p)) for p in main]
    out = []
    for p in N.offered(paths):
        if p in main or _index(p) > LIST_SHOWN or not varies(col := _column(ok, p)):
            continue
        if (same := (N.describe(p)[1], col)) not in seen:
            seen.append(same)
            out.append(p)
    return out


def _named(paths, ok, model) -> list[dict]:
    heads = {p: N.headline(p, model) for p in paths}
    methods = {h[3] for h in heads.values() if h and h[3]}
    out = []
    for p in paths:
        h = heads[p]
        if h is None:
            name, unit = N.describe(p)
            out.append({"path": p, "label": name, "unit": unit})
            continue
        label = h[1]
        if h[3]:
            kinds = {r["notes"].get(f"flutter_{h[3]}.velocity") for r in ok if r["flat"].get(p) is not None}
            if {k and k.split(";")[0] for k in kinds} == {"divergence"}:
                label = label.replace("Flutter", "Divergence")
            if len(methods) > 1:
                label += f", {N.METHODS.get(h[3], h[3].replace('_', ' '))}"
        out.append({"path": p, "label": label, "unit": h[2]})
    twice = {o["label"] for o in out if sum(q["label"] == o["label"] for q in out) > 1}
    for o in out:
        if o["label"] in twice:
            o["label"] += f" ({o['path']})"
    return out


# ----------------------------------------------------------------- the runs
def _slug(text: str, n: int = 60) -> str:
    s = re.sub(r"[^A-Za-z0-9_.+-]+", "-", str(text)).strip("-. ")[:n].rstrip("-. ")
    return s or "value"


def folder_name(settings, combo, taken) -> str:
    """``mach_0.5`` / ``surface1-tip_chord_1.2__altitude_0``: a folder of its own for every run."""
    from .parser import PATH_KEYS
    each = 60 // len(settings)
    name = "__".join(
        f"{_slug(s.text, 28)}_{_slug(Path(str(x)).stem if s.key in PATH_KEYS else s.show(x), max(each - 29, 12))}"
        for s, x in zip(settings, combo))
    out, i = name, 2
    while out.lower() in taken:
        out, i = f"{name}_{i}", i + 1
    taken.add(out.lower())
    return out


def _overrides(values: dict, st: dict, settings) -> dict:
    """Values changed after the config was read (``run_config(overrides=...)``): every run of the study has them."""
    old, studied = st["resolved"], {s.key for s in settings}
    return {k: x for k, x in values.items() if not k.startswith("_") and k not in S.STUDY_KEYS and k not in studied
            and k not in ("output_dir", "model", "mode") and (k not in old or old[k] != x)}


def _clear(root: Path):
    """Remove the runs of an earlier study (the folders that hold a run; a shared aero_cache stays)."""
    if root.is_dir():
        for p in root.iterdir():
            if p.is_dir() and ((p / "results.txt").is_file() or (p / "progress.txt").is_file()):
                shutil.rmtree(p, ignore_errors=True)


def _case_values(st, settings, combo, folder: Path, base: Path, title: str, extra: dict):
    """(resolved values, report) of one run."""
    from .specs import _resolve_one
    given = S.apply({**st["given"], **extra}, settings, combo, st["resolved"])
    given.update(title=f"{title} - {S.describe_combo(settings, combo)}", plots=False, output_dir=str(folder))
    for k in ("gaf_save", "mesh_save"):             # a file written by every run goes to the folder of the run
        x = given.get(k)
        if isinstance(x, str) and x.strip().lower() not in ("", "none", "auto", "false", "true"):
            given[k] = str(folder / Path(x.strip()).name)
    return _resolve_one(S.case_config(Path(base) / "study.txt", {}, given))


def _run_one(out, st, settings, combo, folder, base, title, extra) -> dict:
    """Run one case: its record ``{status, note, flat, notes, warnings}``; it never stops the study."""
    from .runner import run
    rec = {"status": "failed", "note": "", "flat": {}, "notes": {}, "warnings": []}
    try:
        vals, rep = _case_values(st, settings, combo, folder, base, title, extra)
        if rep.has_errors():
            err = [d for d in rep.sorted() if d.severity is Severity.ERROR]
            first = next((d for d in err if not d.caused_by), err[0])
            rec.update(status="refused", note=first.message, error=first)
            return rec
        pre = [d.message for d in rep.diagnostics if d.severity is Severity.WARNING]
        res = run(vals, base, verbose=False, config_path=folder / "config_resolved.txt", preflight_warnings=pre)
    except Exception as exc:                        # noqa: BLE001 - recorded, the other runs go on
        out.log(traceback.format_exc())
        rec["note"] = f"{type(exc).__name__}: {exc}"
        return rec
    finally:
        _progress.activate(out)                     # the run had made itself the active output
    if res["status"] != "ok":
        rec["note"] = str(res.get("error") or "failed")
        rec["field"], rec["hint"] = res.get("error_field"), res.get("error_hint")
        return rec
    rec["status"] = "ok"
    rec["flat"], rec["notes"] = flatten(res["summary"])
    w = res["summary"].get("warnings") or []
    rec["warnings"] = [str(t) for t in (w if isinstance(w, list) else [w])]
    return rec


def route_study(out, values: dict, base):
    """All runs of the study of ``values["_study"]`` and their comparison (see the module docstring)."""
    st = values["_study"]
    settings = st["settings"]
    base, model = Path(base), values["model"]
    title = str(values.get("title") or model)
    combos = S.combinations(settings)
    extra = _overrides(values, st, settings)
    root = out.dir / "cases"
    _clear(root)
    out.stage(STAGE)
    out.log("  " + "; ".join(f"{s.label}: {', '.join(s.with_unit(x) for x in s.values)}" for s in settings))
    out.summary["study"] = {"n_runs": len(combos), "n_ok": 0, "settings": [s.record() for s in settings]}
    runs, taken, outputs, msgs = [], set(), [], []
    out.progress(0, len(combos), "runs")
    with shared() as store:                         # the runs use the same aerodynamics where nothing in it changes
        for i, combo in enumerate(combos):
            name = folder_name(settings, combo, taken)
            rec = _run_one(out, st, settings, combo, root / name, base, title, extra)
            rec.update(combo=combo, folder=f"cases/{name}" if (root / name).is_dir() else None)
            runs.append(rec)
            outputs, msgs = choose_outputs(runs, model, st["outputs"])
            out.log(f"  {S.describe_combo(settings, combo)}: {_line(rec, outputs)}")
            write_result(out.dir / "study.txt", "study", _table(settings, runs, outputs, values, len(combos)), title)
            out.progress(i + 1, len(combos), "runs")
    for kind, (again, new) in store.counts.items():
        if again:
            out.log(f"  Aerodynamic {kind}: {new} computed, {again} used again")
    ok = [r for r in runs if r["status"] == "ok"]
    out.summary["study"]["n_ok"] = len(ok)
    out.data("study", _table(settings, runs, outputs, values, len(combos)), "study", "Parameter study: all runs")
    if not ok:
        first = runs[0]
        raise InputError(f"None of the {len(runs)} runs of the study gave a result. "
                         f"{S.describe_combo(settings, first['combo'])}: {first['note']}",
                         field_name="study_values", hint=first.get("hint"))
    out.summary["study_range"] = _ranges(settings, runs, outputs)
    _warnings(out, settings, runs, outputs, msgs, st.get("refused") or ())
    if values.get("plots", True) is not False:
        out.stage(_progress.S_FIGURES)
        plot_study(out, settings, runs, outputs)


def _value(v, unit) -> str:
    return f"{v:.6g} {unit}".rstrip()


def _line(rec, outputs) -> str:
    """One run in the log: its first results, or why it has none."""
    if rec["status"] != "ok":
        return f"{rec['status']} - {rec['note']}"
    txt = [f"{o['label']} {_value(v, o['unit'])}" for o in outputs[:3] if (v := rec["flat"].get(o["path"])) is not None]
    note = _note(rec, outputs)
    return ", ".join(txt + ([note] if note else [])) or "no result to compare"


def _note(rec, outputs) -> str:
    """The notes of the results shown ("no flutter in the speed range"), each once."""
    paths = [o["path"] for o in outputs]
    several = len({p for p in rec["notes"] if p in paths}) > 1
    txt = {}
    for p, t in rec["notes"].items():
        if p in paths:
            txt.setdefault(t, []).append(N.METHODS.get(p[8:].split(".")[0], p[8:].split(".")[0]))
    if len(txt) == 1 and len(next(iter(txt.values()))) == sum(p.endswith(".velocity") for p in paths):
        return next(iter(txt))
    return "; ".join(f"{t} ({', '.join(m)})" if several or len(paths) > 2 and len(m) < len(rec["notes"]) else t
                     for t, m in txt.items())


def _table(settings, runs, outputs, values, n_runs) -> dict:
    """The contents of ``study.txt``."""
    ok = [r for r in runs if r["status"] == "ok"]
    main = [o["path"] for o in outputs]
    rows = []
    for i, r in enumerate(runs):
        row = {"run": i + 1, **{s.text: x for s, x in zip(settings, r["combo"])}, "status": r["status"]}
        row.update({p: r["flat"].get(p) for p in main})
        row.update(note=(_note(r, outputs) if r["status"] == "ok" else r["note"]) or None,
                   n_warnings=len(r["warnings"]), folder=r["folder"])
        rows.append(row)
    others = _others(dict.fromkeys(p for r in ok for p in r["flat"]), main, ok)
    listed = [dict(o, main=True, varies=varies(_column(ok, o["path"]))) for o in outputs]
    for o in _named(others, ok, values["model"]):
        listed.append(dict(o, main=False, varies=True))
    d = {"model": values["model"], "mode": values["mode"], "n_runs": n_runs, "n_done": len(runs), "n_ok": len(ok),
         "settings": [dict(s.record(), numeric=s.numeric) for s in settings]}
    if listed:
        d["outputs"] = listed
    d["runs"] = rows
    if others:
        d["values"] = {p: _column(runs, p) for p in others}
    return d


def _ranges(settings, runs, outputs) -> list[dict]:
    """The smallest and the largest value of every result and the settings that give them (not for a result that is
    the same in every run)."""
    out = []
    for o in outputs:
        have = [(r["flat"][o["path"]], r["combo"]) for r in runs if r["flat"].get(o["path"]) is not None]
        row = {"output": o["path"], "label": o["label"], "unit": o["unit"] or None, "n_values": len(have),
               "min": None, "min_at": None, "max": None, "max_at": None}
        if have:
            lo, hi = min(have, key=lambda t: t[0]), max(have, key=lambda t: t[0])
            row.update(min=lo[0], max=hi[0])
            if varies([v for v, _ in have]):
                row.update(min_at=S.describe_combo(settings, lo[1]), max_at=S.describe_combo(settings, hi[1]))
        out.append(row)
    return out


def _no_effect(settings, runs, outputs) -> list[str]:
    """A setting that changes none of the compared results: most often another line of the config replaces it."""
    ok = {r["combo"]: r["flat"] for r in runs if r["status"] == "ok"}
    lst = []
    for j, s in enumerate(settings):
        rows: dict = {}
        for combo, flat in ok.items():
            rows.setdefault(combo[:j] + combo[j + 1:], []).append(flat)
        cols = [_column([{"flat": f} for f in row], o["path"]) for row in rows.values() if len(row) > 1 for o in outputs]
        if cols and not any(varies(c) for c in cols):
            lst.append(f"{s.label} changes none of the compared results. Another line of the config may take its place, "
                       "or these results do not depend on it.")
    return lst


def _warnings(out, settings, runs, outputs, msgs, told=()):
    """Warnings of the study: runs without a result, results without a value, and the warnings of the runs, a text
    that differs only in its numbers once, with the runs it belongs to.  ``told``: runs that the check of the config has
    reported as left out."""
    combos = [r["combo"] for r in runs]

    def who(idx):
        return S._who(settings, combos, idx)

    lst = list(msgs) + _no_effect(settings, runs, outputs)
    bad: dict = {}
    for i, r in enumerate(runs):
        if r["status"] != "ok" and i not in told:
            bad.setdefault((r["status"], r["note"]), []).append(i)
    for (state, note), idx in bad.items():
        lst.append(f"{who(idx)}: {'not run' if state == 'refused' else 'the run failed'}. {note}")
    good = [i for i, r in enumerate(runs) if r["status"] == "ok"]
    for o in outputs:
        none = [i for i in good if runs[i]["flat"].get(o["path"]) is None]
        if none and o["path"].endswith(".velocity"):
            by: dict = {}
            for i in none:
                by.setdefault(runs[i]["notes"].get(o["path"], "no value"), []).append(i)
            for note, idx in by.items():
                head = "Every run" if len(idx) == len(runs) else who(idx)
                lst.append(f"{head}: {note} ({o['label']}).")
    groups: dict = {}
    for i in good:
        for w in dict.fromkeys(runs[i]["warnings"]):
            if not w.startswith("Before the run: "):        # the check of the config has reported these already
                groups.setdefault(re.sub(r"\d+(?:\.\d+)?(?:e[+-]?\d+)?", "#", w), []).append((i, w))
    for hits in groups.values():
        idx = sorted({i for i, _ in hits})
        head = "Every run" if len(idx) == len(runs) and len(runs) > 1 else who(idx)
        same = len({w for _, w in hits}) == 1
        lst.append(f"{head}: {hits[0][1]}" + ("" if same else " (numbers of the first of these runs)"))
    if lst:
        out.summary["warnings"] = lst
        for w in lst:
            out.log(f"  WARNING: {w}")


# ----------------------------------------------------------------- figures
SERIES = ("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647")
INK, INK2, GRID = "#1f2933", "#5b6673", "#e3e7ec"


def _colors(n: int, ordered: bool):
    """Fixed hues for up to 8 named curves; one hue from light to dark for a longer row of numbers."""
    if n <= len(SERIES) and not (ordered and n > 4):
        return list(SERIES[:n])
    from matplotlib.colors import LinearSegmentedColormap, to_hex
    cm = LinearSegmentedColormap.from_list("one_hue", ["#9cc5f2", "#257de0", "#0c3a70"])
    return [to_hex(cm(i / max(n - 1, 1))) for i in range(n)]


def plot_study(out, settings, runs, outputs):
    """One chart per result: the first setting along x, one curve per value of the second."""
    from .runner import _plt
    plt = _plt()
    a, b = settings[0], settings[1] if len(settings) > 1 else None
    ax_vals = sorted(a.values) if a.numeric else list(a.values)
    b_vals = list(b.values) if b else [None]
    colors = _colors(len(b_vals), bool(b and b.numeric))
    at = {r["combo"]: r["flat"] for r in runs}
    taken: set = set()
    for o in outputs:
        curves = [[at[(x, y) if b else (x,)].get(o["path"]) for x in ax_vals] for y in b_vals]
        if not any(v is not None for c in curves for v in c):
            continue
        fig, ax = plt.subplots(figsize=(7.2, 4.4))
        x = ax_vals if a.numeric else list(range(len(ax_vals)))
        drawn: list = []                            # [colour, curve, values of b]: equal curves are one line
        for y, c, col in zip(b_vals, curves, colors):
            twin = next((d for d in drawn if _same(d[1], c)), None)
            if twin:
                twin[2].append(y)
            else:
                drawn.append([col, c, [y]])
        for col, c, ys in drawn:
            ax.plot(x, [math.nan if v is None else v for v in c], "-o", color=col, lw=2, ms=8, mec="white", mew=1.6,
                    label=_curve_label(b, ys) if b else None, solid_capstyle="round", clip_on=False, zorder=3)
        if not a.numeric:
            ax.set_xticks(x, [_short(a.show(v)) for v in ax_vals], rotation=0 if len(x) <= 6 else 30,
                          ha="center" if len(x) <= 6 else "right")
        ax.set_xlabel(a.label + (f" [{a.unit}]" if a.unit else ""), color=INK2)
        ax.set_ylabel(o["label"] + (f" [{o['unit']}]" if o["unit"] else ""), color=INK2)
        ax.set_title(f"{o['label']} against {_lower(a.label)}", loc="left", color=INK, fontsize=11)
        flat = [v for c in curves for v in c if v is not None]
        if max(flat) - min(flat) <= 1e-9 * max(abs(max(flat)), abs(min(flat))):     # one level: no scale of round-off
            m = flat[0]
            ax.set_ylim(m - (abs(m) * 0.1 or 1), m + (abs(m) * 0.1 or 1))
        ax.ticklabel_format(axis="y", useOffset=False)
        ax.grid(True, color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        ax.tick_params(colors=INK2, length=0)
        for side, sp in ax.spines.items():
            sp.set_visible(side in ("left", "bottom"))
            sp.set_color("#b8c0ca")
        if b:
            leg = ax.legend(title=b.label, frameon=False, loc="center left", bbox_to_anchor=(1.01, 0.5),
                            ncol=1 if len(drawn) <= 14 else 2, labelcolor=INK, alignment="left")
            leg.get_title().set_color(INK2)
        name = _slug(o["path"].replace(":", "_"), 60).replace(".", "_")
        while name.lower() in taken:
            name += "_"
        taken.add(name.lower())
        out.savefig(fig, f"study_{name}.png", f"{o['label']} against {_lower(a.label)}")


def _same(p, q) -> bool:
    return all((u is None) == (v is None) and (u is None or not varies([u, v])) for u, v in zip(p, q))


def _curve_label(b, ys) -> str:
    if len(ys) == 1:
        return b.with_unit(ys[0])
    names = [b.with_unit(y) for y in ys]
    return (", ".join(names) if len(ys) <= 3 else f"{names[0]} to {names[-1]}" if b.numeric else
            f"{names[0]}, {names[1]} and {len(ys) - 2} more") + "\n(same result)"


def _short(t: str, n: int = 22) -> str:
    t = Path(t).name if "/" in t or "\\" in t else t
    return t if len(t) <= n else t[:n - 1] + "…"


def _lower(label: str) -> str:
    """The label inside a sentence: 'Mach number' keeps its capital, 'Altitude' does not."""
    first = label.split(" ")[0]
    if first in ("Mach", "Rayleigh", "Young's", "Poisson") or not first[1:].islower() or ":" in label:
        return label
    return label[0].lower() + label[1:]
