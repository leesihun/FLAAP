"""Run progress for FLAAP Studio and the command line: stages, item counts and ``progress.txt``.

``Output.plan(names)`` declares the stages of a route at its start, ``Output.stage(name)`` marks the start of
one stage and ``Output.progress(done, total, what)`` counts the items of the loop of that stage (flight speeds,
reduced frequencies, gust gradients ...).  Each call writes a readable log line and replaces ``progress.txt`` of
the run folder (config grammar, see ``docs/OUTPUT_FORMAT.md``).  The helpers here let code that has no ``out``
(``builder.build_case``) and loops that live in library code report without editing the library:

* :func:`stage` goes to the output of the running case (set by ``runner.run`` through :func:`activate`);
* :func:`count_calls` wraps a callable so that every call counts one item;
* :func:`watch_method` does the same for a method of one object during a ``with`` block.

Nothing here touches a numerical result: a wrapper calls the original function with the same arguments.
"""
from __future__ import annotations

from contextlib import contextmanager

_ACTIVE = None            # the Output of the run in progress (runner.run)


def activate(out):
    global _ACTIVE
    _ACTIVE = out


def deactivate(out=None):
    global _ACTIVE
    if out is None or _ACTIVE is out:
        _ACTIVE = None


def active():
    return _ACTIVE


def stage(name: str, index=None, count=None):
    """``out.stage(name)`` of the running case; a no-op outside ``runner.run``."""
    if _ACTIVE is not None:
        _ACTIVE.stage(name, index, count)


def run_log(*msg):
    """A line of the running case: into its ``log.txt`` (and on the screen unless it runs quietly); printed outside
    ``runner.run``."""
    if _ACTIVE is not None:
        _ACTIVE.log(*msg)
    else:
        print(*msg)


def progress(done, total, what=""):
    if _ACTIVE is not None:
        _ACTIVE.progress(done, total, what)


def count_calls(fn, total: int, what: str, out=None):
    """``fn`` wrapped so that each call reports one finished item of ``total`` (noun ``what``)."""
    o = out or _ACTIVE
    if o is None or total < 1:
        return fn
    state = {"n": 0}
    o.progress(0, total, what)

    def wrapped(*a, **kw):
        r = fn(*a, **kw)
        state["n"] += 1
        o.progress(min(state["n"], total), total, what)
        return r
    wrapped.__wrapped__ = fn
    return wrapped


@contextmanager
def watch_method(obj, name: str, total: int, what: str, out=None):
    """During the block every call of ``obj.<name>`` (an instance method, or a function of a module) counts one
    item of ``total``.  The original is restored afterwards, also when the block raises."""
    o = out or _ACTIVE
    if o is None or total < 1:
        yield
        return
    had = name in getattr(obj, "__dict__", {})
    orig = getattr(obj, name)
    wrapped = count_calls(orig, total, what, o)
    setattr(obj, name, wrapped)
    try:
        yield
    finally:
        if had:
            setattr(obj, name, orig)
        else:
            try:
                delattr(obj, name)
            except AttributeError:
                setattr(obj, name, orig)


# ----------------------------------------------------------------------------------------------------------
# stage plans: the stages of a route, known at its start ("3 of 6" is then true)
# ----------------------------------------------------------------------------------------------------------
S_STRUCT = "Structure and modes"
S_MESH = "Aerodynamic mesh"
S_COUPLE = "Structure-aero coupling"
S_AERO = "Aerodynamic matrices"
S_FIGURES = "Figures"
S_WRITE = "Writing results"          # always the last stage; started by ``runner.run``


def _build_stages(v: dict, need_aero: bool = True, need_modes: bool = True) -> list[str]:
    """Stages ``builder.build_case`` passes through (it reports them itself)."""
    if need_modes:
        return [S_STRUCT] + ([S_MESH, S_COUPLE] if need_aero else [])
    if not need_aero:
        return [S_STRUCT]
    from .builder import surfaces_from_values
    return [S_MESH] if surfaces_from_values(v) is not None else [S_STRUCT, S_MESH]


def stage_plan(v: dict) -> list[str]:
    """Stage names of the route of the resolved values ``v`` (plain words), last one ``Writing results``.
    ``runner.run`` hands this to ``Output.plan``; the route code and the builder then call ``stage(name)`` with
    the same words.  A stage that a particular input skips only leaves a gap in the numbering."""
    model, mode = str(v.get("model", "")), str(v.get("mode", ""))
    plots = v.get("plots", True) is not False
    if v.get("_study"):                             # the runs have their own progress.txt in cases/<run>/
        return ["Parameter study"] + ([S_FIGURES] if plots else []) + [S_WRITE]
    if model == "tsd" and mode in ("flutter", "gaf"):
        model, mode = "flutter", ("pk" if mode == "flutter" else "gaf")
    if model == "modal":
        need = any(str(k).startswith("surface") for k in v) or str(v.get("structure")) in (
            "goland", "goland_ctrl", "beam", "agard445", "plate", "demo_aircraft")
        plan = _build_stages(v, need) + ([S_FIGURES] if plots else [])
        if mode == "correlation":
            plan = [S_STRUCT, "Comparison with the test"] + ([S_FIGURES] if plots else [])
        elif mode == "update":
            plan = ["Start model", "Model updating", S_STRUCT] + ([S_FIGURES] if plots else [])
        elif mode == "static":                      # launcher/static_routes.py
            plan = ["Structure", "Static solution", "Element stresses"]
    elif model == "aero":
        plan = _build_stages(v, True, False) + ["Steady aerodynamics" if mode != "heating" else "Aerodynamic heating"]
    elif model == "tsd":
        plan = _build_stages(v, True, False) + ["Transonic mean flow"]
    elif model == "uvlm" and mode == "flutter":
        plan = _build_stages(v) + [S_AERO, "Flutter solution"]
    elif model == "uvlm":
        plan = _build_stages(v, True, False) + (["Steady aerodynamics"] if mode == "steady" else ["Time stepping"])
    elif model == "flutter" and mode == "uq":
        plan = _build_stages(v) + ["Monte-Carlo samples"] + ([S_FIGURES] if plots else [])
    elif model == "flutter":
        plan = _build_stages(v) + [S_AERO] + ([] if mode == "gaf" else ["Flutter solution"]) + (
            [S_FIGURES] if plots else [])
    elif model == "gust":
        plan = _build_stages(v) + [S_AERO, "Gust response"]
    elif model == "trim":
        plan = _build_stages(v) + [S_AERO, "Load cases" if mode == "survey" else "Static solution"]
    elif model == "maneuver":
        plan = _build_stages(v) + [S_AERO, "Maneuver response"]
    elif model == "transient":
        vac = bool(v.get("in_vacuo", False))
        plan = _build_stages(v, not vac or bool(v.get("hinge_dof"))) + ([] if vac else [S_AERO]) + [
            "Frequency response" if mode == "frequency" else "Transient response"]
    elif model == "freeplay":
        plan = (["Plant model"] if str(v.get("structure", "section")) in ("section", "goland_flap")
                else _build_stages(v) + [S_AERO]) + ["Limit-cycle analysis"]
    elif model == "ase":
        from .ase_spec import NL_PLANTS
        plan = (["Plant model"] if str(v.get("structure", "section")) in NL_PLANTS
                else _build_stages(v) + [S_AERO]) + ["Control-loop analysis"]
    elif model == "whirl" and mode in ("forward", "upward"):
        plan = ["Rotor and pylon model", "Whirl flutter solution"]
    elif model == "whirl":
        need = str(v.get("whirl_coupling", "")).lower() != "rotor_aero_only"
        plan = _build_stages(v, need) + ([S_AERO] if need else []) + ["Whirl flutter solution"]
    else:
        return []
    return plan + [S_WRITE]
