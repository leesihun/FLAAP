"""AI-CAE4ALL-style launcher: flat ``key value`` configs, preflight diagnostics,
route specs and a fixed output contract (see ``docs/CONFIGURATION.md`` and
``docs/OUTPUT_FORMAT.md``)."""
from pathlib import Path

from .diagnostics import Diagnostic, DiagnosticReport, Severity, render_report
from .parser import parse_config, parse_text, write_config
from .specs import ROUTES, resolve
from .study_spec import STUDY_KEYS

__all__ = ["Diagnostic", "DiagnosticReport", "Severity", "render_report", "parse_config", "parse_text",
           "write_config", "ROUTES", "resolve", "run_config"]


def run_config(path, output_dir=None, verbose=True, overrides=None):
    """Preflight + run a config file from Python; returns the results.txt content as a dict.

    ``output_dir`` replaces that of the config; a relative path starts at the current folder.

    ``overrides`` (dict) replaces resolved values after the preflight, e.g. ``{"plots": False}``; in a parameter
    study every run gets them, so the varied settings and the study keys themselves are refused (ValueError). So is
    ``aero_deck_flutter``: the preflight has already put the flight points of that card into the values.
    """
    from .runner import run
    pc = parse_config(path)
    vals, rep = resolve(pc)
    if rep.has_errors():
        raise ValueError(render_report(rep))
    if output_dir:
        vals["output_dir"] = str(Path(output_dir).absolute())
    study = vals.get("_study")
    fixed = {*STUDY_KEYS, *(s.key for s in study["settings"])} if study else STUDY_KEYS
    refused = [k for k in overrides or {} if k in fixed]
    if refused:
        raise ValueError(f"overrides cannot change {', '.join(refused)}: the parameter study is read from the config.")
    for k in ("aero_deck_flutter", "aero_deck_ase", "aero_deck_gloads"):
        if k in (overrides or {}) and overrides[k] != vals.get(k):
            raise ValueError(f"overrides cannot change {k}: the cards of the deck are read with the "
                             "config. Change it in the config file.")
    vals.update(overrides or {})
    return run(vals, pc.base_dir, verbose=verbose, config_path=pc.source_path,
               preflight_warnings=[f"{d.code}: {d.message}" for d in rep.diagnostics
                                   if d.severity.name == "WARNING"])
