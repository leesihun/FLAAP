"""FLAAP Studio - local browser GUI for the FLAAP launcher.

    python studio/start_studio.py [--port 8765] [--no-browser]

Python standard library only (http.server + threading + subprocess + json).
Serves ``studio/web`` and a small JSON API; binds 127.0.0.1 only.

API
    GET  /api/models                 route specs (modes, key groups, defaults, choices)
    GET  /api/presets                preset planforms (goland, agard445, demo_aircraft, ...)
    GET  /api/configs                configs/**/*.txt and studio_runs/*/config_*.txt
    GET  /api/config?path=           raw config text
    POST /api/study    {text, source?}           the settings of the case that a parameter study can vary
    POST /api/validate {text, source?}           preflight diagnostics
    POST /api/preview  {text, source?}           real DLM boxes, structure nodes and spline check (no analysis)
    POST /api/run      {text, name, source?, animations?}
                                     save + launch FLAAP_main.py, returns job id; ``animations``
                                     true / false sets ``animation`` in a run copy (run_<name>.txt) only
    GET  /api/preset_conditions?structure=&model=&mode=
                                     analysis keys of the shipped configs/ file for a built-in structure
    GET  /api/run_exists?name=       does studio_runs/<name> (or its output) already exist
    POST /api/save     {text, name, source?, replace?}   save without running: studio_runs/<name>/config_<name>.txt
    GET  /api/job?id=&since=         job status + log lines from index ``since``
    GET  /api/jobs                   all jobs of this session
    POST /api/cancel   {id}          terminate a running job
    POST /api/delete_runs {names}    delete Studio-made runs (output/studio_<name>, studio_runs/<name>) only
    POST /api/rename_run {name, new} rename a Studio-made run (both folders and its saved config)
    POST /api/delete_case {name}     delete a saved case: studio_runs/<name>/ only (its results stay)
    GET  /api/outputs                output/* run dirs with results.txt
    GET  /api/study_run?path=        one run of a parameter study (output/<run>/cases/<case>), as /api/outputs lists runs
    GET  /api/study_case?path=       the config text of that run (the study's case with its values), for the editor
    GET  /api/file?path=             raw PNG / TXT / CSV / JSON below output/ only
    GET  /api/result?path=           a FLAAP result text file (results.txt, modes.txt,
                                     flutter_*.txt ...) parsed by flaap.io.results_txt

FLAAP writes every result as a plain-text file (``key value`` lines and
``table ... end`` blocks); the viewers read those files through /api/result.
"""
from __future__ import annotations

import argparse
import filecmp
import json
import math
import mimetypes
import os
import re
import shutil
import subprocess
import sys
import threading
import time
import traceback
import uuid
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

STUDIO = Path(__file__).resolve().parent
ROOT = STUDIO.parent
WEB = STUDIO / "web"
OUTPUT = ROOT / "output"
CONFIGS = ROOT / "configs"
RUNS = ROOT / "studio_runs"
MAIN = ROOT / "FLAAP_main.py"

if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from studio.load_view import library as load_library  # noqa: E402
from flaap.launcher import specs as S  # noqa: E402
from flaap.launcher import study_spec as STUDY  # noqa: E402
from flaap.launcher.words_spec import MODE_TIP  # noqa: E402
from flaap.io.results_txt import read_result  # noqa: E402
from flaap.launcher.parser import PATH_KEYS, parse_text  # noqa: E402

MIME = {".html": "text/html; charset=utf-8", ".js": "text/javascript; charset=utf-8",
        ".mjs": "text/javascript; charset=utf-8", ".css": "text/css; charset=utf-8",
        ".json": "application/json; charset=utf-8", ".png": "image/png", ".svg": "image/svg+xml",
        ".gif": "image/gif",
        ".txt": "text/plain; charset=utf-8", ".csv": "text/plain; charset=utf-8", ".ico": "image/x-icon",
        ".woff2": "font/woff2"}
FILE_EXT = {".json", ".png", ".gif", ".txt", ".csv"}
# other files a run writes (load decks, exported matrices, meshes): listed and offered for download only
DOWNLOAD_EXT = {".inp", ".bdf", ".dat", ".nas", ".blk", ".npz", ".npy", ".vtk", ".vtu", ".vtp", ".frd", ".f06",
                ".op2", ".mat", ".h5", ".unv", ".stl", ".msh", ".rad"}
TEXT_DOWNLOAD = {".inp", ".bdf", ".dat", ".nas", ".blk", ".vtk", ".f06", ".frd", ".unv", ".rad", ".msh"}
MAX_BODY = 4 * 1024 * 1024
MAX_UPLOAD = 2 * 1024 ** 3            # structure files (.f06 / .op2-like text, .frd) can be large
UPLOADS = RUNS / "uploads"

CHOICES = {
    "model": list(S.ROUTES),
    "structure": list(S.STRUCTURES),
    "symmetry": ["none", "symmetric", "antisymmetric"],
    "struct_mirror": ["none", "x", "y", "z"],
    "spline": ["auto", "ips", "fps", "tps", "rbf", "beam", "volume", "legacy"],
    "aero_method": ["auto", "dlm", "zona6", "sonic", "zona7", "tsd", "uvlm", "machbox", "piston"],
    "material": ["aluminum", "steel", "titanium", "cfrp_quasi", "custom"],
    "fe_type": ["shell", "solid"],
    "sensor": ["tip_accel", "root_bending", "modal"],
    "units": list(S.UNIT_SYSTEMS),
}


def _spec_choices() -> dict:
    """Choice lists the spec validators enforce (`specs._choice(key, choices)` closures), so a value
    added to specs (e.g. aero_method zona7) reaches the form without editing this file."""
    out = {}
    for v in getattr(S, "COMMON_VALIDATORS", ()):
        code, cells = getattr(v, "__code__", None), getattr(v, "__closure__", None)
        if not code or not cells or not getattr(v, "__qualname__", "").startswith("_choice."):
            continue
        try:
            env = {n: c.cell_contents for n, c in zip(code.co_freevars, cells)}
            out[str(env["key"])] = [str(c) for c in env["choices"]]
        except Exception:  # noqa: BLE001
            continue
    return out


# keys that already render as a choice list take the spec's list (a key without one stays a text field,
# so the replay selectors that fill it keep working)
for _k, _c in _spec_choices().items():
    if _k in CHOICES:
        CHOICES[_k] = _c


def _group_name(g) -> str:
    named = [("Common", S.COMMON_KEYS), ("Structure", S.STRUCTURE_KEYS), ("Structure", S.PLANFORM_STRUCTURE_KEYS),
             ("Aerodynamics", S.AERO_KEYS),
             ("Aerodynamics (VLM)", S.VLM_AERO_KEYS), ("Load case", S.AERO_LOAD_KEYS),
             ("Flight", S.FLIGHT_KEYS), ("Gust", S.GUST_KEYS), ("Trim", S._TRIM_KEYS), ("Maneuver", S._MAN_KEYS),
             ("Trim / maneuver", S.TRIM_KEYS), ("Hinge DOF", S.HINGE_KEYS), ("Response output", S.RESPONSE_KEYS),
             ("Animation", S.ANIM_KEYS), ("UVLM", S.UVLM_KEYS),
             ("TSD", S.TSD_KEYS), ("Nonlinear / freeplay", S.NONLINEAR_KEYS), ("ASE", S.ASE_KEYS),
             ("Plant", S.NL_PLANT_KEYS), ("Section plant", S.SECTION_KEYS)]
    if getattr(S, "WHIRL_ROTOR_KEYS", None) is not None:
        named += [("Rotor", S.WHIRL_ROTOR_KEYS), ("Pylon / mast", S.WHIRL_PYLON_KEYS),
                  ("Flight / speed sweep", S.WHIRL_FLIGHT_KEYS)]
    if getattr(S, "WHIRL_WING_KEYS", None) is not None:
        named += [("Wing-mode mount", S.WHIRL_WING_KEYS)]
    if getattr(S, "TRANSIENT_LOAD_KEYS", None) is not None:
        named += [("Transient loads", S.TRANSIENT_LOAD_KEYS), ("Stores", S.TRANSIENT_STORE_KEYS)]
    for n, d in named:
        if g is d:
            return n
    if "gust_gradients" in g:
        return "Gust load alleviation"
    return "Other"


def _jsonable(v):
    if isinstance(v, (str, int, float, bool)) or v is None:
        return v
    if isinstance(v, (list, tuple)):
        return [_jsonable(x) for x in v]
    if isinstance(v, dict):
        return {str(k): _jsonable(x) for k, x in v.items()}
    return str(v)


def _key_entry(k, d, t, spec, route) -> dict:
    """One key of /api/models.  Besides key / desc / type / default / choices / structures it carries the words of
    flaap.launcher.words_spec (label, choices with a description per value, refers_to, syntax, auto ...)."""
    e = {"key": k, "desc": d, "type": t, "default": _jsonable(spec.defaults.get(k)),
         "choices": CHOICES.get(k), "structures": list(S.KEY_STRUCTURES[k]) if k in S.KEY_STRUCTURES else None}
    w = S.W.key_words(k, route)
    if w["choices"] is not None:
        # second names of a choice (spline tps / rbf = ips): a case file may hold them, the list offers each once
        e["choices"] = [c for c in w["choices"] if c not in S.W.SAME_CHOICE.get(k, {})]
    e.update({n: v for n, v in w.items() if n != "choices"})
    # a list the routes read as numbers (flaap.launcher.value_rules: 'n*', 'i*', '(n n)*', '(s n)*' ...): the form
    # refuses text in it at the field, as it does for a float / int key
    try:
        from flaap.launcher import value_rules as VR
        if k in VR.LIST_SHAPES:
            e["number_form"] = VR._shape_name(VR.LIST_SHAPES[k])
    except Exception:  # noqa: BLE001 - an older flaap without value_rules
        pass
    return e


def models_payload() -> dict:
    routes = {}
    for name, spec in S.ROUTES.items():
        groups, named = [], {}
        for g in (S.COMMON_KEYS,) + tuple(spec.key_groups):
            own = {"name": _group_name(g), "keys": []}
            groups.append(own)
            for k, (d, t) in g.items():
                e = _key_entry(k, d, t, spec, name)
                # a key that words_spec.KEY_GROUP names (uq_*, synthesis_* ...) goes to that panel, not its dict's
                n = e.get("group")
                if n and n != own["name"]:
                    if n not in named:
                        named[n] = {"name": n, "keys": []}
                        groups.append(named[n])
                    named[n]["keys"].append(e)
                else:
                    own["keys"].append(e)
            if g and not own["keys"]:          # every key of the dict moved to its named panel
                groups.remove(own)
        routes[name] = {"description": spec.description, "modes": dict(spec.modes), "groups": groups,
                        "mode_tips": MODE_TIP.get(name, {}),
                        "defaults": _jsonable(spec.defaults), "structures": list(spec.structures),
                        "required_by_mode": {m: list(r) for m, r in spec.required_by_mode.items()},
                        "mode_keys": {k: list(m) for k, m in spec.mode_keys.items()},
                        "essential": {m: list(r) for m, r in spec.essential.items()},
                        "field_lists": _field_lists(spec)}
    return {"routes": routes, "order": list(S.ROUTES), "tasks": S.tasks_payload(),
            "indexed": {k: fmt for k, (_, fmt) in S.INDEXED_PATTERNS.items()},
            "indexed_routes": _indexed_routes(),
            # indexed rows: choices of a field (sensorN kind, elementN type, nonlinearN type ...) and the fields
            # that hold a name defined elsewhere ({kind: [{field, position, refers_to, ...}]})
            "indexed_choices": S.W.indexed_choices(), "indexed_refs": S.W.ROW_REFS,
            "path_keys": sorted(PATH_KEYS), "choices": CHOICES,
            # structures whose run builds the aero planform from the nodes when no surfaceN is given
            "auto_surface_structures": list(_auto_surface_structures()),
            "aero_method_keys": {k: list(m) for k, m in S.AERO_METHOD_KEYS.items()},
            # routes (and modes; null = every mode) that read the jig shape incidenceN / twistN / airfoilN
            "jig_users": {m: (None if md is None else list(md)) for m, md in getattr(S, "JIG_USERS", {}).items()},
            "plant_defaults": _plant_defaults(), "plant_sensors": _plant_sensors(), "list_choices": _list_choices(),
            # what a built-in structure forces or defaults to (symmetry of demo_aircraft, nmodes, bref ...)
            "preset_defaults": _preset_defaults(),
            # E [Pa], nu, rho [kg/m^3] of each `material` name (builder.MATERIALS): what young / poisson /
            # material_density default to
            "materials": _materials()}


def _materials() -> dict:
    """``builder.MATERIALS`` as {name: [E, nu, rho]} (read-only; {} on an import error)."""
    try:
        from flaap.launcher.builder import MATERIALS
        return {n: [float(x) for x in t] for n, t in MATERIALS.items()}
    except Exception:  # noqa: BLE001
        return {}


def _preset_defaults() -> dict:
    """``builder.preset_defaults`` of every built-in structure that has one (read-only; {} on an import error)."""
    try:
        from flaap.launcher.builder import preset_defaults
    except Exception:  # noqa: BLE001
        return {}
    out = {}
    for s in ("goland", "goland_ctrl", "beam", "agard445", "plate", "demo_aircraft"):
        try:
            d = preset_defaults(s)
        except Exception:  # noqa: BLE001
            continue
        if d:
            out[s] = _jsonable(d)
    return out


# spec modules whose name is not the route they serve (nonlinear_spec -> model freeplay: nonlinearN elements)
_SPEC_ROUTE = {"nonlinear": "freeplay", "flutter_asym": "flutter"}


def _auto_surface_structures() -> tuple:
    """The builder's list of structures that get an aero planform generated from their nodes (no surfaceN)."""
    from flaap.launcher.builder import _AUTO_SURFACE_STRUCTURES
    return _AUTO_SURFACE_STRUCTURES


def _indexed_routes() -> dict:
    """Which routes (and modes) read a route-specific indexed key: {kind: {route: [modes]}}.

    specs has no per-route list; the route-specific row formats live in `flaap.launcher.<route>_spec` as
    `*_INDEXED` dicts (flutter_spec.FLUTTER_INDEXED -> variationN, whirl_spec.ROTOR_INDEXED -> rotorN, ...), so the
    defining module names the route. The modes are those of a `<kind>_*` key in the route's mode_keys (rotor_mirror_sense
    -> airframe), else all. Kinds not listed here (surface, control, station, body, twist, ...) are geometry rows that
    every route with aerodynamics reads."""
    # rows whose modes no `<kind>_*` key tells: `rotor_flap` ... are blade options of the pylon modes, the rotorN rows
    # are the rotors on the airframe; wing_modeN go with `support` (mode forward)
    rows = {("rotor", "whirl"): ["airframe"], ("wing_mode", "whirl"): list(S.ROUTES["whirl"].mode_keys["support"])
            if "whirl" in S.ROUTES else []}
    out = {}
    try:
        mods = {n.rsplit(".", 1)[1][:-5]: m for n, m in list(sys.modules.items())
                if n.startswith("flaap.launcher.") and n.endswith("_spec") and m is not None}
    except Exception:  # noqa: BLE001
        return out
    for rname, mod in mods.items():
        rname = _SPEC_ROUTE.get(rname, rname)
        spec = S.ROUTES.get(rname)
        if spec is None:
            continue
        for attr, d in vars(mod).items():
            if not attr.endswith("_INDEXED") or not isinstance(d, dict):
                continue
            for kind in d:
                if kind not in S.INDEXED_PATTERNS:
                    continue
                modes = list(spec.modes)
                for k, m in spec.mode_keys.items():
                    if k.startswith(kind + "_") and m:
                        modes = list(m)
                        break
                out.setdefault(kind, {})[rname] = rows.get((kind, rname), modes)
    # actuatorN is read by every ase mode: the `actuator_*` keys that restrict modes (actuator_limit: gla / response)
    # are options of those modes, not the only modes that read the rows (the heuristic above would hide the editor)
    # (elementN and element_stress likewise)
    for kind in ("actuator", "element"):
        if "ase" in out.get(kind, {}) and "ase" in S.ROUTES:
            out[kind]["ase"] = list(S.ROUTES["ase"].modes)
    if "trim" in S.ROUTES:           # applied_forceN, control_scheduleN, flight_caseN (trim_ext_spec names no route)
        from flaap.launcher.trim_ext_spec import ROW_MODES
        for kind, modes in ROW_MODES.items():
            out.setdefault(kind, {})["trim"] = list(modes)
    if "command" in out:             # the rows of the maneuver also drive the runs with applied loads / a store ejection
        out["command"].update({r: m for r, m in (("transient", ["force", "eject"]), ("ase", ["force"])) if r in S.ROUTES})
    # nonlinearN outside freeplay: the time responses that march with the elements
    try:
        from flaap.launcher.nonlinear_spec import RESPONSE_MODES
        for rname, modes in RESPONSE_MODES.items():
            out.setdefault("nonlinear", {})[rname] = list(modes)
    except ImportError:
        pass
    # aero_derivativeN: the jobs whose generalized forces come from box pressures (all their modes, or the listed ones)
    try:
        from flaap.launcher.measured_spec import MEASURED_USERS
        for rname, modes in MEASURED_USERS.items():
            if rname in S.ROUTES:
                out.setdefault("aero_derivative", {})[rname] = list(modes or S.ROUTES[rname].modes)
    except ImportError:
        pass
    return out


def _list_choices() -> dict:
    """List keys whose items come from a fixed set (the form shows tick boxes): export -> flaap.io.export.FORMATS;
    methods (flutter mode all) -> the flutter methods that mode compares (flutter_spec.ALL_METHODS)."""
    out = {}
    try:
        from flaap.io.export import FORMATS
        out["export"] = [*FORMATS, "all"]
    except Exception:  # noqa: BLE001
        pass
    try:
        from flaap.launcher.flutter_spec import ALL_METHODS
        out["methods"] = list(ALL_METHODS)
    except Exception:  # noqa: BLE001
        pass
    return out


def _field_lists(spec) -> list:
    """Indexed `field=value ...` rows a route reads (transient: loadN in every mode, storeN in the modes that read the
    store keys), with the field names and the format text of specs, for the Studio row editor."""
    try:
        from flaap.launcher import transient_spec as T
    except Exception:  # noqa: BLE001
        return []
    out = []
    groups = tuple(spec.key_groups)
    # the key of each group that goes with the rows: the modes that read it are the modes that read the rows
    for kind, keys, fields, marker in (("load", T.TRANSIENT_LOAD_KEYS, T.LOAD_FIELDS, "load_file"),
                                       ("store", T.TRANSIENT_STORE_KEYS, T.STORE_FIELDS, "store_mass")):
        if not any(g is keys for g in groups) or kind not in T.TRANSIENT_INDEXED:
            continue
        modes = list(spec.mode_keys.get(marker, spec.modes))
        out.append({"kind": kind, "format": T.TRANSIENT_INDEXED[kind][1], "fields": list(fields), "modes": modes,
                    "group": "Transient loads" if kind == "load" else "Stores",
                    "shapes": list(T.SHAPE_NAMES) if kind == "load" else None,
                    "dofs": list(T.DOFS) if kind == "load" else None})
    return out


def _plant_sensors() -> dict:
    """Sensor names each built-in plant offers to the ASE loop (the Sensors multi-pick)."""
    try:
        from flaap.launcher.ext_routes import GOLAND_SENSORS, SECTION_SENSORS
        return {"section": list(SECTION_SENSORS), "goland_flap": list(GOLAND_SENSORS)}
    except Exception:  # noqa: BLE001
        traceback.print_exc()
        return {}


def _plant_defaults() -> dict:
    """Effective defaults of the built-in plants (freeplay / ase), shown as placeholders: {plant: {route: {key: value}}}.
    They live in the route code (ext_routes.PLANT_DEFAULTS, typical_section.vasconcellos2016), not in the key specs."""
    out = {}
    try:
        import math
        from flaap.launcher.ext_routes import PLANT_DEFAULTS
        out = {p: {r: _jsonable(dict(d)) for r, d in rd.items()} for p, rd in PLANT_DEFAULTS.items()}
        from flaap.models.typical_section import vasconcellos2016
        s = vasconcellos2016()
        sec = {f"section_{k}": float(getattr(s, k)) for k in ("b", "a", "c", "x_alpha", "x_beta", "r_alpha2", "r_beta2", "span")}
        sec.update({"section_f_h": s.omega_h / (2 * math.pi), "section_f_alpha": s.omega_alpha / (2 * math.pi),
                    "section_f_beta": s.omega_beta / (2 * math.pi), "section_mass": s.m_W * s.span,
                    "section_total_mass": s.m_T * s.span, "section_zeta": [float(z) for z in s.zeta]})
        for r in out.get("section", {}).values():
            r.update({k: round(v, 6) if isinstance(v, float) else v for k, v in sec.items()}, density=float(s.rho))
        for r in out.get("goland_flap", {}).values():
            r["density"] = 1.225                       # models.goland_flap
    except Exception:  # noqa: BLE001
        traceback.print_exc()
    return out


_PRESETS = None


def presets_payload() -> dict:
    """Preset planforms of the built-in structures (needs numpy; computed once)."""
    global _PRESETS
    if _PRESETS is not None:
        return _PRESETS

    def surf(s):
        return {"name": s.name, "rle": [float(x) for x in s.root_le], "rc": float(s.root_chord),
                "tle": [float(x) for x in s.tip_le], "tc": float(s.tip_chord), "nchord": int(s.nchord),
                "nspan": int(s.nspan),
                "controls": [{"name": c.name, "hinge": float(c.hinge), "eta0": float(c.eta[0]),
                              "eta1": float(c.eta[1])} for c in s.control_surfaces]}
    out = {}
    try:
        from flaap.models.goland import goland_surface
        out["goland"] = [surf(goland_surface(6, 12))]
        g = surf(goland_surface(6, 12))
        g["controls"] = [{"name": "aileron", "hinge": 0.8, "eta0": 0.6, "eta1": 1.0}]
        out["goland_ctrl"] = [g]
    except Exception:  # noqa: BLE001
        traceback.print_exc()
    try:
        from flaap.models.agard445 import agard445_surface
        out["agard445"] = [surf(agard445_surface(8, 10))]
    except Exception:  # noqa: BLE001
        traceback.print_exc()
    try:
        from flaap.models.demo_aircraft import demo_surfaces
        out["demo_aircraft"] = [surf(s) for s in demo_surfaces()]
    except Exception:  # noqa: BLE001
        traceback.print_exc()
    _PRESETS = {"presets": out}
    return _PRESETS


# ----------------------------------------------------------------- config helpers
def _rel(p: Path) -> str:
    return p.resolve().relative_to(ROOT).as_posix()


def _inside(p: Path, base: Path) -> bool:
    try:
        p = p.resolve()
        base = base.resolve()
        return os.path.commonpath([str(p), str(base)]) == str(base)
    except (ValueError, OSError):
        return False


def _raw_values(p: Path) -> dict:
    """``key value`` lines of a config file as raw strings (``%`` lines and ``#`` comments dropped)."""
    vals: dict[str, str] = {}
    try:
        text = p.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return vals
    for line in text.lstrip("﻿").splitlines():
        s = line.split("#", 1)[0].strip()
        if not s or s.startswith("%"):
            continue
        if "=" in s.split(None, 1)[0] or re.match(r"^[A-Za-z_]\w*\s*=", s):
            k, _, v = s.partition("=")
        else:
            parts = s.split(None, 1)
            if len(parts) != 2:
                continue
            k, v = parts
        vals.setdefault(k.strip().lower(), v.strip())
    return vals


def _natural_key(s: str):
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", s)]


def _shipped_times() -> dict:
    """Measured run time [s] of each shipped config (configs/-relative path), read from the last
    tools/run_all_configs.py summary in output/ (read only; empty when it was never run)."""
    out, f = {}, OUTPUT / "run_all_summary.txt"
    try:
        lines = f.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return out
    cols = None
    for ln in lines:
        t = ln.split()
        if cols is None:
            if t[:3] == ["config", "status", "elapsed_s"]:
                cols = t
            continue
        if not t or t[0] == "end":
            break
        try:
            if t[1] == "ok":
                out[t[0].replace("\\", "/")] = float(t[2])
        except (IndexError, ValueError):
            pass
    return out


def list_configs() -> list[dict]:
    items = []
    times = _shipped_times()
    for base, group, pat in ((CONFIGS, "configs", "*.txt"), (RUNS, "studio_runs", "config_*.txt")):
        if not base.is_dir():
            continue
        for p in sorted(base.rglob(pat), key=lambda q: _natural_key(q.relative_to(base).as_posix())):
            if p.is_file():
                v = _raw_values(p)
                items.append({"path": _rel(p), "group": group, "name": p.name,
                              "folder": p.parent.relative_to(base).as_posix(),
                              "mtime": p.stat().st_mtime, "title": v.get("title"),
                              "model": v.get("model"), "mode": v.get("mode"),
                              "gust_shape": v.get("gust_shape"), "gust_ncycles": v.get("gust_ncycles"),
                              "ref_s": times.get(p.relative_to(base).as_posix()) if group == "configs" else None,
                              "structure": v.get("structure"),
                              "structure_file": Path(v["structure_file"]).name if v.get("structure_file") else None})
    return items


# model / mesh files shipped with FLAAP (read in place, never copied or written): the Model file field offers them
_DATA_EXT = {".f06", ".bdf", ".dat", ".nas", ".frd", ".inp", ".stl", ".step", ".stp", ".iges", ".igs", ".msh", ".geo",
             ".rad", ".vtk", ".unv", ".uff", ".pch", ".punch", ".op2", ".fre", ".out", ".rst", ".cdb", ".txt"}


def _is_section_file(p: Path) -> bool:
    """A wing-section coordinate file (x z pairs, as tsd_sections reads) or a flow-field file (a ``mach`` line, as
    tsd_mean_file reads), not a structure model: the first data lines hold exactly two numbers each. Only .dat / .txt are sniffed (2 kB)."""
    if p.suffix.lower() not in (".dat", ".txt"):
        return False
    try:
        head = p.read_bytes()[:2048].decode("latin-1").splitlines()[:12]
    except OSError:
        return False
    rows = []
    if any(line.lower().split()[:1] == ["mach"] for line in head):      # a flow-field file (tsd_mean_file)
        return True
    for line in head:
        toks = line.replace(",", " ").split()
        try:
            rows.append(len([float(t) for t in toks]) if toks else None)
        except ValueError:
            continue
    rows = [n for n in rows if n]
    return len(rows) >= 5 and all(n == 2 for n in rows)


def list_data_files() -> list[dict]:
    items = []
    for base, pat in ((CONFIGS, "*"), (ROOT / "examples", "*"), (ROOT / "legacy_fortran", "*.f06")):
        if not base.is_dir():
            continue
        found = base.rglob(pat) if base.name != "legacy_fortran" else base.glob(pat)
        for p in sorted(found, key=lambda q: _natural_key(_rel(q))):
            sfx = p.suffix.lower()
            if not p.is_file() or sfx not in _DATA_EXT or p.name.startswith("config_"):
                continue
            if sfx == ".txt" and base == CONFIGS:
                continue                                  # tables next to configs (gust / GAF), not structures
            items.append({"path": p.resolve().as_posix(), "rel": _rel(p), "name": p.name, "ext": sfx,
                          "bytes": p.stat().st_size, "kind": "section" if _is_section_file(p) else "model"})
    return items


def list_gaf_tables() -> list[dict]:
    """Q67: GAF tables written by earlier runs (gaf_save) in output/<run>/ and the shipped ones next to configs,
    for the "Stored GAF table file" picker (read in place, never copied or written)."""
    items = []
    found = list(OUTPUT.glob("*/gaf_tables*.txt")) + list(OUTPUT.glob("*/gaf_tables*.npz")) if OUTPUT.is_dir() else []
    found += list(CONFIGS.rglob("*gaf_tables*.txt")) if CONFIGS.is_dir() else []
    for p in sorted(found, key=lambda q: -q.stat().st_mtime):
        if p.is_file() and not p.name.endswith("_pressures.npz"):        # the pressures that belong to a text table
            items.append({"path": p.resolve().as_posix(), "rel": _rel(p), "name": p.name, "ext": p.suffix.lower(),
                          "bytes": p.stat().st_size, "mtime": p.stat().st_mtime,
                          "group": "configs" if CONFIGS in p.parents else "output"})
    return items


# keys a preset never carries over from its shipped config (job / file / output identity)
_PRESET_SKIP = {"model", "mode", "title", "output_dir", "structure", "plots", "verbose", "animation", "export",
                # an example that keeps a few modes only, or switches a search off, does so for its own point
                "modes_select", "modes_omit", "gust_refine",
                *STUDY.STUDY_KEYS}
# built-in variants without a shipped config of their own -> the built-in whose shipped configs they share
_PRESET_SAME_WING = {"goland_ctrl": "goland"}


# keys that go with a built-in structure more than with the job: the mirror image of a half wing, and the reduced
# frequency range / lag terms that its frequencies call for
_PRESET_OF_THE_WING = ("symmetry", "kmax", "nlag")


def _preset_of_the_wing(structure: str, model: str, mode: str) -> dict:
    """For a job without a shipped config of this built-in structure: the keys of ``_PRESET_OF_THE_WING`` that the
    job reads, each only when every shipped config of the structure that states it agrees."""
    spec = S.ROUTES.get(model)
    if spec is None:
        return {"source": None, "values": {}}
    allowed = set(spec.keys_for_mode(mode))
    wing = _PRESET_SAME_WING.get(structure, structure)
    found = {k: {} for k in _PRESET_OF_THE_WING if k in allowed}
    for p in sorted(CONFIGS.rglob("*.txt"), key=lambda q: _natural_key(q.relative_to(CONFIGS).as_posix())):
        v = _raw_values(p)
        if v.get("structure", "").lower() == wing:
            for k, seen in found.items():
                if v.get(k):
                    seen.setdefault(v[k].lower(), p)
    agreed = {k: next(iter(seen.items())) for k, seen in found.items() if len(seen) == 1}
    if not agreed:
        return {"source": None, "values": {}}
    source = next(iter(agreed.values()))[1]
    return {"source": _rel(source), "rank": 2, "values": {k: value for k, (value, _) in agreed.items()}}


def preset_conditions(structure: str, model: str, mode: str) -> dict:
    """Flight conditions (and the other analysis keys) of the shipped config that uses this built-in
    structure for this job: same structure + model + mode, else same structure + model (then only
    the keys this mode reads, no indexed keys).  Read from configs/ at call time, so the numbers live only in the shipped configs."""
    structure, model, mode = (structure or "").lower(), (model or "").lower(), (mode or "").lower()
    if not structure or not CONFIGS.is_dir():
        return {"source": None, "values": {}}
    cands = []
    for p in sorted(CONFIGS.rglob("*.txt"), key=lambda q: _natural_key(q.relative_to(CONFIGS).as_posix())):
        v = _raw_values(p)
        if v.get("structure", "").lower() != structure:
            continue
        m, md = v.get("model", "").lower(), v.get("mode", "").lower()
        if not md and m in S.ROUTES:
            md = next(iter(S.ROUTES[m].modes), "")
        if m != model:
            continue                                      # another analysis: its numbers do not apply
        cands.append((0 if md == mode else 1, p, v))
    if not cands and structure in _PRESET_SAME_WING:
        # U98: a built-in variant with no shipped config of its own (Goland wing with aileron) opens with the
        # symmetry and conditions of the same wing's example; its own surface and controls stay (no indexed keys)
        r = preset_conditions(_PRESET_SAME_WING[structure], model, mode)
        r["values"] = {k: x for k, x in r["values"].items() if not re.match(r"^(surface|control|station)\d+$", k)}
        return r
    if not cands:
        return _preset_of_the_wing(structure, model, mode)
    rank, p, v = min(cands, key=lambda c: c[0])
    spec = S.ROUTES.get(model)
    allowed = set(spec.keys_for_mode(mode)) if spec is not None else set()
    path_keys = {k.lower() for k in PATH_KEYS}
    out = {}
    for k, val in v.items():
        if k in _PRESET_SKIP or k in path_keys:
            continue
        indexed = any(re.match(pat, k) for pat in (r"^surface\d+$", r"^control\d+$", r"^station\d+$"))
        if rank > 0 and (indexed or k not in allowed):
            continue                                      # another job's file: only keys this job reads
        out[k] = val
    return {"source": _rel(p), "rank": rank, "values": out}


def run_exists(name: str) -> dict:
    name = _run_name(name)
    rd = RUNS / name
    out = {"name": name, "exists": rd.is_dir() and any(rd.glob("config_*.txt")) or (OUTPUT / f"studio_{name}").is_dir()}
    # what the existing run holds (task, title, time), so Studio can name it before it is replaced
    cfg = rd / f"config_{name}.txt"
    if out["exists"] and cfg.is_file():
        v = _raw_values(cfg)
        out.update(model=v.get("model"), mode=v.get("mode"), title=v.get("title"), path=_rel(cfg), study=STUDY.is_study(v))
    times = [p.stat().st_mtime for p in (cfg, OUTPUT / f"studio_{name}" / "results.txt") if p.is_file()]
    if times:
        out["mtime"] = max(times)
    out["has_output"] = (OUTPUT / f"studio_{name}").is_dir()
    return out


def save_case(text: str, name: str, source: str | None, replace: bool = False) -> dict:
    """Save the case without running it as studio_runs/<name>/config_<name>.txt (never under configs/).
    A name that holds a run's results is refused (its config must stay the one the results came from); a saved
    case of that name is replaced only with ``replace``."""
    name = _run_name(name)
    if not name:
        raise ValueError("give the case a name")
    if (OUTPUT / f"studio_{name}").is_dir():
        raise ValueError(f"'{name}' holds the results of a run; save under another name")
    rd = RUNS / name
    cfg = rd / f"config_{name}.txt"
    if cfg.is_file() and not replace:
        return dict(run_exists(name), saved=False)
    src = safe_config_path(source)
    if src is not None:
        text = absolutize_paths(text, src.parent)
    rd.mkdir(parents=True, exist_ok=True)
    cfg.write_text(text if text.endswith("\n") else text + "\n", encoding="utf-8")
    return {"saved": True, "name": name, "path": _rel(cfg)}


def safe_config_path(rel: str | None) -> Path | None:
    if not rel:
        return None
    p = (ROOT / rel)
    if p.suffix.lower() != ".txt":
        return None
    if _inside(p, CONFIGS) or _inside(p, RUNS):
        return p.resolve()
    return None


# Path keys whose value names a file or folder the run WRITES. A Studio run must never write next to the
# config it was opened from (configs/**): such a value is not rebased onto that folder; a relative or configs/
# path keeps only its file name, so it lands in the run's own folder studio_runs/<name>/.
OUTPUT_PATH_KEYS = {"gaf_save", "mesh_save", "aero_cache"}
# values that are switches, not paths (flaap.launcher.resolved._NOT_A_PATH): "gaf_save auto" = <output_dir>/...
NOT_A_PATH = {"", "none", "auto", "default", "false", "true", "off", "no", "0"}


def _study_paths(line: str, key: str, value: str, base_dir: Path, tail: str) -> str:
    """The values line of a study that varies a path key: relative names of existing files become absolute."""
    toks = STUDY.path_values(value)
    new = [(base_dir / t).resolve().as_posix() if not Path(t).is_absolute() and (base_dir / t).is_file() else t
           for t in toks]
    return line if new == toks else f"{key:<16s}{STUDY.join_values(new)}{tail}"


def absolutize_paths(text: str, base_dir: Path) -> str:
    """Rewrite relative path-key values (except output_dir) to absolute paths so a
    config loaded from configs/** still finds its files when saved elsewhere.
    Switch values (auto, none, ...) stay as they are; output paths (OUTPUT_PATH_KEYS) are never pointed into
    configs/ (see above)."""
    from flaap.aero.sections import is_analytic_name

    given = _text_values(text)
    path_study = {"study_values" + n for n in ("", "2") if given.get("study_key" + n, "").lower() in PATH_KEYS}
    out = []
    for line in text.splitlines():
        s = line.strip()
        if s and not s.startswith("%"):
            body, _, comment = line.partition("#")
            parts = body.split(None, 1)
            key = parts[0].lower() if parts else ""
            if len(parts) == 2 and re.fullmatch(r"thickness_section\d*", key):
                # a list of names and numbers in which a section file may stand ("wing, foil.dat, tip, tip.dat")
                toks = re.split(r"(\s*,\s*|\s+)", parts[1].strip())
                for i in range(0, len(toks), 2):
                    if re.search(r"\.\w", toks[i]) and not re.fullmatch(r"[-+\d.eE]+", toks[i]) and (base_dir / toks[i]).is_file():
                        toks[i] = (base_dir / toks[i]).resolve().as_posix()
                line = f"{parts[0]:<16s} {''.join(toks)}" + (f"   #{comment}" if comment else "")
            elif len(parts) == 2 and key in path_study:
                line = _study_paths(line, parts[0], parts[1].strip(), base_dir, f"   #{comment}" if comment else "")
            elif len(parts) == 2 and key in PATH_KEYS and key != "output_dir":
                val = parts[1].strip()
                bare = val.strip('"')
                tail = f"   #{comment}" if comment else ""
                if bare.lower() in NOT_A_PATH:
                    pass
                elif key in ("tsd_thickness", "tsd_camber") and is_analytic_name(bare):
                    pass  # named profiles are not files when a Studio run relocates the config
                elif key == "tsd_sections":
                    # pairs "span fraction, section": only the tokens that name an existing relative file are rewritten
                    # (span fractions, NACA names and absolute paths stay; the separators are kept as written)
                    toks = re.split(r"(\s*,\s*|\s+)", val)
                    for i in range(0, len(toks), 2):
                        t = toks[i].strip('"')
                        if not t or is_analytic_name(t) or Path(t).is_absolute():
                            continue
                        try:
                            float(t)
                            continue
                        except ValueError:
                            pass
                        if (base_dir / t).is_file():
                            toks[i] = (base_dir / t).resolve().as_posix()
                    line = f"{parts[0]:<16s}{''.join(toks)}{tail}"
                elif key in OUTPUT_PATH_KEYS:
                    p = Path(bare)
                    if not p.is_absolute() or _inside(p, CONFIGS):
                        line = f"{parts[0]:<16s}{p.name}{tail}"
                elif val and "," not in val and not Path(val).is_absolute():
                    newp = (base_dir / val).resolve()
                    line = f"{parts[0]:<16s}{newp.as_posix()}{tail}"
        out.append(line)
    return "\n".join(out) + "\n"


def _no_output_paths(vals: dict) -> dict:
    """Resolved values for a preview / check build: nothing that would write a file (gmsh mesh_save ...)."""
    return {k: (None if k in OUTPUT_PATH_KEYS else v) for k, v in vals.items() if not k.startswith("_")}


def _text_values(text: str) -> dict:
    """``key -> value text`` of a config text as the parser reads it (values as written)."""
    return dict(parse_text(text, RUNS / "config_studio_check.txt").raw_values)


def study_settings(text: str, source: str | None) -> dict:
    """What a parameter study of this case can vary (the list of the Run step).  The study keys themselves do not
    matter, so a study that is still being typed has the same list."""
    src = safe_config_path(source)
    pc = parse_text(text, (src.parent if src else RUNS) / "config_studio_check.txt")
    pc = STUDY.without_study(pc)
    try:
        vals, _ = S.resolve(pc)
    except Exception as exc:  # noqa: BLE001  (malformed text: the check of the case reports it)
        return {"settings": [], "error": f"{type(exc).__name__}: {exc}"}
    return {"settings": STUDY.candidates(pc, vals), "max_runs": STUDY.MAX_RUNS}


def validate_text(text: str, source: str | None) -> dict:
    src = safe_config_path(source)
    fake = (src.parent if src else RUNS) / "config_studio_check.txt"
    pc = parse_text(text, fake)
    try:
        vals, rep = S.resolve(pc)
    except Exception as exc:  # resolver crash on malformed input -> report it as a diagnostic
        line = None
        for i, ln in enumerate(text.splitlines(), 1):
            toks = ln.split("%")[0].split("#")[0].split()
            if len(toks) > 1 and (toks[1] in ("=", ":") or toks[0].endswith((":", "="))):
                line = i
                break
        diag = {"code": "STUDIO-PARSE", "severity": "error",
                "message": f"could not resolve config ({type(exc).__name__}: {exc})",
                "hint": "FLAAP configs use whitespace-separated 'key value' lines (no '=' or ':')."}
        if line:
            diag["location"] = {"path": fake.name, "line": line, "column": 1}
        return {"summary": {"errors": 1, "warnings": 0, "notices": 0}, "diagnostics": [diag],
                "resolved": {}, "defaulted": [], "ok": False}
    d = rep.to_dict()
    for diag in d["diagnostics"]:
        if "location" in diag:
            diag["location"]["path"] = Path(diag["location"]["path"]).name
    defaults = sorted(k for k in vals if k not in pc.values and not k.startswith("_"))
    d["resolved"] = {k: _jsonable(vals[k]) for k in sorted(vals) if k != "output_dir" and not k.startswith("_")}
    if "_deck_flutter" in vals:                      # flight points read from the deck: the form shows them as such
        d["deck_flutter"] = vals["_deck_flutter"]
    # ZAERO ASE / GLOADS card (aero_deck_ase / aero_deck_gloads): the keys it gave (flight point, control system,
    # turbulence) as config text, so the form, the loop editor and the Run summary show the deck's values
    for k in ("aero_deck_ase", "aero_deck_gloads"):
        if "_" + k in vals:
            d["deck_" + k[10:]] = _jsonable(vals["_" + k])
    if "_study" in vals:
        st = vals["_study"]
        d["study"] = {"n_runs": st["n_runs"], "n_left_out": len(st["refused"]), "settings": [
            dict(s.record(), values=[s.show(x) for x in s.values]) for s in st["settings"]]}
    d["defaulted"] = defaults
    d["ok"] = not rep.has_errors()
    # choices that depend on the case (the form offers them as a select)
    d["choices"] = {}
    if str(vals.get("model", "")).lower() == "ase":
        try:
            from flaap.launcher.ase_spec import response_signal_choices
            d["choices"]["response_signal"] = [[n, t] for n, t in response_signal_choices(vals)]
        except Exception:  # noqa: BLE001  (a malformed row: its own diagnostic reports it)
            pass
    return d


# ----------------------------------------------------------------- preview (real DLM boxes / spline check)
_PREVIEW_CACHE: dict = {}
_PREVIEW_LOCK = threading.Lock()
_PREVIEW_RUNNING: dict = {}        # builds under way: the same request again waits for the one that runs


def _spacing_list(sp, n):
    """Explicit box-edge fractions (n+1 values) of a Surface spacing, or None for named/uniform spacing."""
    import numpy as np
    if sp is None or isinstance(sp, str):
        return None
    a = np.asarray(sp, float).ravel()
    return [round(float(x), 6) for x in a] if a.size == int(n) + 1 else None


def _round(a, nd=5):
    import numpy as np
    return np.round(np.asarray(a, float), nd).tolist()


def _modes_in_file(vals: dict, base: Path, n_used):
    """Modes available in an imported modal file (nastran / ansys / calculix / ...). None for models solved here."""
    from flaap.launcher.builder import FILE_MODE_STRUCTURES, build_structure, nastran_fe_deck
    if str(vals.get("structure", "")).lower() not in FILE_MODE_STRUCTURES:
        return None
    if nastran_fe_deck(vals, base):                      # a bulk deck holds no modes: FLAAP solves them (a second
        return None                                      # eigen solution of a large deck would double the preview time)
    if vals.get("nmodes") in (None, ""):
        return n_used                                     # nothing truncated: every mode was read
    try:
        mm = build_structure(dict(vals, nmodes=None), base, log=lambda *_a, **_k: None)[0]
        return int(mm.M.shape[0])
    except Exception:  # noqa: BLE001
        return None


def _rigid_skipped(vals: dict, base: Path, n_avail):
    """Nastran f06: rigid-body modes the reader dropped (rigid_modes false). None when not applicable."""
    if str(vals.get("structure", "")).lower() != "nastran" or vals.get("rigid_modes") or n_avail is None:
        return None
    from flaap.launcher.builder import build_structure
    try:
        mm = build_structure(dict(vals, nmodes=None, rigid_modes=True), base, log=lambda *_a, **_k: None)[0]
        return max(int(mm.M.shape[0]) - int(n_avail), 0)
    except Exception:  # noqa: BLE001
        return None


_MODE_CAP = 60              # modes sent to the preview (names, frequencies, shapes)
_MODE_VALUES = 1_500_000    # payload budget for one per-mode array set (nodes or boxes x modes)


def _n_modes_budget(n_modes: int, n_points: int) -> int:
    """All modes up to _MODE_CAP, fewer only when the shape payload would get too large."""
    return int(max(1, min(n_modes, _MODE_CAP, _MODE_VALUES // max(int(n_points), 1))))


def _surface_geometry(sf, symmetry) -> dict:
    """Planform numbers of one lifting surface as flaap reports them (flaap.geometry.surface_report, the same as
    summary.geometry of a run) and, when it has a jig shape, its streamwise twist along the span and the mean
    line ordinates at root and tip (z/c, from the slopes flaap uses) for the 3-D view."""
    import numpy as np
    out: dict = {}
    try:
        from flaap.geometry import surface_report
        rep = surface_report(sf, mirrored=str(symmetry) in ("symmetric", "antisymmetric"))
        out["report"] = {k: (_jsonable(v) if not isinstance(v, float) else (v if math.isfinite(v) else None))
                         for k, v in rep.items() if k != "name"}
    except Exception:  # noqa: BLE001 - a planform the report cannot read: no numbers, the view still draws
        return out
    if not getattr(sf, "has_jig", False):
        return out
    try:
        tab = sf._twist_table()
        eta = np.unique(np.concatenate([np.linspace(0.0, 1.0, 11), tab[:, 0] if tab is not None else []]))
        xi = np.linspace(0.0, 1.0, 41)
        jig = {"incidence": float(sf.incidence), "eta": _round(eta, 6), "twist_deg": _round(sf.twist_deg(eta), 6),
               "twist_axis": str(sf.twist_axis), "xi": _round(xi, 4)}
        for tag, e in (("z_root", 0.0), ("z_tip", 1.0)):
            sl = np.asarray(sf.camber_slope(xi, np.full_like(xi, e)), float)
            z = np.concatenate([[0.0], np.cumsum(0.5 * (sl[1:] + sl[:-1]) * np.diff(xi))])
            jig[tag] = _round(z, 6)
        out["jig"] = jig
    except Exception:  # noqa: BLE001
        pass
    return out


def _node_spacing(Q) -> float:
    """Median distance from a node to its nearest other node (coordinates Q, n x d; up to 300 sampled)."""
    import numpy as np
    Q = np.asarray(Q, float)
    if Q.shape[0] < 2:
        return float("nan")
    pick = Q[:: max(1, Q.shape[0] // 300)]
    r = np.sqrt(((pick[:, None, :] - Q[None, :, :]) ** 2).sum(-1))
    r[r < 1e-9] = np.inf
    m = r.min(axis=1)
    m = m[np.isfinite(m)]
    return float(np.median(m)) if m.size else float("nan")


def _heated_bodies(vals: dict, base) -> dict | None:
    """Panels of the bodyN rows of a heating job, for the picture only (the run traces streamlines on a finer body)."""
    import numpy as np
    from flaap.aero.zona6 import merge_bodies
    from flaap.launcher.builder import body_panels
    keys = sorted((k for k in vals if re.fullmatch(r"body\d+", k)), key=lambda k: int(k[4:]))
    if not keys:
        return None
    half = str(vals.get("symmetry", "symmetric")).lower() != "none"
    bodies = []
    for i, k in enumerate(keys):
        p = vals[k] if isinstance(vals[k], list) else [vals[k]]
        centre = half and len(p) > 4 and abs(float(p[2])) <= 1e-9 * float(p[4])
        bodies.append(body_panels(vals, k, 24, 8 if centre else 16, centre, i, base)[0])
    bp = merge_bodies(bodies)
    return {"names": list(bp.names), "corners": _round(bp.corners, 5), "body_id": np.asarray(bp.body_id).tolist(),
            "symmetry": "symmetric" if half else "none", "n": int(bp.n)}


def _body_only_aero(bodies: dict, vals: dict) -> dict:
    """The panel-model answer of a case with bodies and no lifting surface."""
    none = {"min": 0.0, "max": 0.0, "mean": 0.0}
    return {"n": 0, "symmetry": bodies["symmetry"], "area": 0.0, "corners": [], "surface_id": [], "chord_index": [],
            "surface_names": [], "control": {}, "surfaces": [], "chord": none, "width": none, "aspect": none,
            "bref": 1.0, "mach": float(vals.get("mach", 0.0) or 0.0), "aero_method": "heating", "box_chord": [],
            "box_width": [], "dihedral_deg": [], "colloc": [], "bodies": bodies}


# The FE modes of a Nastran bulk deck (flaap.io.nastran_fe.fe_modal_model) for the previews: a large deck takes
# minutes to solve and each step of the editor (flight conditions, panels, spline) gives a new preview text with the
# same structure. Kept per deck path, solver arguments and the size / time stamps of the files in the deck's folder
# (INCLUDE files); every use gets its own copy (the builder changes damping, labels, ...). Runs are not affected.
_FE_MEMO: dict = {}
_FE_MEMO_LOCK = threading.Lock()


def _fe_memo_key(path, args, kwargs):
    folder = Path(str(path)).resolve().parent
    try:
        stamp = tuple(sorted((f.name, f.stat().st_size, f.stat().st_mtime_ns) for f in folder.iterdir() if f.is_file()))
    except OSError:
        return None
    return (str(Path(str(path)).resolve()), repr(args), repr(sorted(kwargs.items())), stamp)


def _memo_fe_mass(vals: dict, base) -> dict:
    """Mass of the deck's assembled mass matrix (``mass_solver`` / ``mass_gpwg`` / ``wtmass`` / ``mass_assembled``,
    as the Units card reads them) from the FE kept in ``_FE_MEMO`` for this deck, or {}: a preview that stopped
    after the FE solve (e.g. at the rigid-body motions of its SPC set) still has the deck's mass, which does not
    depend on the SPC set."""
    import numpy as np
    try:
        from flaap.launcher.builder import _path
        path = str(_path(vals, "structure_file", Path(base)).resolve())
        with _FE_MEMO_LOCK:
            hits = [h for k, h in _FE_MEMO.items() if k and k[0] == path]
        if not hits:
            return {}
        fe = hits[-1][0][1]
        ms = fe.mass_summary()
        wt = float(fe.info.get("wtmass", 1.0)) or 1.0
        m = float(ms["mass"])
        if not (np.isfinite(m) and m > 0):
            return {}
        return {"mass_solver": m, "mass_gpwg": m / wt, "wtmass": wt, "mass_assembled": True}
    except Exception:  # noqa: BLE001 - a unit hint never breaks the preview
        return {}


def _memo_fe_modal_model(orig):
    import copy

    def fe_modal_model(path, *args, log=None, **kwargs):
        key = _fe_memo_key(path, args, kwargs)
        with _FE_MEMO_LOCK:
            hit = _FE_MEMO.get(key) if key is not None else None
        if hit is None:
            lines: list = []
            res = orig(path, *args, log=lambda *a, **_k: lines.append(a), **kwargs)
            hit = (res, lines)
            if key is not None:
                with _FE_MEMO_LOCK:
                    while len(_FE_MEMO) >= 2:
                        _FE_MEMO.pop(next(iter(_FE_MEMO)))
                    _FE_MEMO[key] = hit
        res, lines = hit
        if log is not None:
            for a in lines:
                log(*a)
        return copy.deepcopy(res)
    fe_modal_model.__wrapped__ = orig
    return fe_modal_model


def _install_fe_memo() -> None:
    import flaap.io.nastran_fe as nfe
    if not hasattr(nfe.fe_modal_model, "__wrapped__"):
        nfe.fe_modal_model = _memo_fe_modal_model(nfe.fe_modal_model)


def _preview_build(vals: dict, base: Path, structure_only: bool = False) -> dict:
    """Run the same builder as a real run (structure, aero mesh, spline) and summarise it for the 3D tabs.
    ``structure_only``: the structure and its modes only (no aero mesh, no spline)."""
    import numpy as np
    from flaap.errors import InputError
    from flaap.launcher.builder import build_case, _spline_subset, modal_draws_aero, surface_attachments
    _install_fe_memo()
    notes: list[str] = []

    def _keep(*a, **_k):                                 # reader warnings (e.g. GRIDs taken from another file)
        s = " ".join(str(x) for x in a).strip()
        if "WARNING" in s or "taken from the run's own deck" in s:
            notes.append(s.replace("nastran: ", "").replace("WARNING ", ""))
    model = str(vals.get("model", "")).lower()
    mode = str(vals.get("mode", "")).lower()
    # Rigid aerodynamics (static VLM, steady/prescribed UVLM, steady TSD): the panels come from surfaceN or
    # the structure planform, no spline and no elastic modes -- the same build as the real run.
    rigid = model == "aero" or (model == "uvlm" and mode != "flutter") or (model == "tsd" and mode in ("", "steady"))
    heating = model == "aero" and mode == "heating"
    heated = _heated_bodies(vals, base) if heating else None
    no_wing = not vals.get("structure") and not any(re.match(r"^surface\d+$", k) for k in vals)
    if heated and no_wing:                               # a body on its own: nothing else to build
        return {"ok": True, "notes": notes, "rigid_aero": True, "structure": None, "spline": None,
                "aero": _body_only_aero(heated, vals)}
    if heating:                                          # as the route: flat boxes, the bodies from their rows
        vals = {k: x for k, x in vals.items() if not re.match(r"^(body(_sections)?|thickness_section)\d*$", k)}
        vals["aero_method"] = "dlm"
    if model == "aero" and no_wing:
        # static VLM has no default structure (specs): nothing to build until a planform is drawn or chosen
        raise ValueError("no planform yet: draw a surface on the Aero geometry step, or choose a structure "
                         "to take its planform from")
    need_aero = (model != "modal" or modal_draws_aero(vals)) and not structure_only
    vals = dict(vals)
    try:
        mach_now = float(vals.get("mach", 0.0) or 0.0)
    except (TypeError, ValueError):
        mach_now = 0.0
    chosen_method = str(vals.get("aero_method", "")).lower()     # what the page and its checks name (not the stand-in below)
    if str(vals.get("aero_method", "")).lower() == "sonic" and mach_now != 1.0:
        vals["aero_method"] = "dlm"                           # as below: the same boxes, other control points
        notes.append("Sonic panels need Mach 1 exactly (set it on Flight conditions); until then the preview shows "
                     "the box mesh without their control points")
    if str(vals.get("aero_method", "")).lower() == "zona7" and mach_now <= 1.0:
        # The Mach number is typed on Flight conditions, after Aero panels. The ZONA7 boxes are the DLM box mesh
        # (only the control points depend on the Mach number), so show that mesh instead of failing the preview.
        vals["aero_method"] = "dlm"
        notes.append("ZONA7 needs a Mach number above 1 (set it on Flight conditions); until then the preview shows "
                     "the box mesh without the ZONA7 control points")
    stand_in = str(vals.get("aero_method", "")).lower() != chosen_method
    case = build_case(vals, base, need_aero=need_aero, with_controls=False, need_modes=not rigid, log=_keep)
    out: dict = {"ok": True, "notes": notes, "rigid_aero": rigid}
    modal = case.modal
    nodes = np.asarray(getattr(modal, "nodes", np.zeros((0, 3))), float)
    vis = dict(case.struct_vis or {})
    st: dict = {"n_nodes": int(nodes.shape[0]), "names": list(case.names)[:_MODE_CAP]}
    if nodes.shape[0]:
        has_el = any(len(vis.get(k, ())) for k in ("quads", "tris", "edges"))
        lim = 40000 if has_el else 4000                  # elements need all their nodes: no subsampling then
        sel = np.arange(nodes.shape[0]) if nodes.shape[0] <= lim else np.linspace(0, nodes.shape[0] - 1, lim).astype(int)
        remap = {int(o): i for i, o in enumerate(sel)}
        st["nodes"] = _round(nodes[sel], 5)
        nid = getattr(modal, "node_ids", None)
        if nid is not None and len(nid) == nodes.shape[0]:      # original grid ids (the id a rotorN / loadN `node=` means)
            st["node_ids"] = [int(x) for x in np.asarray(nid)[sel]]
        st["extent"] = float(np.ptp(nodes, axis=0).max())
        st["bbox"] = _round(np.ptp(nodes, axis=0), 6)           # in m, after length_scale (Units card)
        st["length_scale"] = float(vals.get("length_scale", 1.0))
        st["mass_scale"] = float(vals.get("mass_scale", 1.0))
        from flaap.launcher.builder import structure_mass
        mi = structure_mass(vals, base)
        if mi.get("solver") is not None:                         # GPWG total mass, solver mass units
            st["mass_solver"] = float(mi["solver"])
            st["mass_gpwg"] = float(mi["gpwg_mass"])
            st["wtmass"] = float(mi["wtmass"])
        else:                                                    # a bulk deck: the mass matrix FLAAP assembled
            from flaap.launcher.builder import _fe_mass
            fm, fe = _fe_mass(case), case.extra.get("nastran_fe")
            if fm is not None:
                wt = float(fe.info.get("wtmass", 1.0)) or 1.0
                st.update(mass_solver=float(fm["mass"]), mass_gpwg=float(fm["mass"]) / wt, wtmass=wt, mass_assembled=True)
        from flaap.launcher.builder import structure_density
        dn = structure_density(vals, base)               # densest MAT1 / MAT2 / MAT8: tells tonne from kg (Units card)
        if dn:
            st["material"] = {k: (float(x) if isinstance(x, (int, float)) else x) for k, x in dn.items()}
        for key in ("quads", "tris", "edges"):
            if key in vis and len(vis[key]):
                el = [[remap[int(i)] for i in e] for e in vis[key] if all(int(i) in remap for i in e)]
                st[key] = el[:40000]
        om = getattr(modal, "omega", None)
        if om is not None:
            st["freq_hz"] = _round(np.asarray(om)[:_MODE_CAP] / (2 * np.pi), 4)
            st["n_modes"] = int(np.asarray(om).size)
        sh = getattr(modal, "shapes", None)
        if sh is not None and getattr(sh, "ndim", 0) == 3:
            nm = _n_modes_budget(sh.shape[2], len(sel))
            st["mode_uz"] = [_round(sh[sel, 2, k], 5) for k in range(nm)]
    par = case.extra.get("mode_parity")
    if par:                                              # full-span structure, half-model aero
        st["mode_parity"] = {k: p for k, (p, _q) in par.items()}
        st["modes_left_out"] = list(case.extra.get("modes_left_out") or [])
    fe_deck = getattr(case.extra.get("nastran_fe"), "deck", None)
    if fe_deck is not None and getattr(fe_deck, "subcases", None):   # the SUBCASE list of a bulk / run deck (modal / static)
        st["deck_subcases"] = [{k: (x if isinstance(x, (int, float, str)) else str(x)) for k, x in s.items()
                                if k in ("id", "load", "spc", "mpc", "label")} for s in fe_deck.subcases]
    st["n_modes_available"] = _modes_in_file(vals, base, st.get("n_modes"))
    st["n_rigid_skipped"] = _rigid_skipped(vals, base, st["n_modes_available"])
    try:                                                 # builder.model_facts: the "Structure model" card
        from flaap.launcher.builder import model_facts
        fin = lambda x: (None if isinstance(x, float) and not math.isfinite(x)          # noqa: E731
                         else [fin(y) for y in x] if isinstance(x, list)
                         else {k: fin(y) for k, y in x.items()} if isinstance(x, dict) else x)
        st["facts"] = fin(_jsonable(model_facts(case)))
    except Exception:  # noqa: BLE001 - the preview never fails on the facts
        st["facts"] = None
    try:                                                 # builder.method_stop: an input the run is certain to stop at
        from flaap.launcher.builder import method_stop
        stop = method_stop(case)
        if stop is not None:
            out["run_error"] = {"error": str(stop), "error_field": stop.field_name, "error_hint": stop.hint}
    except Exception:  # noqa: BLE001 - only a help: the run itself says it
        pass
    out["structure"] = st
    mesh = case.mesh
    if mesh is None:
        out["aero"] = None
        return out
    c = np.asarray(mesh.corners, float)
    chord = np.asarray(mesh.chord, float)
    width = 2.0 * np.asarray(mesh.e, float)
    ctrl = {k: np.where(np.isfinite(v))[0].tolist() for k, v in mesh.control.items()}
    ar = width / np.maximum(chord, 1e-12)
    ae: dict = {
        "n": int(mesh.n), "symmetry": mesh.symmetry, "area": float(mesh.total_area),
        "corners": _round(c, 5), "surface_id": np.asarray(mesh.surface_id).tolist(),
        "chord_index": np.asarray(mesh.chord_index).tolist(),
        "surface_names": [sf.name for sf in mesh.surfaces], "control": ctrl,
        "surfaces": [{**_surface_geometry(sf, mesh.symmetry),
                      "name": sf.name, "rle": _round(sf.root_le, 6), "rc": round(float(sf.root_chord), 6),
                      "tle": _round(sf.tip_le, 6), "tc": round(float(sf.tip_chord), 6),
                      "nchord": int(sf.nchord), "nspan": int(sf.nspan),
                      "cs": _spacing_list(getattr(sf, "chord_spacing", None), sf.nchord),
                      "ss": _spacing_list(getattr(sf, "span_spacing", None), sf.nspan),
                      "kind": getattr(sf, "kind", None),
                      "controls": [{"name": cs.name, "hinge": float(cs.hinge), "eta0": float(cs.eta[0]),
                                    "eta1": float(cs.eta[1])} for cs in (sf.control_surfaces or [])]}
                     for sf in mesh.surfaces],
        "chord": {"min": float(chord.min()), "max": float(chord.max()), "mean": float(chord.mean())},
        "width": {"min": float(width.min()), "max": float(width.max()), "mean": float(width.mean())},
        "aspect": {"min": float(ar.min()), "max": float(ar.max()), "mean": float(ar.mean())},
        "bref": float(case.bref), "mach": float(case.mach),
        "aero_method": ("heating" if heating else "vlm" if model in ("aero", "uvlm") else "tsd" if model == "tsd" and rigid
                        else chosen_method if stand_in
                        else str(case.values.get("aero_method", "dlm"))),     # resolved (auto -> zona6 / dlm)
        "box_chord": _round(chord, 5), "box_width": _round(width, 5),
        "dihedral_deg": _round(np.degrees(np.asarray(mesh.gamma, float)), 3),
        "colloc": _round(mesh.colloc, 5),
    }
    dk_aero = case.extra.get("aero_deck")
    if dk_aero is not None:                              # which deck the panels are from; a ZAERO half model leaves the motion open
        ae["deck"] = {"name": Path(str(dk_aero.path)).name, "zaero": bool(getattr(dk_aero, "zaero", False)),
                      "bodies": len(getattr(dk_aero, "bodies", None) or []),
                      "sections": bool(getattr(dk_aero, "sections", None))}   # PAFOIL7: the word deck
        if ae["deck"]["zaero"]:                          # ASE / GLOADS cards: the loop / gust form asks for their id
            try:
                from flaap.io.deck_ase import card_ids
                ae["deck"]["cards"] = {k: x for k, x in card_ids(str(dk_aero.path)).items() if k != "zaero"}
            except Exception:  # noqa: BLE001 - the preview never fails on this summary
                pass
        if model == "trim" and getattr(dk_aero, "trims", None):
            # the TRIM cards as the run reads them (trim_routes._deck_trim): with aero_deck_trim the Trim
            # conditions form shows these values instead of its own defaults (n_z 1 for a 6 g TRIM card)
            try:
                from flaap.io.nastran_aero import trim_equivalents
                from flaap.launcher.measured_spec import path_equation
                vv = case.values
                V = vv.get("velocity")
                eqs = trim_equivalents(dk_aero, float(vv.get("length_scale", 1.0)), float(vv.get("mass_scale", 1.0)),
                                       velocity=float(V) if V not in (None, "") else None, path=path_equation(vv))
                # derivatives: the aero_derivative rows of the card's TRIMVAR derivatives (ZAERO), what mode
                # derivatives takes from the card besides its AELINK set
                out["deck_trims"] = [{"trim": int(t["trim"]), "keys": _jsonable(t["keys"]),
                                      "unmapped": list(t.get("unmapped") or []), "links": _jsonable(t.get("links")),
                                      "derivatives": _jsonable(t.get("derivatives") or [])}
                                     for t in eqs]
            except Exception:  # noqa: BLE001 - the preview never fails on this summary
                out["deck_trims"] = None
    z6 = case.extra.get("zona6")
    if z6:                                               # bodies (zona6, sonic, zona7)
        bp = z6["bodies"]
        ae["bodies"] = {"names": list(bp.names), "corners": _round(bp.corners, 5),
                        "body_id": np.asarray(bp.body_id).tolist(), "symmetry": bp.symmetry, "n": int(bp.n)}
        ae["interior"] = np.asarray(z6["interior"], bool).tolist()
    if heated:
        ae["bodies"] = heated
    out["aero"] = ae
    if rigid:                                            # no interpolation step for rigid aerodynamics
        out["spline"] = None
        return out
    # --- interpolation check: nearest structural node (planform distance) and interpolated mode shapes
    sp: dict = {"kind": str(vals.get("spline", "auto"))}
    try:
        snodes, _ = _spline_subset(modal, case.extra)
        snodes = np.asarray(snodes, float)
        sp["n_used"] = int(snodes.shape[0])
        sp["n_total"] = int(nodes.shape[0])
        if case.extra.get("spline_parts") is not None:   # a flap / aileron on a hinge line
            from flaap.launcher.spline_parts import summary as hinged_summary
            sp["hinged"] = hinged_summary(case.extra["spline_parts"], mesh,
                                          str(vals.get("spline_parts", "separate")) == "joined")
        P = np.asarray(mesh.colloc, float)
        # U80: a stick model is a node line in plan, also a swept one: its axis u (principal direction of the
        # nodes in x-y); a panel is matched by its position along u, and its offset across u is a rigid arm
        xy0 = snodes[:, :2] - snodes[:, :2].mean(axis=0)
        sv = np.linalg.svd(xy0, full_matrices=False) if snodes.shape[0] >= 2 else None
        ax = sv[2][0] if sv is not None else np.array([0.0, 1.0])
        if ax[1] < 0 or (abs(ax[1]) < 1e-12 and ax[0] < 0):
            ax = -ax
        line = sv is not None and float(sv[1][-1]) < 0.05 * max(float(sv[1][0]), 1e-12)
        beam_like = bool(line) or str(vals.get("spline", "auto")) == "beam"
        sp["beam_like"] = beam_like                      # stick model: only the position along the beam matters
        if beam_like:
            sp["beam_axis"] = [round(float(ax[0]), 6), round(float(ax[1]), 6)]
        cols = [1] if beam_like else [0, 1]
        per = getattr(mesh, "spline_nodes", None)
        if per and not beam_like:
            # one spline per surface (auto aero, spline_scope surface): each box against the nodes of its
            # own spline, measured in the plane of the box (canted / vertical surfaces, skins off the mid-plane)
            d = np.full(len(P), np.inf)
            nrm = np.asarray(mesh.normal, float)
            sid = np.asarray(mesh.surface_id)
            for k, idx in per.items():
                bm = np.where(sid == k)[0]
                if not len(bm) or not len(idx):
                    continue
                Nk = np.asarray(modal.nodes, float)[np.asarray(idx, int)]
                for b0 in range(0, len(bm), 256):
                    bb = bm[b0:b0 + 256]
                    r = Nk[None, :, :] - P[bb, None, :]
                    r = r - (r * nrm[bb, None, :]).sum(-1, keepdims=True) * nrm[bb, None, :]
                    d[bb] = np.sqrt((r ** 2).sum(-1)).min(axis=1)
            miss = ~np.isfinite(d)
            if miss.any():
                d[miss] = np.sqrt(((P[miss][:, None, :2] - snodes[None, :, :2]) ** 2).sum(-1)).min(axis=1)
            used = np.unique(np.concatenate([np.asarray(i, int) for i in per.values()]))
            snodes = np.asarray(modal.nodes, float)[used]
            sp["n_used"] = int(used.size)
            sp["per_surface"] = True
            # per-surface result for the Interpolation step: panels, nodes of its own spline, worst distance
            names = [str(getattr(sf, "name", k)) for k, sf in enumerate(getattr(mesh, "surfaces", None) or [])]
            sp["surface_rows"] = [
                {"name": names[k] if k < len(names) else str(k), "boxes": int((sid == k).sum()),
                 "nodes": int(len(per[k])), "dist_max": float(d[sid == k].max())}
                for k in sorted(per) if (sid == k).any()]
        elif beam_like:
            d = np.abs((P[:, None, :2] - snodes[None, :, :2]) @ ax).min(axis=1)
        else:
            d = np.sqrt(((P[:, None, cols] - snodes[None, :, cols]) ** 2).sum(-1)).min(axis=1)
        dk = case.extra.get("aero_deck")
        ids = getattr(modal, "node_ids", None)
        if dk is not None and getattr(dk, "splines", None) and ids is not None:
            # aero_deck: the SPLINE1 .. SPLINE7 cards of the deck couple the boxes, each to the grids of its own
            # SET1. SPLINE2 / 5 / 7 are beam splines: only the position along its axis (y of its CID) counts,
            # the offset across it is a rigid arm, as in Nastran.
            pos = {int(g): i for i, g in enumerate(ids)}
            allN = np.asarray(modal.nodes, float)
            cov = np.zeros(len(P), bool)
            inside = np.zeros(len(P), bool)              # box inside the plan hull of its own spline's grids
            deck_used = set()
            for c in dk.splines:
                bx = np.asarray(c["boxes"], int)
                sel = [pos[g] for g in c["grids"] if g in pos]
                if not len(bx) or not sel:
                    continue
                cov[bx] = True
                deck_used.update(sel)
                Nk = allN[np.asarray(sel, int)]
                if c.get("kind") == "rigid":             # ZAERO ATTACH: the boxes follow one grid rigidly
                    d[bx], inside[bx] = 0.0, True
                elif c["type"] in ("SPLINE2", "SPLINE5", "SPLINE7") and c.get("frame") is not None:
                    bax = np.asarray(c["frame"].R, float)[1]
                    d[bx] = np.abs((P[bx][:, None, :] - Nk[None, :, :]) @ bax).min(axis=1)
                    pa, sa = P[bx] @ bax, Nk @ bax
                    inside[bx] = (pa >= sa.min()) & (pa <= sa.max())
                else:
                    d[bx] = np.sqrt(((P[bx][:, None, :2] - Nk[None, :, :2]) ** 2).sum(-1)).min(axis=1)
                    try:
                        from scipy.spatial import Delaunay
                        inside[bx] = Delaunay(Nk[:, :2]).find_simplex(P[bx][:, :2]) >= 0
                    except Exception:  # noqa: BLE001  (collinear grids: no plan hull)
                        pass
            # a box inside its own grids is interpolated across a gap of the deck's SET1 (Nastran couples the same
            # grids), not misaligned: verify.js reads this instead of searching all structural nodes, which it
            # cannot do above 4000 nodes
            sp["box_inside"] = inside.astype(int).tolist()
            if deck_used:
                sp["deck_grid_idx"] = sorted(deck_used)
            if cov.any() and not cov.all():
                # boxes in no spline box list do not move with the structure (as in Nastran, e.g. a root strip
                # inside the fuselage): no interpolation, so no distance to judge
                d[~cov] = 0.0
                inside[~cov] = True
                sp["box_inside"] = inside.astype(int).tolist()
                sp["deck_fixed_boxes"] = int((~cov).sum())
            sp["deck_splines"] = [f"{c['type']} {c['eid']}" for c in dk.splines]
            sp["deck_beam"] = all(c["type"] in ("SPLINE2", "SPLINE5", "SPLINE7") for c in dk.splines)
        sp["dist_min"] = float(d.min()); sp["dist_max"] = float(d.max()); sp["dist_mean"] = float(d.mean())
        diag = np.hypot(chord, width)                    # panel size: chord and span (panels are often wider than long)
        sp["dist_over_chord_max"] = float((d / np.maximum(diag, 1e-12)).max())
        sp["box_dist"] = _round(d, 5)
        lo = snodes[:, :2].min(axis=0); hi = snodes[:, :2].max(axis=0)
        tol = 0.02 * float(np.hypot(*(hi - lo)))
        by = np.zeros(len(P)); hloc = np.full(len(P), np.nan)   # U5: how far past the node footprint, node spacing
        if beam_like:                                    # along the beam axis only
            sa, pa = snodes[:, :2] @ ax, P[:, :2] @ ax
            outside = (pa < sa.min() - tol) | (pa > sa.max() + tol)
            by = np.maximum(np.maximum(sa.min() - pa, pa - sa.max()), 0.0)
            hloc[:] = _node_spacing(np.sort(sa)[:, None])
        elif per:
            # one spline per surface: footprint of the surface's own nodes in the plane of the surface
            # (a fin is a line in x-y; its panels are judged against the fin nodes in the fin plane)
            outside = np.zeros(len(P), bool)
            nrm = np.asarray(mesh.normal, float); sid = np.asarray(mesh.surface_id)
            for k, idx in per.items():
                bm = np.where(sid == k)[0]
                if not len(bm) or not len(idx):
                    continue
                Nk = np.asarray(modal.nodes, float)[np.asarray(idx, int)]
                n = nrm[bm].mean(axis=0); n = n / max(float(np.linalg.norm(n)), 1e-12)
                e1 = np.array([1.0, 0.0, 0.0]) - n[0] * n
                if np.linalg.norm(e1) < 1e-6:
                    e1 = np.array([0.0, 1.0, 0.0]) - n[1] * n
                e1 = e1 / np.linalg.norm(e1); e2 = np.cross(n, e1)
                Q = np.stack([Nk @ e1, Nk @ e2], 1); Pk = np.stack([P[bm] @ e1, P[bm] @ e2], 1)
                qlo, qhi = Q.min(axis=0), Q.max(axis=0)
                tk = 0.02 * float(np.hypot(*(qhi - qlo)))
                ex = np.maximum(np.maximum(qlo - Pk, Pk - qhi), 0.0)
                outside[bm] = (ex > tk).any(axis=1)
                by[bm] = np.hypot(ex[:, 0], ex[:, 1])
                hloc[bm] = _node_spacing(Q)
        else:
            outside = (P[:, 1] < lo[1] - tol) | (P[:, 1] > hi[1] + tol)
            outside |= (P[:, 0] < lo[0] - tol) | (P[:, 0] > hi[0] + tol)
            ex = np.maximum(np.maximum(lo - P[:, :2], P[:, :2] - hi), 0.0)
            by = np.hypot(ex[:, 0], ex[:, 1])
            hloc[:] = _node_spacing(snodes[:, :2])
        sp["n_outside"] = int(outside.sum())
        sp["outside"] = np.where(outside)[0].tolist()
        sp["outside_by"] = [round(float(by[i]), 5) for i in sp["outside"]]          # distance past the last nodes
        sp["outside_h"] = [None if not np.isfinite(hloc[i]) else round(float(hloc[i]), 5) for i in sp["outside"]]
        sp["node_box"] = {"lo": _round(lo), "hi": _round(hi)}
        sp["subset_nodes"] = _round(snodes, 5) if snodes.shape[0] <= 4000 else None
    except Exception as exc:  # noqa: BLE001
        sp["error"] = f"{type(exc).__name__}: {exc}"
    try:                                                 # lifting surfaces in different planes (spline_scope trap)
        from flaap.launcher.spline_guard import surface_planes
        from flaap.structures.spline3d import PLANE_TOL_DEG, plane_spread
        sp["planes"] = [{"name": n, "deg": round(g, 2)} for n, g in surface_planes(mesh)]
        sp["plane_spread"] = round(float(plane_spread(mesh)), 2)
        sp["plane_tol"] = float(PLANE_TOL_DEG)
        sp["scope"] = str(vals.get("spline_scope") or "")
    except Exception:  # noqa: BLE001
        pass
    try:
        hc = np.asarray(case.modes.h_c, float)
        nm = _n_modes_budget(hc.shape[1], hc.shape[0])
        sp["mode_h"] = [_round(hc[:, k], 5) for k in range(nm)]
        sp["mode_names"] = list(case.modes.names)[:nm]
        if z6 and z6.get("body_modes") is not None:      # vertical motion of the body panels, drawn with the mode
            bd = np.asarray(z6["body_modes"].d, float)
            sp["body_h"] = [_round(bd[:, 2, k], 5) for k in range(min(nm, bd.shape[2]))]
            bx = np.asarray(z6["body_modes"].dx, float)  # and its slope along x, so that the rings stay joined
            sp["body_hx"] = [_round(bx[:, 2, k], 5) for k in range(min(nm, bx.shape[2]))]
        # Stick model: the rigid-chord strips also move through the pitch rotation of the node line, so
        # the fair reference is |uz| + |ry| * (largest chordwise offset of a panel from the node line),
        # not |uz| alone (a torsion mode has almost no z at the elastic axis).
        # surfaces no elastic mode moves (demo aircraft tail: rigid, not splined): the distance checks and the
        # node links do not apply to them (elastic = modal stiffness above (2 pi 0.01 Hz)^2 x modal mass)
        Kd, Md = np.diag(np.asarray(modal.K, float)), np.diag(np.asarray(modal.M, float))
        ne = min(hc.shape[1], Kd.size)
        el = [k for k in range(ne) if Kd[k] > (2 * np.pi * 0.01) ** 2 * abs(Md[k])]
        sp["n_elastic"] = len(el)
        sid = np.asarray(mesh.surface_id)
        rigid = []
        if el:
            amp = np.abs(hc[:, el]).max(axis=1)
            top = float(amp.max()) or 1.0
            rigid = [k for k in range(len(mesh.surfaces))
                     if (sid == k).any() and float(amp[sid == k].max()) < 1e-9 * top]
            sp["rigid_surfaces"] = rigid
        # attachN: those surfaces move with one node (or are at rest) and have no spline, so no check of the spline
        try:
            att = surface_attachments(vals, mesh.surfaces)
        except InputError:                                   # the preflight names the row
            att = {}
        if att:
            sp["attached"] = [[k, None if att[sf.name][0] is None else str(att[sf.name][0])]
                              for k, sf in enumerate(mesh.surfaces) if sf.name in att]
            rigid = sorted(set(rigid) | {k for k, _ in sp["attached"]})
            sp["rigid_surfaces"] = rigid
        sh = getattr(modal, "shapes", None)
        if sp.get("beam_like") and sh is not None and getattr(sh, "ndim", 0) == 3 and sp.get("subset_nodes") is not None:
            # surfaces without a spline (a rigid tail far aft) are left out on both sides of the ratio, in every mode
            # arm of each panel: its offset across the beam axis from the node at the same position along it
            # (a swept beam: not the x distance from the median node x)
            ax2 = np.asarray(sp.get("beam_axis") or [0.0, 1.0], float)
            nx2 = np.array([-ax2[1], ax2[0]])
            Pc = np.asarray(mesh.colloc, float)[:, :2]
            near = np.abs((Pc[:, None, :] - snodes[None, :, :2]) @ ax2).argmin(axis=1)
            dx = np.abs((Pc - snodes[near, :2]) @ nx2)
            elastic_box = ~np.isin(sid, rigid)
            if not elastic_box.any():
                elastic_box[:] = True
            xoff = float(dx[elastic_box].max())
            rot = sh[:, 3, :nm] * ax2[0] + sh[:, 4, :nm] * ax2[1]   # rotation about the beam axis
            ref = np.abs(sh[:, 2, :nm]) + np.abs(rot) * xoff
            # compared where the panels are: a panel centre never reaches the tip, and near it a high mode grows fast,
            # so the peak over the nodes is no fair reference (one line of nodes only: a position along it is unique)
            sn, sc = snodes[:, :2] @ ax2, Pc[elastic_box] @ ax2
            order = np.argsort(sn)
            if sn.size > 1 and sn.size == sh.shape[0] and float(np.diff(sn[order]).min()) > 1e-9 * max(float(np.ptp(sn)), 1e-12):
                ref = np.stack([np.abs(np.interp(sc, sn[order], sh[order, 2, k])) + np.abs(np.interp(sc, sn[order], rot[order, k])) * xoff
                                for k in range(nm)], axis=1)
            sp["mode_ref"] = [float(ref[:, k].max()) for k in range(nm)]
            sp["mode_ref_xoff"] = xoff
        if sh is not None and getattr(sh, "ndim", 0) == 3 and "mode_ref" not in sp:
            # panels move along their own normal (a fin in y, a wing in z): the fair nodal reference is the
            # peak translation projected on each distinct surface normal, the largest of those (= |uz| for a
            # flat wing)
            dirs = np.unique(np.round(np.asarray(mesh.normal, float), 1), axis=0)
            dirs = dirs[np.linalg.norm(dirs, axis=1) > 0.5]
            dirs = dirs / np.linalg.norm(dirs, axis=1, keepdims=True)
            tr = np.asarray(sh[:, :3, :], float)
            gi = sp.get("deck_grid_idx")
            if gi:
                # aero_deck splines: the panels follow the SET1 grids only, so a mode whose peak is at a node no
                # spline uses (a component inside the fuselage, an engine mount) is no reference for the panels
                tr = tr[np.asarray(gi, int)]
                sp["mode_ref_deck"] = True
                # SPLINE1 / SPLINE4 reproduce a rigid-body motion exactly; the peak ratio of a rigid mode only says
                # how far the nodes reach past the panels (a nose ahead of the wing), so the check skips them
                if not any(c["type"] in ("SPLINE2", "SPLINE5", "SPLINE7") for c in dk.splines):
                    sp["mode_skip"] = [k for k in range(min(nm, Kd.size)) if k not in el]
            if len(dirs) and (gi or len(dirs) > 1 or abs(dirs[0][2]) < 0.995):
                sp["mode_ref_n"] = [float(np.abs(tr[:, :, k] @ dirs.T).max()) for k in range(min(nm, tr.shape[2]))]
        per_s = getattr(mesh, "spline_nodes", None)
        if per_s and sh is not None and getattr(sh, "ndim", 0) == 3 and sh.shape[1] >= 6 and len(mesh.surfaces) > 1:
            sp["mode_ref_s"] = _surface_mode_refs(mesh, modal, per_s, sh, nm)
    except Exception as exc:  # noqa: BLE001
        sp["modes_error"] = f"{type(exc).__name__}: {exc}"
    sp.pop("deck_grid_idx", None)                        # server-side only
    out["spline"] = sp
    return out


def _surface_mode_refs(mesh, modal, per, sh, nm) -> list:
    """One spline per surface (spline_scope surface): the nodal reference of the mode-amplitude check per surface,
    ``[[ref of surface 0, ref of surface 1, ...] per mode]``.  Each surface is measured against the nodes of its own
    spline, along its own panel normal (a fin moves in y, a horizontal tail in z); when those nodes form a line
    (a stick model) the rotation about that line times the chordwise lever of the surface's panels is added, as
    for a single beam.  One plan-view beam axis cannot serve a T-tail turned onto a floor plane (validation 112:
    fin along y, tail spanning z), whose tail-only modes then had a reference of zero (ratio 1610)."""
    import numpy as np
    P = np.asarray(mesh.colloc, float)
    nrm = np.asarray(mesh.normal, float)
    sid = np.asarray(mesh.surface_id)
    X = np.asarray(modal.nodes, float)
    nm = min(nm, sh.shape[2])
    ref = np.zeros((nm, len(mesh.surfaces)))
    for ks, idx in per.items():
        bm = np.where(sid == ks)[0]
        idx = np.asarray(idx, int)
        if not len(bm) or not len(idx):
            continue
        n = nrm[bm].mean(axis=0)
        if np.linalg.norm(n) < 1e-9:
            continue
        n = n / np.linalg.norm(n)
        amp = np.abs(np.einsum("j,ijk->ik", n, sh[idx, :3, :nm]))
        if len(idx) >= 2:
            q = X[idx] - X[idx].mean(axis=0)
            q = q - np.outer(q @ n, n)                    # node positions in the surface plane
            sv = np.linalg.svd(q, full_matrices=False)
            if float(sv[1][1]) < 0.05 * max(float(sv[1][0]), 1e-12):      # a node line: beam-like surface
                # a panel at the signed offset d (along n x a) from its node moves u.n + d (r.a) along n: the
                # reference is the larger of the two extreme offsets of the surface's panels
                a = sv[2][0]
                c = np.cross(n, a)
                near = np.abs((P[bm, None, :] - X[None, idx, :]) @ a).argmin(axis=1)
                d = (P[bm] - X[idx][near]) @ c
                un = np.einsum("j,ijk->ik", n, sh[idx, :3, :nm])
                ra = np.einsum("j,ijk->ik", a, sh[idx, 3:6, :nm])
                amp = np.maximum(np.abs(un + float(d.min()) * ra), np.abs(un + float(d.max()) * ra))
        ref[:, ks] = amp.max(axis=0)
    return [_round(ref[k], 6) for k in range(nm)]


def _deck_aero(vals: dict, pc) -> dict | None:
    """The aero cards of the Nastran deck of a ``structure nastran`` case (structure_file, or bulk_file next to an
    .f06): ``{"file", "name", "cards", "panels", "unread", "method", "refc"}`` (specs._deck_info), or None. The Aero geometry
    step words its "Use the CAERO panels of ..." card with it; it never fails the preview."""
    try:
        if str(vals.get("structure", "")).lower() != "nastran":
            return None
        info = S._deck_info(pc, vals)
        if not info or not any(c.startswith("CAERO") for c in info.get("cards") or {}):
            return None
        return {**info, "name": Path(info["file"]).name}
    except Exception:  # noqa: BLE001
        return None


def _structure_part(vals: dict, pc, err: dict) -> dict | None:
    """The preview of the structure alone (``ok`` true, ``aero`` / ``spline`` None) with the build error ``err`` as
    ``aero_error``, when that error is about an input outside the structure keys (surfaceN, spline, flight
    conditions); None when the error is a structure one or the structure alone cannot be built either."""
    field = str(err.get("error_field") or "")
    if not field or str(vals.get("model", "")).lower() == "modal":
        return None
    if field in S.STRUCTURE_KEYS or re.sub(r"\d+$", "", field) in S.STRUCTURE_KEYS:
        return None
    try:
        out = _preview_build(_no_output_paths(vals), pc.base_dir, structure_only=True)
    except Exception:  # noqa: BLE001 - the structure fails as well: the original error stands
        return None
    deck = _deck_aero(vals, pc)
    if deck and deck.get("panels") and not vals.get("aero_deck"):
        err = {**err, "error": err["error"] + f" The deck {deck['name']} has aero panels of its own: “Use the CAERO "
               f"panels of {deck['name']}” on Aero geometry uses them instead of a planform from the nodes."}
    out.update(aero=None, spline=None, deck_aero=deck, aero_error=err)
    return out


def _deck_ref_point(vals: dict, pc) -> tuple | None:
    """(point [m], deck name, rcsid) of the AERO / AEROS card of the structure's own Nastran deck: the
    ``rigid_body_ref`` a run takes from it once the deck's aero panels are used (nastran_aero.prepare_deck)."""
    try:
        if str(vals.get("structure", "")).lower() != "nastran":
            return None
        info = S._deck_info(pc, vals)
        if not info or not info.get("file"):
            return None
        from flaap.io.nastran_aero import read_aero_deck
        d = read_aero_deck(str(info["file"]))
        rp = (d.refs or {}).get("ref_point")
        if rp is None:
            return None
        ls = float(vals.get("length_scale", 1.0))
        return [float(x) * ls for x in rp], Path(info["file"]).name, (d.refs or {}).get("rcsid")
    except Exception:  # noqa: BLE001 - no AERO card / unreadable: the original error stands
        return None


def _axes_text(a) -> str:
    return a if isinstance(a, str) else ", ".join(map(str, a or []))


def _preview_retry(vals: dict, pc, exc: BaseException) -> dict | None:
    """A build that stops on a value a later step (or the deck) gives still draws the structure; the stop goes with it
    as ``aero_error`` (the aero steps and the run still need it), the drawing's difference as a note.

    - cards of the Nastran deck FLAAP does not model, ``unsupported_cards`` not chosen yet: drawn without them;
    - free-free roll / yaw without translation and without ``rigid_body_ref`` before the deck's aero panels are used:
      the deck's AERO / AEROS RCSID origin, as the run takes it with ``aero_deck`` (Structure comes before that step).
    None when neither applies or the structure still cannot be built."""
    from flaap.launcher.diagnostics import from_exception
    v2, notes, first = dict(vals), [], None
    for _ in range(3):
        msg = str(getattr(exc, "message", None) or exc)
        rec = from_exception(exc) or {}
        if "unsupported_cards" in msg and str(v2.get("unsupported_cards", "error")).lower() != "ignore":
            v2["unsupported_cards"] = "ignore"
            first = first or {"error": rec.get("message") or msg, "error_field": "unsupported_cards",
                              "error_hint": "unsupported_cards ignore", "error_code": rec.get("code")}
            notes.append("The structure is drawn without the deck cards FLAAP does not model; the run needs "
                         "“Unsupported bulk cards” (unsupported_cards) to be chosen.")
        elif ("contain no translation" in msg and v2.get("rigid_body_ref") in (None, "", [])
              and not v2.get("aero_deck")):
            ref = _deck_ref_point(v2, pc)
            if ref is None:
                return None
            pt, name, rcsid = ref
            v2["rigid_body_ref"] = pt
            # not an error of the Structure step: the deck holds the point; said where it is decided (aero_deck)
            first = first or {"error": f"Rigid-body motions {_axes_text(v2.get('rigid_body_axes'))} "
                              f"without a translation need a reference point. The run takes it from the AERO card of "
                              f"{name} (RCSID {rcsid} origin) when the deck's aero panels are used: “Use the CAERO panels "
                              f"of {name}” on Aero geometry. Otherwise give “Rigid-body reference point” on Structure.",
                              "error_field": "aero_deck", "error_hint": f"aero_deck {name}", "error_code": rec.get("code")}
            notes.append(f"Rigid-body reference point drawn at the AERO card's RCSID {rcsid} origin of {name} "
                         f"({', '.join(f'{x:.4g}' for x in pt)} m), as the run takes it with the deck's aero panels.")
        else:
            return None
        try:
            out = _preview_build(_no_output_paths(v2), pc.base_dir)
            break
        except Exception as e2:  # noqa: BLE001 - one more stop of the same kinds (e.g. unsupported cards, then the reference)
            exc = e2
    else:
        return None
    out.update(aero=None, spline=None, deck_aero=_deck_aero(vals, pc), aero_error=first)
    out["notes"] = list(out.get("notes") or []) + notes
    return out


def _base_case_text(text: str) -> str:
    """The text without the lines of a parameter study: the preview shows the case itself, so that other values of
    the study need no new one.  They stay when the varied setting is not in the case (its first value is shown)."""
    given = _text_values(text)
    if not any(k in given for k in STUDY.STUDY_KEYS):
        return text
    keys = [re.split("[:.]", given[k].lower(), maxsplit=1)[0] for k in ("study_key", "study_key2") if given.get(k)]
    if any(k not in given for k in keys):
        return text
    first = lambda ln: re.split(r"[\s=]", ln.strip(), maxsplit=1)[0].lower()  # noqa: E731
    return "\n".join(ln for ln in text.splitlines() if first(ln) not in STUDY.STUDY_KEYS) + "\n"


# one /api/preview request waits this long; a model still building answers pending and the page asks again
PREVIEW_WAIT_S = 60


def preview_text(text: str, source: str | None) -> dict:
    """Resolve the config like a run and build structure + aero mesh + spline (no analysis)."""
    import hashlib
    text = _base_case_text(text)
    key = hashlib.sha1((text + "|" + str(source)).encode("utf-8")).hexdigest()
    with _PREVIEW_LOCK:
        if key in _PREVIEW_CACHE:
            return _PREVIEW_CACHE[key]
    src = safe_config_path(source)
    base = src.parent if src else RUNS
    fake = base / "config_studio_check.txt"
    pc = parse_text(text, fake)
    try:
        vals, rep = S.resolve(pc)
    except Exception as exc:  # noqa: BLE001
        return {"ok": False, "error": f"could not resolve config ({type(exc).__name__}: {exc})"}
    cfg_err = None
    if rep.has_errors():
        # Errors about run conditions typed in a later step (velocity, gust_length, ...) must not block the
        # geometry preview: try the build anyway and only report the config errors if the build fails too.
        msgs = [d.message for d in rep.diagnostics if str(getattr(d.severity, "value", d.severity)) == "error"][:4]
        cfg_err = "config has errors: " + "; ".join(msgs) if msgs else "config has errors"
    box: dict = {}

    def work():
        try:
            box["r"] = _preview_build(_no_output_paths(vals), pc.base_dir if hasattr(pc, "base_dir") else base)
            box["r"]["deck_aero"] = _deck_aero(vals, pc)
        except Exception as exc:  # noqa: BLE001
            # an input-caused failure (InputError / StructureReadError): its sentence and field, no class name
            from flaap.launcher.diagnostics import from_exception
            rec = from_exception(exc)
            # a stop the run does not have once a later step is done: the structure is still drawn
            again = _preview_retry(vals, pc, exc)
            if again is not None:
                box["r"] = again
                return
            # The build's own sentence wins over the config errors: those are usually run conditions of a
            # later step (velocity, ...) and would hide the real cause (e.g. a rigid motion the modes lack).
            if rec:
                box["r"] = {"ok": False, "error": rec["message"], "error_field": rec.get("field"),
                            "error_hint": rec.get("hint"), "error_code": rec.get("code")}
                if rec.get("field") == "rigid_body_axes" and "constraint sets" in str(rec.get("message")):
                    # the deck's SPC sets beside the error: one click picks the set of the half model
                    from flaap.launcher.builder import _spc_sets_of, deck_unit_facts
                    bd = pc.base_dir if hasattr(pc, "base_dir") else base
                    box["r"]["spc_sets"] = _spc_sets_of(vals, bd)
                    # the units of the deck do not depend on its SPC set: the Units card still reads the deck
                    uf = deck_unit_facts(vals, bd)
                    if uf:
                        uf["bbox"] = _round(uf["bbox"], 6)
                        if uf.get("material"):
                            uf["material"] = {k: (float(x) if isinstance(x, (int, float)) else x)
                                              for k, x in uf["material"].items()}
                        uf.update(_memo_fe_mass(vals, bd))     # the mass matrix this build assembled, if kept
                        box["r"]["units_structure"] = uf
                # an input of the aero / spline side (surfaceN, spline keys, flight conditions): the structure itself
                # is still shown (Structure step: no "cannot be built" over a deck being read); the error goes with
                # it as aero_error for the steps that build the panels
                part = _structure_part(vals, pc, box["r"])
                if part is not None:
                    box["r"] = part
            elif isinstance(exc, ValueError) and str(exc):
                box["r"] = {"ok": False, "error": str(exc)}
            else:
                box["r"] = {"ok": False, "error": cfg_err or f"{type(exc).__name__}: {exc}"}
            if isinstance(box.get("r"), dict) and "deck_aero" not in box["r"]:
                box["r"]["deck_aero"] = _deck_aero(vals, pc)   # Aero geometry still says what the deck's aero cards are

    with _PREVIEW_LOCK:
        if key in _PREVIEW_CACHE:                        # finished while this request was being resolved
            return _PREVIEW_CACHE[key]
        th, box = _PREVIEW_RUNNING.get(key, (None, box))
        if th is None:
            def job():
                try:
                    work()
                finally:
                    with _PREVIEW_LOCK:
                        _PREVIEW_RUNNING.pop(key, None)
                        # kept even when no request waits any more (a heavy model outlasts one request): the
                        # next request for the same text gets it at once
                        if (box.get("r") or {}).get("ok"):
                            _preview_keep(key, box["r"])
            th = threading.Thread(target=job, daemon=True)
            _PREVIEW_RUNNING[key] = (th, box)
            th.start()
    th.join(PREVIEW_WAIT_S)
    res = box.get("r")
    if res is None:                                      # still building: the page asks again (pending), no error
        return {"ok": False, "pending": True, "error": "the model is still being built"}
    if res.get("ok"):
        with _PREVIEW_LOCK:
            _preview_keep(key, res)
    return res


def _preview_keep(key: str, res: dict) -> None:
    """Cache a finished preview (caller holds _PREVIEW_LOCK)."""
    if key not in _PREVIEW_CACHE and len(_PREVIEW_CACHE) > 12:
        _PREVIEW_CACHE.pop(next(iter(_PREVIEW_CACHE)))
    _PREVIEW_CACHE[key] = res


# ----------------------------------------------------------------- jobs
PROGRESS_KEYS = ("state", "stage", "stage_index", "stage_count", "item_done", "item_total", "item_what",
                 "elapsed_s")


def read_progress(outdir: Path, since: float | None = None) -> dict | None:
    """``progress.txt`` of a run folder (written by ``flaap.launcher.progress``), or None.  ``since``: ignore a
    file older than this time (a progress file left by an earlier run into the same folder)."""
    p = Path(outdir) / "progress.txt"
    try:
        mtime = p.stat().st_mtime
        if since is not None and mtime < since - 2:
            return None
        r = read_result(p)
    except Exception:  # noqa: BLE001  (no file, or the file is being replaced)
        return None
    out = {k: r.get(k) for k in PROGRESS_KEYS}
    out["mtime"] = mtime
    return out


class Job:
    def __init__(self, name: str, cfg: Path, outdir: Path):
        self.id = uuid.uuid4().hex[:12]
        self.name = name
        self.cfg = cfg
        self.outdir = outdir
        self.lines: list[str] = []
        self.status = "starting"
        self.returncode = None
        self.started = time.time()
        self.finished = None
        self.proc: subprocess.Popen | None = None
        self.lock = threading.Lock()

    def start(self):
        cmd = [sys.executable, "-u", str(MAIN), "--config", str(self.cfg), "--output-dir", str(self.outdir),
               "--no-color"]
        env = dict(os.environ, PYTHONUNBUFFERED="1", PYTHONIOENCODING="utf-8", NO_COLOR="1",
                   MPLBACKEND="Agg")
        self._add(f"$ python FLAAP_main.py --config {_rel(self.cfg)} --output-dir {_rel(self.outdir)}")
        flags = subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0
        self.proc = subprocess.Popen(cmd, cwd=str(ROOT), stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                     stdin=subprocess.DEVNULL, env=env, creationflags=flags)
        self.status = "running"
        threading.Thread(target=self._pump, daemon=True).start()

    def _add(self, line: str):
        with self.lock:
            self.lines.append(line)
            if len(self.lines) > 20000:
                del self.lines[:5000]

    def _pump(self):
        assert self.proc and self.proc.stdout
        for raw in iter(self.proc.stdout.readline, b""):
            self._add(raw.decode("utf-8", "replace").rstrip("\r\n"))
        rc = self.proc.wait()
        self.returncode = rc
        self.finished = time.time()
        if self.status != "cancelled":
            self.status = {0: "done", 1: "preflight_failed", 3: "run_failed"}.get(rc, "failed")
        self._add(f"[studio] process exited with code {rc} ({self.status})")

    def to_dict(self, since: int = 0) -> dict:
        with self.lock:
            lines = self.lines[since:]
            n = len(self.lines)
        has_res = (self.outdir / "results.txt").is_file() and self.finished is not None
        return {"id": self.id, "name": self.name, "status": self.status, "returncode": self.returncode,
                "started": self.started, "finished": self.finished,
                "elapsed": round((self.finished or time.time()) - self.started, 1),
                "config": _rel(getattr(self, "config_file", self.cfg)), "output_dir": _rel(self.outdir) if _inside(self.outdir, ROOT) else str(self.outdir),
                "has_results": has_res, "lines": lines, "next": n,
                "progress": read_progress(self.outdir, self.started)}


JOBS: dict[str, Job] = {}


def _run_name(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9_-]+", "_", (name or "").strip()).strip("_")[:60]


def _reads_animation(text: str) -> bool:
    """True when the route / mode of this config reads the ``animation`` key."""
    v = {}
    for line in text.splitlines():
        s = line.split("#", 1)[0].strip()
        parts = s.split(None, 1)
        if len(parts) == 2 and not s.startswith("%") and parts[0].lower() in ("model", "mode"):
            v[parts[0].lower()] = parts[1].strip().lower()
    spec = S.ROUTES.get(v.get("model", "flutter"))
    if spec is None:
        return False
    mode = v.get("mode") or next(iter(spec.modes), "")
    return "animation" in spec.keys_for_mode(mode)


def start_job(text: str, name: str, source: str | None, animations: bool | None = None) -> Job:
    """Save the config as studio_runs/<name>/config_<name>.txt and launch it.  ``animations`` (Studio's
    "Write mode animations" box) is applied to a separate run copy ``run_<name>.txt`` in the same folder,
    so the saved config stays exactly what the user built (FLAAP_main has no command-line key override)."""
    name = _run_name(name) or time.strftime("run_%H%M%S")
    src = safe_config_path(source)
    # relative input paths of a new case (no source file) are taken from studio_runs/, as the check and the preview
    # take them (validate_text / preview_text), not from the run folder studio_runs/<name>/ the config is saved in
    text = absolutize_paths(text, src.parent if src is not None else RUNS)
    # two processes writing one run folder would mix their results (a second browser tab, a reloaded page)
    outdir = (OUTPUT / f"studio_{name}").resolve()
    if any(j.outdir.resolve() == outdir and j.proc and j.proc.poll() is None for j in JOBS.values()):
        raise ValueError(f"a run named {name} is still computing: give this one another name, or wait for it")
    rd = RUNS / name
    rd.mkdir(parents=True, exist_ok=True)
    cfg = rd / f"config_{name}.txt"
    text = text if text.endswith("\n") else text + "\n"
    cfg.write_text(text, encoding="utf-8")
    launch, note = cfg, None
    if animations is not None and _reads_animation(text):
        keep = [ln for ln in text.splitlines() if (ln.split("#", 1)[0].split() or [""])[0].lower() != "animation"]
        launch = rd / f"run_{name}.txt"
        launch.write_text("\n".join(keep + [f"animation       {'true' if animations else 'false'}"
                                            "   # set by Studio's 'Write mode animations' box"]) + "\n",
                          encoding="utf-8")
        note = ("[studio] writing mode animations (GIFs) - this is the slow part of the run" if animations else
                "[studio] mode animations off (tick 'Write mode animations' on the Run step to write the GIFs)")
        # U23: the third file name in the log is said once: the run copy differs from the saved case in that line only
        note += f"; {launch.name} is {cfg.name} with only the animation line set by that box"
    job = Job(name, launch, OUTPUT / f"studio_{name}")
    job.config_file = cfg
    JOBS[job.id] = job
    if note:
        job._add(note)
    job.start()
    return job


# ----------------------------------------------------------------- outputs
def finite_json(v):
    """Copy of `v` for JSON: non-finite floats (nan, inf, -inf; also numpy scalars and arrays) become None,
    recursively through dicts, lists and tuples."""
    if isinstance(v, float):
        return v if math.isfinite(v) else None
    if isinstance(v, dict):
        return {k: finite_json(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [finite_json(x) for x in v]
    if type(v).__module__ == "numpy" and hasattr(v, "tolist"):   # numpy scalar or array -> plain Python first
        return finite_json(v.tolist())
    return v


def _json_bytes(data) -> bytes:
    """`data` as valid JSON.  Most replies hold no nan / inf, so the copy of finite_json is made only for those that do
    (a time history of a large model has a million numbers)."""
    def other(v):
        return finite_json(v) if type(v).__module__ == "numpy" and hasattr(v, "tolist") else str(v)
    try:
        return json.dumps(data, allow_nan=False, default=other).encode("utf-8")
    except ValueError:
        return json.dumps(finite_json(data), allow_nan=False, default=str).encode("utf-8")


_STUDIO_RUN = re.compile(r"^studio_[A-Za-z0-9][A-Za-z0-9_.-]*$")


def _deletable_run(name: str) -> bool:
    """Only the runs Studio itself made (output/studio_<name>) may be deleted from the GUI."""
    return bool(_STUDIO_RUN.match(name)) and ".." not in name


def _run_structure(d: Path) -> str | None:
    """`structure` of the run's resolved config (for the run filter), None when it has none."""
    f = d / "config_resolved.txt"
    try:
        if f.is_file() and f.stat().st_size < 400_000:
            for ln in f.read_text(encoding="utf-8", errors="replace").splitlines():
                w = ln.split("#", 1)[0].replace("=", " ").split()
                if len(w) >= 2 and w[0].lower() == "structure":
                    return w[1]
    except OSError:
        pass
    return None


def delete_runs(names) -> dict:
    """Delete Studio-made runs: output/studio_<name>/ and studio_runs/<name>/ only.  Nothing else (no other
    output folder, no configs/, no path with a separator or '..'), and not a run that is still computing."""
    done, skipped = [], []
    live = {j.outdir.resolve() for j in JOBS.values() if j.proc and j.proc.poll() is None}
    for raw in list(names or [])[:500]:
        name = str(raw)
        out = OUTPUT / name
        if not _deletable_run(name) or "/" in name or "\\" in name:
            skipped.append({"name": name, "reason": "not a Studio run (only output/studio_* can be deleted)"}); continue
        if not out.is_dir() or out.is_symlink() or out.resolve().parent != OUTPUT.resolve():
            skipped.append({"name": name, "reason": "not found"}); continue
        if out.resolve() in live:
            skipped.append({"name": name, "reason": "still running"}); continue
        try:
            shutil.rmtree(out)
            cfgdir = RUNS / name[len("studio_"):]
            if cfgdir.is_dir() and not cfgdir.is_symlink() and cfgdir.resolve().parent == RUNS.resolve():
                shutil.rmtree(cfgdir)
            done.append(name)
        except OSError as exc:
            skipped.append({"name": name, "reason": f"{type(exc).__name__}: {exc}"})
    return {"deleted": done, "skipped": skipped}


def delete_case(name) -> dict:
    """Delete a saved Studio case: the folder studio_runs/<name>/ only (output/ is left alone, so a run made
    from it keeps its results).  The name must be a plain run name; refused while a run of it is computing."""
    name = str(name or "")
    if not name or _run_name(name) != name or name == "uploads":
        raise ValueError("not a saved Studio case")
    d = RUNS / name
    if not d.is_dir() or d.is_symlink() or d.resolve().parent != RUNS.resolve():
        raise ValueError("saved case not found")
    if any(j.proc and j.proc.poll() is None and getattr(j, "config_file", None) is not None
           and Path(j.config_file).resolve().parent == d.resolve() for j in JOBS.values()):
        raise ValueError("a run of this case is still computing")
    shutil.rmtree(d)
    return {"deleted": name}


def rename_run(name: str, new: str) -> dict:
    """Rename a Studio run: output/studio_<old> -> studio_<new> and studio_runs/<old> -> <new> (its saved config
    files follow the new name).  Refused for other folders, running runs and names already taken."""
    name = str(name or "")
    new = _run_name(str(new or "").removeprefix("studio_"))
    out = OUTPUT / name
    if not _deletable_run(name) or "/" in name or "\\" in name or not out.is_dir() or out.is_symlink():
        raise ValueError("only runs made by Studio (output/studio_*) can be renamed")
    if not new:
        raise ValueError("the new name is empty")
    if any(j.outdir.resolve() == out.resolve() and j.proc and j.proc.poll() is None for j in JOBS.values()):
        raise ValueError("the run is still computing")
    old = name[len("studio_"):]
    if new == old:
        return {"name": name}
    dst, cdst = OUTPUT / f"studio_{new}", RUNS / new
    if dst.exists() or cdst.exists() or new == "uploads":
        raise ValueError(f"a run named {new} already exists")
    src_cfg = RUNS / old
    out.rename(dst)
    if src_cfg.is_dir() and not src_cfg.is_symlink() and src_cfg.resolve().parent == RUNS.resolve():
        src_cfg.rename(cdst)
        for stem in ("config", "run"):
            f = cdst / f"{stem}_{old}.txt"
            if f.is_file():
                # output_dir in the case names the folder too; a run from the command line would go to the old one
                f.write_bytes(re.sub(rb"(?m)^(\s*output_dir\b.*?[/\\]studio_)" + re.escape(old.encode()) + rb"(?=\s*$)",
                                     lambda m: m.group(1) + new.encode(), f.read_bytes()))
                f.rename(cdst / f"{stem}_{new}.txt")
    for j in JOBS.values():                  # the Run step's job record follows the folder
        if j.outdir.resolve() == out.resolve():
            j.outdir, j.name = dst, new
    return {"name": dst.name}


#: run folder -> (stamp, entry) of list_outputs: a finished run is read from disk once
_OUT_CACHE: dict = {}
_OUT_LOCK = threading.Lock()      # one reader at a time: a request during the start-up read waits for its cache


def _run_stamp(d: Path, rj: Path) -> tuple:
    st = rj.stat()
    figs = d / "figures"
    return (st.st_mtime_ns, st.st_size, d.stat().st_mtime_ns, figs.stat().st_mtime_ns if figs.is_dir() else 0)


def list_outputs() -> list[dict]:
    with _OUT_LOCK:
        return _list_outputs()


def _warm_outputs() -> None:
    """Read the run folders once at start, so that the first Results page does not wait for it."""
    try:
        list_outputs()
    except Exception:  # noqa: BLE001  - the request itself reports a real problem
        pass


def _list_outputs() -> list[dict]:
    runs = []
    if not OUTPUT.is_dir():
        return runs
    # by folder name, and one directory scan: a path lookup per folder made this list slow with hundreds of runs
    root = OUTPUT.resolve()
    jobs = {p.name: j for j in JOBS.values() for p in [j.outdir.resolve()] if p.parent == root}
    with os.scandir(OUTPUT) as it:
        dirs = sorted(OUTPUT / e.name for e in it if e.is_dir())
    for d in dirs:
        rj = d / "results.txt"
        job = jobs.get(d.name)
        extra = {}
        stamp = None
        if rj.is_file():
            try:
                stamp = _run_stamp(d, rj)
            except OSError:
                pass
            hit = _OUT_CACHE.get(d.name)
            if stamp is not None and hit is not None and hit[0] == stamp:
                run = dict(hit[1], session=job is not None)
                run.pop("config", None)
                if _deletable_run(d.name):           # the saved case can be renamed or deleted without the run
                    cfg = RUNS / d.name[len("studio_"):] / f"config_{d.name[len('studio_'):]}.txt"
                    if cfg.is_file():
                        run["config"] = hit[1].get("config") or _rel(cfg)
                runs.append(run)
                continue
            try:
                r = read_result(rj, "results")
            except Exception as exc:  # noqa: BLE001
                r = {"status": "unreadable", "error": str(exc)}
            mtime = rj.stat().st_mtime
        elif _deletable_run(d.name):
            # a Studio run without results.txt: cancelled, still computing, or the solver process died; listed
            # with its status and log so that it can be inspected and deleted
            live = job is not None and job.proc is not None and job.proc.poll() is None
            st = "running" if live else ("cancelled" if job is not None and job.status == "cancelled" else "incomplete")
            r = {"status": st}
            try:
                mtime = max([p.stat().st_mtime for p in d.iterdir()] or [d.stat().st_mtime])
            except OSError:
                mtime = d.stat().st_mtime
            cfg = RUNS / d.name[len("studio_"):] / f"config_{d.name[len('studio_'):]}.txt"
            if cfg.is_file():
                extra["config"] = _rel(cfg)
                for ln in cfg.read_text(encoding="utf-8", errors="replace").splitlines():
                    w = ln.split("#", 1)[0].replace("=", " ").split(None, 1)
                    if len(w) == 2 and w[0].lower() in ("title", "model", "mode") and w[0].lower() not in r:
                        r[w[0].lower()] = w[1].strip().strip('"')
        else:
            continue
        if _deletable_run(d.name) and "config" not in extra:   # the saved case of a Studio run (follows a rename)
            cfg = RUNS / d.name[len("studio_"):] / f"config_{d.name[len('studio_'):]}.txt"
            if cfg.is_file():
                extra["config"] = _rel(cfg)
        runs.append(dict(_run_entry(d, r, mtime), session=job is not None, **extra))
        if stamp is not None and r.get("status") in ("ok", "error"):
            _OUT_CACHE[d.name] = (stamp, runs[-1])
    return runs


def _planned_runs(d: Path, files: list) -> int | None:
    """Number of runs of a parameter study that has no results.txt (stopped, or still running): from its study.txt."""
    if "study.txt" not in files:
        return None
    with open(d / "study.txt", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            w = ln.split()
            if w[:1] == ["n_runs"] and len(w) == 2 and w[1].isdigit():
                return int(w[1])
    return None


def _run_entry(d: Path, r: dict, mtime: float) -> dict:
    """The entry of one run folder for the Results page: what results.txt says of the run and the files it wrote."""
    files = sorted(p.name for p in d.iterdir() if p.is_file() and p.suffix.lower() in FILE_EXT)
    figs = sorted("figures/" + p.name for p in (d / "figures").iterdir()
                  if p.suffix.lower() in (".png", ".gif")) if (d / "figures").is_dir() else []
    # every other file the run wrote (load decks, matrices, exports): name and size, for the Files view
    other = []
    for p in sorted(d.rglob("*")):
        if len(other) >= 400:
            break
        if p.is_file() and p.suffix.lower() in DOWNLOAD_EXT:
            other.append({"file": p.relative_to(d).as_posix(), "size": p.stat().st_size})
    return {"name": d.name, "path": _rel(d), "title": r.get("title"), "model": r.get("model"),
            "mode": r.get("mode"), "status": r.get("status"), "error": r.get("error"),
            "created": r.get("created"), "elapsed_s": r.get("elapsed_s"),
            "artifacts": r.get("artifacts", []), "files": files, "figures": figs, "other_files": other,
            "deletable": _deletable_run(d.name), "structure": _run_structure(d), "mtime": mtime,
            "study_runs": ((r.get("summary") or {}).get("study") or {}).get("n_runs") or _planned_runs(d, files),
            "load_history": (r.get("status") == "ok" and "case_manifest.json" in files
                             and any(d.glob("vectors_loads_*.npz")))}


def study_run(rel: str | None) -> dict | None:
    """One run of a parameter study, output/<run>/cases/<case>: an entry like those of /api/outputs that also names
    the study (``study``).  None for any other path."""
    parts = Path(str(rel or "").replace("\\", "/")).parts
    if len(parts) != 4 or parts[0] != OUTPUT.name or parts[2] != "cases" or ".." in parts or "\x00" in str(rel):
        return None
    d = ROOT.joinpath(*parts)
    f = d / "results.txt"
    if not _inside(d, OUTPUT) or not f.is_file():
        return None
    try:
        r = read_result(f, "results")
    except Exception as exc:  # noqa: BLE001
        r = {"status": "unreadable", "error": str(exc)}
    # a flight case of a load survey (trim / survey) lives in the same place as a run of a parameter study
    survey = (OUTPUT / parts[1] / "survey_cases.txt").is_file() and not (OUTPUT / parts[1] / "study.txt").is_file()
    return dict(_run_entry(d, r, f.stat().st_mtime), name=f"{parts[1]}/cases/{parts[3]}", deletable=False,
                session=False, study=parts[1], survey_case=survey)


def study_case(rel: str | None) -> dict:
    """The case of one run of a study for the editor: the study's case file with this run's values and without the
    study.  ``{path, text, name, study}`` or ``{error}`` (the sentence for the user)."""
    run = study_run(rel)
    if run is None:
        return {"error": "run not found (output/<run>/cases/<case> only)"}
    parent = OUTPUT / run["study"]
    try:
        d = read_result(parent / "study.txt", "study")
        cfg = str(read_result(parent / "results.txt", "results").get("config") or "") \
            if (parent / "results.txt").is_file() else ""
    except Exception as exc:  # noqa: BLE001
        return {"error": f"The study could not be read: {exc}"}
    saved = RUNS / run["study"][len("studio_"):] / f"config_{run['study'][len('studio_'):]}.txt"
    src = saved if _deletable_run(run["study"]) and saved.is_file() else Path(cfg) if cfg else None
    src = safe_config_path(_rel(src)) if src is not None and src.is_file() else None
    if src is None:
        return {"error": "The case file of this study is gone (it was not saved in configs/ or studio_runs/)."}
    folder = "cases/" + run["name"].rsplit("/", 1)[1]
    row = next((r for r in d.get("runs", []) if r.get("folder") == folder), None)
    if row is None:
        return {"error": "This run is not in the table of the study (study.txt)."}
    try:
        text = STUDY.case_text(src.read_text(encoding="utf-8", errors="replace"), src,
                               {s["key"]: row[s["key"]] for s in d.get("settings", [])}, run.get("title") or "")
    except (KeyError, ValueError) as exc:
        return {"error": f"The case file was changed since the study ran: {exc}"}
    name = _run_name(f"{run['study'].removeprefix('studio_')}_{folder[6:]}".replace(".", "p"))
    return {"path": _rel(src), "text": text, "name": re.sub(r"_+", "_", name), "study": run["study"]}


def safe_output_file(rel: str | None, download: bool = False) -> Path | None:
    if not rel or "\x00" in rel:
        return None
    p = (ROOT / rel)
    if p.suffix.lower() not in FILE_EXT | (DOWNLOAD_EXT if download else set()):
        return None
    if not _inside(p, OUTPUT):
        return None
    p = p.resolve()
    return p if p.is_file() else None


# ----------------------------------------------------------------- HTTP
# files of one drop / pick of several files (client ``batch`` id) -> the folder they are in and their names
_BATCHES: dict[str, dict] = {}
_UPLOAD_LOCK = threading.Lock()


def place_upload(tmp: Path, name: str, batch: str = "") -> Path:
    """Move the received file ``tmp`` to its place under UPLOADS and return the path.  A different file of the
    same name is kept as it is (earlier cases point at it): the new one, with the files of its batch that are
    already in, goes to uploads/<stem>_2/ (_3 ...); an identical file is used again."""
    def fits(folder: Path, names: list[str]) -> bool:
        return all(not (folder / n).exists() or filecmp.cmp(folder / n, src, shallow=False) for n, src in names)

    with _UPLOAD_LOCK:
        seen = _BATCHES.get(batch) if batch else None
        folder, done = (seen["dir"], seen["names"]) if seen else (UPLOADS, [])
        files = [(n, folder / n) for n in done if n != name] + [(name, tmp)]
        if not fits(folder, [(name, tmp)]):
            stem, k = Path(name).stem or "upload", 2
            while (UPLOADS / f"{stem}_{k}").exists() and not ((UPLOADS / f"{stem}_{k}").is_dir()
                                                              and fits(UPLOADS / f"{stem}_{k}", files)):
                k += 1
            new = UPLOADS / f"{stem}_{k}"
            new.mkdir(parents=True, exist_ok=True)
            for n, src in files[:-1]:
                if not (new / n).exists():
                    shutil.copy2(src, new / n)
            folder = new
        dest = folder / name
        if dest.exists():
            tmp.unlink()                                   # the same bytes are there already
        else:
            os.replace(tmp, dest)
        if batch:
            _BATCHES[batch] = {"dir": folder, "names": [n for n in done if n != name] + [name]}
    return dest


class Handler(BaseHTTPRequestHandler):
    server_version = "FLAAPStudio/1.0"

    def log_message(self, fmt, *args):  # quieter console
        if getattr(self.server, "verbose", False):
            sys.stderr.write("[studio] " + (fmt % args) + "\n")

    # ---- responses
    def _send(self, code: int, body: bytes, ctype: str, extra: dict | None = None):
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        for k, v in (extra or {}).items():
            self.send_header(k, v)
        self.end_headers()
        if self.command != "HEAD":
            self.wfile.write(body)

    def _json(self, data, code: int = 200):
        # nan / inf in a result file (results_txt reads them as floats) become null; allow_nan=False keeps
        # the reply valid JSON whatever slips through
        self._send(code, _json_bytes(data), MIME[".json"])

    def _err(self, code: int, msg: str):
        self._json({"error": msg}, code)

    def _body(self) -> dict:
        n = int(self.headers.get("Content-Length") or 0)
        if n > MAX_BODY:
            raise ValueError("request body too large")
        raw = self.rfile.read(n) if n else b"{}"
        d = json.loads(raw.decode("utf-8") or "{}")
        if not isinstance(d, dict):
            raise ValueError("JSON object expected")
        return d

    def _upload(self, q: dict) -> dict:
        """Store a dropped / browsed structure file under studio_runs/uploads/ (raw body, streamed).
        Files dropped together (same ``batch``) land in the same folder, so companions (.frd + .dat, .bdf
        INCLUDEs) are found.  A file already there is never overwritten: cases point at it (``place_upload``)."""
        if self.headers.get("X-FLAAP-Studio") != "1":      # custom header: cross-site pages cannot send it
            raise ValueError("missing X-FLAAP-Studio header")
        name = Path(str(q.get("name", ""))).name
        # '+' is kept: a Nastran deck INCLUDEs its files by their own names (mAEWing2: ..._controlunit+powerreg.dat)
        name = re.sub(r"[^A-Za-z0-9._+\-]+", "_", name).strip("._")
        if not name:
            raise ValueError("no file name")
        n = int(self.headers.get("Content-Length") or 0)
        if n <= 0:
            raise ValueError("empty file")
        if n > MAX_UPLOAD:
            raise ValueError(f"file larger than {MAX_UPLOAD // 2**20} MB")
        UPLOADS.mkdir(parents=True, exist_ok=True)
        tmp = UPLOADS / f"{name}.{uuid.uuid4().hex}.part"
        left = n
        with open(tmp, "wb") as fh:
            while left:
                chunk = self.rfile.read(min(left, 1 << 20))
                if not chunk:
                    break
                fh.write(chunk)
                left -= len(chunk)
        if left:
            tmp.unlink(missing_ok=True)
            raise ValueError("upload interrupted")
        dest = place_upload(tmp, name, str(q.get("batch", "")))
        return {"path": dest.as_posix(), "name": name, "bytes": n, "folder": dest.parent.as_posix(),
                "kept_old": dest.parent != UPLOADS}

    def _host_ok(self) -> bool:
        host = (self.headers.get("Host") or "").split(":")[0]
        return host in ("127.0.0.1", "localhost", "")

    # ---- routing
    def do_HEAD(self):
        self.do_GET()

    def do_GET(self):
        if not self._host_ok():
            return self._err(403, "forbidden host")
        u = urlparse(self.path)
        q = {k: v[0] for k, v in parse_qs(u.query).items()}
        try:
            if u.path.startswith("/api/"):
                return self._api_get(u.path, q)
            return self._static(u.path)
        except (ConnectionAbortedError, ConnectionResetError, BrokenPipeError):
            return
        except Exception as exc:  # noqa: BLE001
            traceback.print_exc()
            return self._err(500, f"{type(exc).__name__}: {exc}")

    def do_POST(self):
        if not self._host_ok():
            return self._err(403, "forbidden host")
        u = urlparse(self.path)
        if u.path == "/api/upload":
            try:
                return self._json(self._upload({k: v[0] for k, v in parse_qs(u.query).items()}))
            except ValueError as exc:
                return self._err(400, f"upload failed: {exc}")
            except Exception as exc:  # noqa: BLE001
                traceback.print_exc()
                return self._err(500, f"{type(exc).__name__}: {exc}")
        try:
            body = self._body()
        except Exception as exc:  # noqa: BLE001
            return self._err(400, f"bad request: {exc}")
        try:
            if u.path == "/api/load_view":
                if self.headers.get("X-FLAAP-Studio") != "1":
                    return self._err(403, "Studio request required")
                try:
                    return self._json(load_library.query(OUTPUT, body))
                except (ValueError, KeyError, TypeError, OSError, OverflowError) as exc:
                    return self._err(400, str(exc))
            if u.path == "/api/validate":
                return self._json(validate_text(str(body.get("text", "")), body.get("source")))
            if u.path == "/api/study":
                return self._json(study_settings(str(body.get("text", "")), body.get("source")))
            if u.path == "/api/preview":
                return self._json(preview_text(str(body.get("text", "")), body.get("source")))
            if u.path == "/api/run":
                text = str(body.get("text", ""))
                if not text.strip():
                    return self._err(400, "empty config")
                anim = body.get("animations")
                try:
                    job = start_job(text, str(body.get("name", "")), body.get("source"),
                                    None if anim is None else bool(anim))
                except (ValueError, OSError) as exc:
                    return self._err(400, str(exc))
                return self._json({"id": job.id, "name": job.name, "config": _rel(job.cfg),
                                   "output_dir": _rel(job.outdir)})
            if u.path == "/api/save":
                text = str(body.get("text", ""))
                if not text.strip():
                    return self._err(400, "empty config")
                try:
                    return self._json(save_case(text, str(body.get("name", "")), body.get("source"),
                                                bool(body.get("replace"))))
                except (ValueError, OSError) as exc:
                    return self._err(400, str(exc))
            if u.path == "/api/delete_runs":
                return self._json(delete_runs(body.get("names")))
            if u.path == "/api/delete_case":
                try:
                    return self._json(delete_case(body.get("name")))
                except (ValueError, OSError) as exc:
                    return self._err(400, str(exc))
            if u.path == "/api/rename_run":
                try:
                    return self._json(rename_run(body.get("name"), body.get("new")))
                except (ValueError, OSError) as exc:
                    return self._err(400, str(exc))
            if u.path == "/api/cancel":
                job = JOBS.get(str(body.get("id")))
                if not job:
                    return self._err(404, "no such job")
                if job.proc and job.proc.poll() is None:
                    job.status = "cancelled"
                    job.proc.terminate()
                return self._json({"id": job.id, "status": job.status})
            return self._err(404, "unknown endpoint")
        except (ConnectionAbortedError, ConnectionResetError, BrokenPipeError):
            return
        except Exception as exc:  # noqa: BLE001
            traceback.print_exc()
            return self._err(500, f"{type(exc).__name__}: {exc}")

    def _api_get(self, path: str, q: dict):
        if path == "/api/load_download":
            try:
                snapshot = load_library.lookup(q.get("token"))
                name, content = snapshot.download(q)
            except (ValueError, KeyError, TypeError, OSError, OverflowError) as exc:
                return self._err(400, str(exc))
            extra = {"Content-Disposition": f'attachment; filename="{name}"'}
            if isinstance(content, bytes):
                return self._send(200, content, "application/octet-stream", extra)
            with content.open("rb") as f:
                self.send_response(200)
                self.send_header("Content-Type", "application/octet-stream")
                self.send_header("Content-Length", str(content.stat().st_size))
                self.send_header("Content-Disposition", extra["Content-Disposition"])
                self.send_header("Cache-Control", "no-store")
                self.end_headers()
                if self.command != "HEAD":
                    shutil.copyfileobj(f, self.wfile)
            return
        if path == "/api/models":
            return self._json(models_payload())
        if path == "/api/presets":
            return self._json(presets_payload())
        if path == "/api/configs":
            return self._json({"configs": list_configs()})
        if path == "/api/data_files":
            return self._json({"files": list_data_files(), "gaf_tables": list_gaf_tables()})
        if path == "/api/config":
            p = safe_config_path(q.get("path"))
            if p is None or not p.is_file():
                return self._err(404, "config not found (only configs/** and studio_runs/** .txt)")
            return self._json({"path": _rel(p), "text": p.read_text(encoding="utf-8", errors="replace")})
        if path == "/api/preset_conditions":
            return self._json(preset_conditions(q.get("structure", ""), q.get("model", ""), q.get("mode", "")))
        if path == "/api/run_exists":
            return self._json(run_exists(q.get("name", "")))
        if path == "/api/job":
            job = JOBS.get(q.get("id", ""))
            if not job:
                return self._err(404, "no such job")
            try:
                since = max(0, int(q.get("since", 0)))
            except ValueError:
                since = 0
            return self._json(job.to_dict(since))
        if path == "/api/jobs":
            return self._json({"jobs": [dict(j.to_dict(len(j.lines)), lines=[]) for j in JOBS.values()]})
        if path == "/api/progress":
            # read-only: progress.txt of one run folder under output/ (?dir=output/<folder>)
            d = q.get("dir") or ""
            p = (ROOT / d) if d and "\x00" not in d else None
            if p is None or not _inside(p, OUTPUT) or not p.is_dir():
                return self._err(404, "run folder not found (output/<folder> only)")
            return self._json({"dir": _rel(p.resolve()), "progress": read_progress(p.resolve())})
        if path == "/api/outputs":
            return self._json({"outputs": list_outputs()})
        if path == "/api/study_run":
            r = study_run(q.get("path"))
            return self._json(r) if r else self._err(404, "run not found (output/<run>/cases/<case> only)")
        if path == "/api/study_case":
            r = study_case(q.get("path"))
            return self._err(404, r["error"]) if "error" in r else self._json(r)
        if path == "/api/file":
            p = safe_output_file(q.get("path"), download=True)
            if p is None:
                return self._err(404, "file not found or not allowed (output/** result, figure and load/export files only)")
            sfx = p.suffix.lower()
            if sfx in FILE_EXT or (sfx in TEXT_DOWNLOAD and not q.get("download")):
                ctype = MIME.get(sfx) or MIME[".txt"] if sfx in FILE_EXT else MIME[".txt"]
                extra = {"Content-Disposition": f'attachment; filename="{p.name}"'} if q.get("download") else None
                return self._send(200, p.read_bytes(), ctype, extra)
            return self._send(200, p.read_bytes(), "application/octet-stream",
                              {"Content-Disposition": f'attachment; filename="{p.name}"'})
        if path == "/api/result":
            p = safe_output_file(q.get("path"))
            if p is None or p.suffix.lower() != ".txt":
                return self._err(404, "result file not found or not allowed (output/**/*.txt only)")
            return self._json(read_result(p))
        if path == "/api/health":
            return self._json({"ok": True, "root": str(ROOT), "python": sys.version.split()[0]})
        return self._err(404, "unknown endpoint")

    def _static(self, path: str):
        rel = path.lstrip("/") or "index.html"
        p = WEB / rel
        if not _inside(p, WEB) or not p.is_file():
            if "." not in Path(rel).name:
                p = WEB / "index.html"
            else:
                return self._err(404, "not found")
        ctype = MIME.get(p.suffix.lower()) or mimetypes.guess_type(p.name)[0] or "application/octet-stream"
        self._send(200, p.read_bytes(), ctype)


def _studio_on(port: int):
    """What answers on the port: None (free), the root folder of a running FLAAP Studio, or "" (another program)."""
    import socket
    import urllib.request
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        s.settimeout(1.0)
        if s.connect_ex(("127.0.0.1", port)) != 0:
            return None
    try:
        with urllib.request.urlopen(f"http://127.0.0.1:{port}/api/health", timeout=5) as r:
            return str(json.loads(r.read().decode("utf-8")).get("root") or "")
    except Exception:  # noqa: BLE001 - not a Studio (or one too busy to answer)
        return ""


class StudioServer(ThreadingHTTPServer):
    """A page asks for a dozen files at once.  While a preview computes, the server is slow to accept them, and with
    the usual queue of 5 Windows refuses the rest (an empty page or panel)."""
    request_queue_size = 128


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="FLAAP Studio local GUI server")
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--no-browser", action="store_true")
    ap.add_argument("--verbose", action="store_true", help="log every HTTP request")
    a = ap.parse_args(argv)
    url = f"http://127.0.0.1:{a.port}/"
    # Windows lets a second server take a port that is in use (SO_REUSEADDR): both then answer in turn.
    running = _studio_on(a.port)
    if running is not None:
        print(f"FLAAP Studio already runs on {url} (root {running}). Open that page, or start another one on a free "
              f"port: --port {a.port + 1}" if running else
              f"Port {a.port} is used by another program. Start Studio on a free port: --port {a.port + 1}", flush=True)
        if running and not a.no_browser:
            webbrowser.open(url)
        return 0 if running else 1
    srv = StudioServer(("127.0.0.1", a.port), Handler)
    srv.daemon_threads = True
    srv.verbose = a.verbose
    print(f"FLAAP Studio on {url}  (root {ROOT})  - Ctrl+C to stop", flush=True)
    if not a.no_browser:
        threading.Timer(0.6, lambda: webbrowser.open(url)).start()
    threading.Thread(target=_warm_outputs, daemon=True).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        for j in JOBS.values():
            if j.proc and j.proc.poll() is None:
                j.proc.terminate()
        srv.server_close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
