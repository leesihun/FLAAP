"""Keys, mode use and validation of ``model modal``, modes ``correlation`` (test modes against the FE modes: MAC,
pairs, frequency errors) and ``update`` (fit model parameters to the measured frequencies).  Numerics in
:mod:`flaap.gvt`, route in :mod:`flaap.launcher.gvt_routes`.

The two structure keys that carry the result into every other analysis, ``measured_frequencies`` and
``fe_factors``, live in :mod:`flaap.launcher.specs` (``STRUCTURE_KEYS``); this module validates them too.
"""
from __future__ import annotations

import dataclasses
import math
from pathlib import Path

from ..gvt import DECK_FACTORS, parse_factor_name
from . import words_spec as W
from .diagnostics import Severity
from .import_spec import IMPORT_EXTS

_BEAM = ("beam_ei", "beam_gj", "beam_mass", "beam_inertia", "beam_ea", "beam_cg")
_FE = ("young", "thickness", "material_density", "poisson")
# structure -> config keys that model updating may change; a Nastran deck takes the factors of flaap.gvt.DECK_FACTORS
UPDATE_KEYS: dict[str, tuple[str, ...]] = {"beam": _BEAM, "plate": _FE + ("clamp_spring",), "gmsh": _FE, "stl": _FE,
                                           "geometry": _FE}
UPDATE_STRUCTURES = tuple(UPDATE_KEYS) + ("nastran",)
_DECK_EXT = (".bdf", ".dat", ".nas")

GVT_KEYS: dict[str, tuple[str, str]] = {
    "test_modes_file": ("File with the measured modes: universal file .unv / .uff of the test system, FLAAP "
                        "modes.txt, Nastran .pch / .op2, Abaqus .dat or ZAERO .fre. Needs the test points, the "
                        "frequencies and the shapes.", "path"),
    "test_modes_select": ("Numbers of the test modes to use, counted from 1 in the order of the file (default: all).",
                          "list"),
    "test_length_scale": ("Metres per length unit of the test file, e.g. 0.001 for mm (default: the unit written in "
                          "the file, else metres).", "float"),
    "test_rotate": ("Turns the test geometry into the axes of the model: axis, degrees, e.g. 'z, 90'; pairs may be "
                    "chained. The measured motion turns with it.", "list"),
    "test_translate": ("Shifts the test geometry by dx, dy, dz [m], after the rotation.", "vec"),
    "test_max_distance": ("Largest allowed distance [m] between a test point and the nearest node of the model; the "
                          "run stops when a point is farther away (default: no limit, only a warning).", "float"),
    "min_mac": ("Smallest shape agreement (MAC, 0 to 1) at which a test mode and a computed mode count as the same "
                "mode.", "float"),
    "mac_dofs": ("Directions in the MAC: measured (default: every direction the test file has; rotations too when "
                 "it carries rx, ry, rz and the model has them, weighted by the size of the test geometry) or "
                 "translations.", "str"),
    "degenerate_tol": ("Relative frequency spread below which test modes (and model modes) form a group of equal "
                       "frequency; such groups are paired as subspaces (principal angles), any basis of the group "
                       "being a valid set of modes. 0 turns it off.", "float"),
}
UPDATE_ONLY: dict[str, tuple[str, str]] = {
    "update_parameters": ("What may be changed to fit the test. Beam: beam_ei, beam_gj, beam_mass, beam_inertia, "
                          "beam_ea, beam_cg. Plate or meshed geometry: young, thickness, material_density, poisson "
                          "(plate also clamp_spring). Nastran deck: kind:number, e.g. E:1 (material stiffness), T:3 "
                          "(shell thickness), K:20 (spring); kinds " + ", ".join(DECK_FACTORS) + ". Use fewer "
                          "parameters than measured modes.", "list"),
    "update_max_change": ("Largest change of a parameter as a fraction: 0.5 allows values between 1/1.5 and 1.5 times "
                          "the start value.", "float"),
    "update_mac_weight": ("Weight of the mode-shape agreement beside the frequency errors. 0 fits the frequencies "
                          "only.", "float"),
    "update_regularization": ("How strongly the fit holds on to the start values. 0.01 treats a parameter change of "
                              "100 % like a frequency error of 1 %; raise it when the values run away.", "float"),
}
MODES = ("correlation", "update")
GVT_MODE_KEYS = {**{k: MODES for k in GVT_KEYS}, **{k: ("update",) for k in UPDATE_ONLY},
                 "measured_frequencies": ("analysis", "update")}
GVT_DEFAULTS = {"min_mac": 0.5, "update_max_change": 0.5, "update_mac_weight": 0.0, "update_regularization": 0.01,
                "mac_dofs": "measured", "degenerate_tol": 1e-4}
W.CHOICE_DESC.setdefault("mac_dofs", {
    "measured": "Every direction the test file has, rotations included when the file and the model have them.",
    "translations": "Translations only (the classic test MAC).",
})

W.FIELD_LABELS.update({
    "measured_frequencies": "Measured frequencies", "fe_factors": "Factors on deck properties",
    "test_modes_file": "Test modes file", "test_modes_select": "Test modes to use",
    "test_length_scale": "Length unit of the test file", "test_rotate": "Rotate the test geometry",
    "test_translate": "Shift the test geometry", "test_max_distance": "Largest distance to the model",
    "min_mac": "Smallest MAC of a pair", "mac_dofs": "Directions in the MAC",
    "degenerate_tol": "Equal-frequency group tolerance", "update_parameters": "Parameters to fit",
    "update_max_change": "Largest change of a parameter", "update_mac_weight": "Weight of the mode shapes",
    "update_regularization": "Hold on to the start values",
})
W.KEY_SYNTAX.update({
    "measured_frequencies": "measured_frequencies 1, 9.60, 2, 38.17   # mode, Hz, mode, Hz, ...",
    "fe_factors": "fe_factors E:1, 1.05, T:3, 0.97", "test_modes_file": "test_modes_file gvt.unv",
    "test_modes_select": "test_modes_select 1, 2, 4", "test_length_scale": "test_length_scale 0.001   # mm",
    "test_rotate": "test_rotate z, 90", "test_translate": "test_translate 0, 1.5, 0",
    "test_max_distance": "test_max_distance 0.05", "min_mac": "min_mac 0.5", "mac_dofs": "mac_dofs measured",
    "degenerate_tol": "degenerate_tol 1e-4",
    "update_parameters": "update_parameters beam_ei, beam_gj", "update_max_change": "update_max_change 0.5",
    "update_mac_weight": "update_mac_weight 0.1", "update_regularization": "update_regularization 0.01",
})
W.KEY_GROUP.update({**{k: "Ground vibration test" for k in GVT_KEYS}, **{k: "Model updating" for k in UPDATE_ONLY}})


def _f(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def as_list(x) -> list:
    if x is None or x == "" or x == "none":
        return []
    return list(x) if isinstance(x, (list, tuple)) else [x]


def test_format(path) -> str | None:
    """Reader (structure name of the importers) for a test file, by its ending."""
    ext = Path(str(path)).suffix.lower()
    if ext == ".txt":
        return "modal_txt"
    return next((s for s, e in IMPORT_EXTS.items() if ext in e), None)


def is_deck(vals) -> bool:
    return str(vals.get("structure", "")).lower() == "nastran" and \
        str(vals.get("structure_file", "")).lower().endswith(_DECK_EXT)


def structure_rules(pc, vals, rep) -> None:
    """``measured_frequencies`` and ``fe_factors`` of every route."""
    def add(code, msg, key, hint=None, sev=Severity.ERROR):
        rep.add(code, sev, msg, field_name=key, location=pc.location(key), hint=hint or W.KEY_SYNTAX.get(key))

    from ..errors import InputError
    from . import builder as B
    for key, read in (("measured_frequencies", B.measured_frequencies), ("fe_factors", B.fe_factors)):
        if key not in pc.values:
            continue
        try:
            got = read(vals)
        except InputError as exc:
            add("CFG-VALUE-005", exc.message, key, exc.hint)
            continue
        if key == "fe_factors" and got:
            for name, fac in got.items():
                if parse_factor_name(name) is None:
                    add("CFG-VALUE-005", f"{W.label(key)}: {name} is not a deck property. Write kind:number with one of "
                        f"the kinds {', '.join(DECK_FACTORS)}.", key)
                elif not (math.isfinite(fac) and fac > 0):
                    add("CFG-RANGE-012", f"{W.label(key)}: the factor of {name} must be above 0.", key)
            if str(vals.get("structure", "")).lower() == "nastran" and not is_deck(vals):
                add("CFG-CONFLICT-002", f"{W.label(key)} needs the bulk or run deck of the model (.bdf, .dat, .nas): "
                    "an .f06 holds finished modes that cannot be solved again.", key,
                    hint="structure_file wing.bdf")
        if key == "measured_frequencies" and got and vals.get("experimental_frequencies") is True:
            add("CFG-CONFLICT-002", f"{W.label(key)} and {W.label('experimental_frequencies')} are both set: the "
                "listed values win for their modes.", key, sev=Severity.WARNING)


def gvt_rules(pc, vals, rep) -> None:
    """Preflight of the modes ``correlation`` and ``update``."""
    mode = vals.get("mode")
    if vals.get("model") != "modal" or mode not in MODES:
        return

    def add(code, msg, key, hint=None, sev=Severity.ERROR):
        rep.add(code, sev, msg, field_name=key, location=pc.location(key), hint=hint or W.KEY_SYNTAX.get(key))

    src = vals.get("test_modes_file")
    if src:
        p = Path(str(src))
        p = p if p.is_absolute() else pc.base_dir / p
        if test_format(p) is None:
            add("CFG-VALUE-001", f"{W.label('test_modes_file')}: the ending {p.suffix or '(none)'} is not known. "
                "Readable: .unv, .uff, .txt (FLAAP modes.txt), .pch, .op2, .dat (Abaqus), .fre.", "test_modes_file")
        elif not p.is_file():
            add("CFG-PATH-001", f"{W.label('test_modes_file')} does not exist: {p}", "test_modes_file")
        elif p.stat().st_size < 2e7:                       # a larger file is read once, in the run
            from ..errors import InputError
            from .gvt_routes import load_test
            try:
                load_test(vals, pc.base_dir, log=lambda *a: None)
            except InputError as exc:
                add("CFG-IMPORT-001", str(exc), exc.field_name or "test_modes_file", hint=exc.hint)
            except ValueError as exc:
                if "struct_" not in str(exc):             # test_rotate / test_translate are reported below
                    add("CFG-IMPORT-001", str(exc), "test_modes_file")
    elif mode == "correlation":
        add("CFG-REQ-002", "The comparison with a ground vibration test needs the file with the measured modes.",
            "test_modes_file")
    elif not as_list(vals.get("measured_frequencies")):
        add("CFG-REQ-002", "Model updating needs a target: the file with the measured modes, or measured frequencies.",
            "test_modes_file", hint="test_modes_file gvt.unv   # or: measured_frequencies 1, 9.60, 2, 38.17")
    if src and mode == "update" and as_list(vals.get("measured_frequencies")):
        add("CFG-CONFLICT-002", "Give the test modes file or measured frequencies as the target, not both.",
            "measured_frequencies", hint="Remove measured_frequencies")
    m = _f(vals.get("min_mac"))
    if m is not None and not 0 <= m <= 1:
        add("CFG-RANGE-012", f"{W.label('min_mac')} {m:g} is out of range: it must be between 0 and 1.", "min_mac")
    md = str(vals.get("mac_dofs", "measured"))
    if md not in W.values("mac_dofs"):
        add("CFG-VALUE-001", W.choice_message("mac_dofs", md), "mac_dofs")
    dt = _f(vals.get("degenerate_tol")) if vals.get("degenerate_tol") is not None else None
    if dt is not None and not 0 <= dt < 0.1:
        add("CFG-RANGE-012", f"{W.label('degenerate_tol')} {dt:g} is out of range: 0 (off) up to 0.1.", "degenerate_tol")
    for k, strict in (("test_length_scale", True), ("test_max_distance", True), ("update_max_change", True),
                      ("update_mac_weight", False), ("update_regularization", False)):
        x = _f(vals.get(k)) if vals.get(k) is not None else None
        if x is not None and (x < 0 or (strict and x == 0)):
            add("CFG-RANGE-012", f"{W.label(k)} {x:g} is out of range: it must be {'above 0' if strict else '0 or larger'}"
                ".", k)
    sel = as_list(vals.get("test_modes_select"))
    if any(_f(x) is None or _f(x) < 1 or _f(x) != int(_f(x)) for x in sel):
        add("CFG-VALUE-005", f"{W.label('test_modes_select')}: give whole mode numbers from 1.", "test_modes_select")
    try:
        from ..structures.transform import transform_from_values
        transform_from_values({"struct_rotate": vals.get("test_rotate"), "struct_translate": vals.get("test_translate")})
    except ValueError as exc:
        bad = "test_translate" if "struct_translate" in str(exc) else "test_rotate"
        add("CFG-VALUE-005", str(exc).replace("struct_", "test_"), bad)
    if mode != "update":
        return
    s = str(vals.get("structure", "goland")).lower()
    names = [str(x) for x in as_list(vals.get("update_parameters"))]
    if s not in UPDATE_STRUCTURES or (s == "nastran" and not is_deck(vals)):
        add("CFG-ROUTE-003", "Model updating needs a structure that FLAAP solves from its properties: a beam, a plate, a "
            "meshed geometry or a Nastran bulk / run deck (.bdf, .dat, .nas). This structure has fixed modes; use "
            "measured frequencies instead.", "structure", hint="structure beam")
        return
    if not names:
        add("CFG-REQ-002", "Model updating needs at least one parameter to fit.", "update_parameters",
            hint="update_parameters E:1" if s == "nastran" else f"update_parameters {', '.join(UPDATE_KEYS[s][:2])}")
    if len({n.upper() for n in names}) < len(names):
        add("CFG-VALUE-005", f"{W.label('update_parameters')}: every parameter may appear once.", "update_parameters")
    for n in names:
        if s == "nastran":
            if parse_factor_name(n) is None:
                add("CFG-VALUE-001", f"{W.label('update_parameters')}: {n} is not a property of a Nastran deck. Write "
                    f"kind:number with one of the kinds {', '.join(DECK_FACTORS)}.", "update_parameters",
                    hint="update_parameters E:1, T:3")
        elif n.lower() not in UPDATE_KEYS[s]:
            add("CFG-VALUE-001", f"{W.label('update_parameters')}: {n} cannot be fitted for this structure. Possible: "
                f"{', '.join(UPDATE_KEYS[s])}.", "update_parameters", hint=f"update_parameters {UPDATE_KEYS[s][0]}")
        elif n.lower() == "clamp_spring" and _f(vals.get("clamp_spring")) is None:
            add("CFG-REQ-002", "Fitting the root spring needs a start value.", "clamp_spring", hint="clamp_spring 1e4")


def register(routes: dict) -> None:
    """Add the modes to the modal route and the structure rules to every route that builds a structure."""
    for name, spec in list(routes.items()):
        if "measured_frequencies" in spec.known_keys and structure_rules not in spec.validators:
            routes[name] = dataclasses.replace(spec, validators=tuple(spec.validators) + (structure_rules,))
    spec = routes["modal"]
    if "correlation" in spec.modes:
        return
    modes = dict(spec.modes)
    modes["correlation"] = ("ground vibration test against the model: MAC matrix, mode pairs, frequency errors, "
                            "agreement per test point")
    modes["update"] = ("model updating: fit stiffness, mass or thickness parameters to the measured frequencies "
                       "(least squares, modes followed by their MAC)")
    ess = dict(spec.essential)
    common = ("structure", "structure_file", "nmodes", "test_modes_file")
    ess["correlation"] = common + ("test_length_scale", "test_rotate", "test_translate", "min_mac")
    ess["update"] = common + ("measured_frequencies", "update_parameters", "update_max_change")
    mk = dict(spec.mode_keys)
    mk.update(GVT_MODE_KEYS)
    routes["modal"] = dataclasses.replace(
        spec, modes=modes, key_groups=tuple(spec.key_groups) + (GVT_KEYS, UPDATE_ONLY),
        defaults={**spec.defaults, **GVT_DEFAULTS}, validators=tuple(spec.validators) + (gvt_rules,),
        mode_keys=mk, essential=ess)
