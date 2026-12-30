"""Launcher side of the modal-data importers: ``structure unv | nastran_pch | nastran_op2 | abaqus | modal_txt |
zaero_fre``.

Keys, the structure lists the generic hooks in :mod:`flaap.launcher.specs` / :mod:`flaap.launcher.builder` extend,
the preflight validator :func:`import_rules` (file present, extension, modes found, unit system, coordinate
systems, generalized masses, ``nmodes``) and :func:`build_import` (reader call with the config's units).

Readers: :mod:`flaap.io.unv`, :mod:`flaap.io.nastran_pch`, :mod:`flaap.io.nastran_op2`, :mod:`flaap.io.abaqus`,
:mod:`flaap.io.modal_txt`, :mod:`flaap.io.zaero_fre` (shared rules in :mod:`flaap.io.modal_import`).
"""
from __future__ import annotations

import importlib.util
import os
from pathlib import Path

from .diagnostics import Severity
from . import words_spec as W

IMPORT_STRUCTURES = ("unv", "nastran_pch", "nastran_op2", "abaqus", "modal_txt", "zaero_fre")
# formats that carry their unit system (UNV dataset 164, modes.txt 'units' line): units / length_scale /
# mass_scale in the config override the file; the others are read in the config's units (default SI)
FILE_UNITS = ("unv", "modal_txt")
IMPORT_EXTS = {"unv": (".unv", ".uff", ".uf"), "nastran_pch": (".pch", ".punch"), "nastran_op2": (".op2",),
               "abaqus": (".dat",), "modal_txt": (".txt",), "zaero_fre": (".fre",)}
_FILE_DESC = {"unv": "an I-DEAS universal file (.unv / .uff)",
              "nastran_pch": "a Nastran punch file (.pch) with DISPLACEMENT(PUNCH) eigenvectors",
              "nastran_op2": "a Nastran OP2 (.op2) of a SOL 103 run",
              "abaqus": "the Abaqus .dat of a *FREQUENCY step with *NODE PRINT eigenvectors",
              "modal_txt": "a FLAAP modes.txt (output of model modal)",
              "zaero_fre": "a ZAERO free-format modal file (.fre, ASSIGN FEM=..., FORM=FREE)"}
_BULK_EXTS = {"nastran_pch": (".bdf", ".dat", ".nas", ".bulk", ".blk", ".fem", ".nastran", ".f06"),
              "nastran_op2": (".bdf", ".dat", ".nas", ".bulk", ".blk", ".fem", ".nastran", ".f06"),
              "abaqus": (".inp",)}

IMPORT_KEYS: dict[str, tuple[str, str]] = {
    "modal_mass": ("unv / nastran_pch / nastran_op2 / abaqus / modal_txt / zaero_fre: generalized masses in the file's units: "
                   "m1, m2, ... (one per mode read) | unit (the shapes are mass-normalised) | file (default: the "
                   "values of the file - UNV dataset 55/2414, f06 table or OP2 LAMA, Abaqus GENERALIZED MASS, "
                   "modes.txt gen_mass, .fre gen_mass - else 1 with a warning)", "any"),
    "elastic_min_hz": ("unv / nastran_pch / nastran_op2 / abaqus / modal_txt / zaero_fre: modes below this frequency [Hz] are "
                       "rigid-body modes (dropped unless rigid_modes true; default 0.001)", "float"),
    "unv_cs_matrix": ("unv: convention of the 3 x 3 matrices of dataset 2420 displacement coordinate systems: rows "
                      "(rows = local x, y, z axes in global coordinates) | columns (the transpose); needed only "
                      "when nodes with data use a rotated system", "str"),
    "mass_matrix_file": ("imported modes (nastran .f06, nastran_pch, nastran_op2, abaqus, unv, modal_txt, zaero_fre): "
                         "structural mass matrix of the run that gave the modes, for the inertia part of the station "
                         "loads (net loads): Nastran OUTPUT4 (formatted or binary, dense or sparse) with MGG (g-set, "
                         "six rows per GRID in ascending id, one per SPOINT) or MGH = MGG x modes, DMIG cards, or lines "
                         "'node dof node dof value' (Abaqus *MATRIX OUTPUT). Units as the structure file", "path"),
    "mass_matrix_name": ("mass_matrix_file with several matrices: name of the one to use (default MGG, SMGG, AMGG, "
                         "then MGH, SMGH, AMGH, else the only one)", "str"),
    "modal_matrices_file": ("imported modes (nastran .f06, nastran_pch, nastran_op2, abaqus, unv, modal_txt, zaero_fre): "
                            "generalized matrices in the coordinates of the modes of the structure file: Nastran OUTPUT4 "
                            "(formatted or binary) or DMI cards with SMHH / MHH (mass), SKHH / KHH (stiffness), SBHH / BHH "
                            "(viscous damping), each optional; one row and column per mode. They replace the generalized "
                            "masses and frequencies of the structure file; coupled matrices are solved for their own modes. "
                            "Units as the structure file", "path"),
    "mode_stress_file": ("imported modes (nastran .f06, nastran_pch, nastran_op2, abaqus, unv, modal_txt, zaero_fre): "
                         "element stresses of each mode from the program that gave the modes, for element_stress and for "
                         "element results in trim_constraints / trim_load_weights: a Nastran .f06 of the modal run with "
                         "STRESS(PRINT) / FORCE(PRINT), DMI cards (rows = modes, one column per stress), or a text table "
                         "'name type value of mode 1, 2, ...' (type stress, force, moment, flow, none). The stresses of the "
                         "modes are added up with the modal coordinates. Units as the structure file", "path"),
    "op2_backend": ("nastran_op2: auto (native reader, pyNastran for variants it does not read, when installed; "
                    "default) | native | pynastran", "str"),
}
# structure keys read by the importers (merged into specs.KEY_STRUCTURES)
IMPORT_KEY_STRUCTURES: dict[str, tuple[str, ...]] = {
    "bulk_file": ("nastran_pch", "nastran_op2", "abaqus"),
    "frequency_file": ("nastran_pch", "nastran_op2"),
    "subcase": ("nastran_pch", "nastran_op2"),
    "units": IMPORT_STRUCTURES,
    "rigid_modes": IMPORT_STRUCTURES,
    "modal_mass": IMPORT_STRUCTURES,
    "elastic_min_hz": IMPORT_STRUCTURES,
    "mass_matrix_file": ("nastran",) + IMPORT_STRUCTURES,
    "mass_matrix_name": ("nastran",) + IMPORT_STRUCTURES,
    "modal_matrices_file": ("nastran",) + IMPORT_STRUCTURES,
    "mode_stress_file": ("nastran",) + IMPORT_STRUCTURES,
    "unv_cs_matrix": ("unv",),
    "op2_backend": ("nastran_op2",),
}
# formats without a unit system: CFG-UNITS-001 when neither units nor length_scale / mass_scale is given
IMPORT_UNITS_ASKED = {"nastran_pch": "Nastran punch file: the file and its bulk data carry no unit system",
                      "nastran_op2": "Nastran OP2 file: the file carries no unit system",
                      "abaqus": "Abaqus: the job output carries no unit system",
                      "zaero_fre": "ZAERO .fre: the file carries no unit system (FMLUNIT / FMMUNIT of the deck's AEROZ card; FMLUNIT IN with FMMUNIT SLIN is units in_lbf_s)"}
_HINTS = {"unv": "structure_file modes.unv",
          "nastran_pch": "structure_file run.pch   (+ bulk_file run.bdf when no run.bdf / run.dat is next to it)",
          "nastran_op2": "structure_file run.op2",
          "abaqus": "structure_file job.dat   (+ bulk_file job.inp when no job.inp is next to it)",
          "modal_txt": "structure_file ../output/modal_case/modes.txt",
          "zaero_fre": "structure_file modes.fre"}
def _rd(s: str) -> str:
    """Reader name of an imported structure for a message (``abaqus`` -> "Abaqus")."""
    from .structure_probe import READERS
    return READERS[s][0] if s in READERS else s


_PROBE_LIMIT = 400 << 20          # larger files are only checked at run time


def _path(pc, vals, key) -> Path:
    p = Path(str(vals[key]))
    return p if p.is_absolute() else pc.base_dir / p


def _probe(s: str, src: Path, vals) -> dict:
    if s == "unv":
        from ..io.unv import probe_unv
        cs = vals.get("unv_cs_matrix")
        return probe_unv(str(src), cs_matrix=None if cs is None else str(cs).lower())
    if s == "nastran_pch":
        from ..io.nastran_pch import probe_pch
        return probe_pch(str(src))
    if s == "nastran_op2":
        from ..io.nastran_op2 import probe_op2
        return probe_op2(str(src))
    if s == "abaqus":
        from ..io.abaqus import probe_abaqus
        return probe_abaqus(str(src))
    if s == "zaero_fre":
        from ..io.zaero_fre import probe_zaero_fre
        return probe_zaero_fre(str(src))
    from ..io.modal_txt import probe_modal_txt
    return probe_modal_txt(str(src))


def _has_pynastran() -> bool:
    return importlib.util.find_spec("pyNastran") is not None


LOAD_ROUTES = ("trim", "maneuver", "gust", "transient", "ase")


def register(routes) -> None:
    """The mass matrix and the mode stresses of imported modes serve the structural loads and element stresses only:
    the other routes do not read them (CFG-KEY-003; Studio hides them there)."""
    for name, spec in routes.items():
        if name in LOAD_ROUTES:
            continue
        for k in ("mass_matrix_file", "mass_matrix_name", "mode_stress_file"):
            if k in spec.known_keys:
                spec.mode_keys.setdefault(k, ())


def mass_matrix_rules(pc, vals, rep):
    """``mass_matrix_file`` / ``mass_matrix_name``: CFG-MASS-001 ... 003 (from ``specs._structure_rules``)."""
    k, k2 = "mass_matrix_file", "mass_matrix_name"
    if k not in pc.values:
        if k2 in pc.values:
            rep.add("CFG-MASS-003", Severity.WARNING, f"{W.label(k2)} has no effect without {W.label(k)}.",
                    field_name=k2, location=pc.location(k2))
        return
    s = vals.get("structure")
    if s not in IMPORT_KEY_STRUCTURES[k]:
        return                                            # CFG-KEY-* of the structure lists
    if s == "nastran" and not str(vals.get("structure_file", "")).lower().endswith(".f06"):
        rep.add("CFG-MASS-001", Severity.WARNING,
                f"{W.label(k)} is not used: FLAAP builds the finite-element model of a Nastran deck itself and has its "
                "mass matrix.", field_name=k, location=pc.location(k), hint=f"remove {k}")
        return
    if not _path(pc, vals, k).is_file():
        rep.add("CFG-MASS-002", Severity.ERROR, f"{W.label(k)} not found: {_path(pc, vals, k)}.", field_name=k,
                location=pc.location(k))


def modal_matrices_rules(pc, vals, rep):
    """``modal_matrices_file``: CFG-MASS-004, 005 (from ``specs._structure_rules``)."""
    k = "modal_matrices_file"
    if k not in pc.values or vals.get("structure") not in IMPORT_KEY_STRUCTURES[k]:
        return
    if vals.get("structure") == "nastran" and not str(vals.get("structure_file", "")).lower().endswith(".f06"):
        rep.add("CFG-MASS-004", Severity.WARNING,
                f"{W.label(k)} is not used: FLAAP builds the finite-element model of a Nastran deck itself and solves for its "
                "modes.", field_name=k, location=pc.location(k), hint=f"remove {k}")
    elif not _path(pc, vals, k).is_file():
        rep.add("CFG-MASS-005", Severity.ERROR, f"{W.label(k)} not found: {_path(pc, vals, k)}.", field_name=k,
                location=pc.location(k))


def import_modal_data(v: dict, base: Path, mm, extra: dict, log=print):
    """What the files next to the structure file add to the imported modes: generalized matrices, mass matrix, element
    stresses.  Returns the modal model (new modes when the generalized matrices couple those of the file)."""
    extra["file_modal"] = mm                                    # modes as read: gaf_replace_file is written for them
    import_mass(v, base, mm, extra, log)                        # both by the modes of the file
    import_mode_stress(v, base, mm, extra, log)
    if v.get("modal_matrices_file"):
        from ..io.modal_matrices import apply_modal_matrices
        p = Path(str(v["modal_matrices_file"]))
        ls, ms = getattr(mm, "file_scales", (1.0, 1.0))
        mm = apply_modal_matrices(p if p.is_absolute() else base / p, mm, length_scale=ls, mass_scale=ms, log=log)
        extra["structure_summary"] = {**extra.get("structure_summary", {}), "modal_matrices": mm.matrix_note}
    return mm


def import_mass(v: dict, base: Path, mm, extra: dict, log=print):
    """``extra["imported_mass"]`` (:class:`flaap.io.mass_matrix.ImportedMass`) from ``mass_matrix_file``."""
    if not v.get("mass_matrix_file"):
        return
    from ..io.mass_matrix import imported_mass
    p = Path(str(v["mass_matrix_file"]))
    ls, ms = getattr(mm, "file_scales", (1.0, 1.0))
    im = imported_mass(p if p.is_absolute() else base / p, mm, name=v.get("mass_matrix_name"), length_scale=ls,
                       mass_scale=ms, source=getattr(mm, "grid_source", None), log=log)
    extra["imported_mass"] = im
    extra["structure_summary"] = {**extra.get("structure_summary", {}), "mass_matrix": im.source,
                                  **({} if im.mass is None else {"mass_matrix_mass_kg": im.mass}),
                                  "mass_matrix_modal_error": im.residual}


def modal_stresses(vals) -> bool:
    """True when the case takes the element stresses of its imported modes from ``mode_stress_file``."""
    s = vals.get("structure")
    return bool(vals.get("mode_stress_file")) and s in IMPORT_KEY_STRUCTURES["mode_stress_file"] and (
        s != "nastran" or str(vals.get("structure_file", "")).lower().endswith(".f06"))


def mode_stress_rules(pc, vals, rep):
    """``mode_stress_file``: CFG-STRESS-004 ... 006 (from ``specs._structure_rules``)."""
    k = "mode_stress_file"
    if k not in pc.values or vals.get("structure") not in IMPORT_KEY_STRUCTURES[k]:
        return
    if not modal_stresses(vals):
        rep.add("CFG-STRESS-004", Severity.WARNING,
                f"{W.label(k)} is not used: FLAAP builds the finite-element model of a Nastran deck itself and solves for its "
                "stresses.", field_name=k, location=pc.location(k), hint=f"remove {k}")
    elif not _path(pc, vals, k).is_file():
        rep.add("CFG-STRESS-005", Severity.ERROR, f"{W.label(k)} not found: {_path(pc, vals, k)}.", field_name=k,
                location=pc.location(k))
    elif not vals.get("element_stress") and vals.get("model") in ("gust", "maneuver", "transient", "ase", "trim"):
        from .trim_ext_spec import element_labels
        if not element_labels(vals):
            rep.add("CFG-STRESS-006", Severity.NOTICE, f"{W.label(k)} is read, but no stresses are written: "
                    f"{W.label('element_stress')} is off.", field_name="element_stress", location=pc.location(k),
                    hint="element_stress true")


def import_mode_stress(v: dict, base: Path, mm, extra: dict, log=print):
    """``extra["mode_stress"]`` (:class:`flaap.io.mode_stress.ModeStress`) from ``mode_stress_file``."""
    if not v.get("mode_stress_file"):
        return
    from ..io.mode_stress import read_mode_stress
    p = Path(str(v["mode_stress_file"]))
    ls, ms = getattr(mm, "file_scales", (1.0, 1.0))
    st = read_mode_stress(p if p.is_absolute() else base / p, mm, length_scale=ls, mass_scale=ms,
                          source=getattr(mm, "grid_source", None),
                          subcase=int(v["subcase"]) if v.get("subcase") is not None else None, log=log)
    extra["mode_stress"] = st
    extra["structure_summary"] = {**extra.get("structure_summary", {}), "mode_stresses": st.source}


def import_rules(pc, vals, rep):
    """Preflight of the imported structures (called from ``specs._structure_rules``)."""
    s = vals.get("structure")
    if s not in IMPORT_STRUCTURES:
        return
    model = vals.get("model")
    if model != "modal" and not any(k.startswith("surface") and k[7:].isdigit() for k in vals):
        rep.add("CFG-DEFAULT-004", Severity.NOTICE,
                f"No surface1 given: the aero planform is generated from the structural nodes of the {s} model "
                "(leading / trailing edge envelope, y >= 0 half for a symmetric run). Check it in the geometry plot, "
                "or give surface1 ... explicitly.",
                field_name="surface1", hint="surface1 wing, 0, 0, 0, 1.0, 0.2, 5.0, 0, 0.6, 8, 12")
    if model != "modal" and "bref" not in vals:
        rep.add("CFG-DEFAULT-005", Severity.NOTICE, "No bref: the reference semi-chord is MAC / 2 of the aero surfaces.",
                field_name="bref", hint="bref 0.5   # semi-chord in metres")
    for k, ok in (("unv_cs_matrix", ("rows", "columns")), ("op2_backend", ("auto", "native", "pynastran"))):
        if k in vals and str(vals[k]).lower() not in ok:
            rep.add("CFG-VALUE-001", Severity.ERROR, W.choice_message(k, vals[k], ok),
                    field_name=k, location=pc.location(k), hint=f"{k} {ok[0]}")
    if str(vals.get("op2_backend", "auto")).lower() == "pynastran" and s == "nastran_op2" and not _has_pynastran():
        rep.add("CFG-DEP-001", Severity.ERROR, "op2_backend pynastran needs the pyNastran package.",
                field_name="op2_backend", location=pc.location("op2_backend"),
                hint="pip install pyNastran, or op2_backend native")
    mm_val = vals.get("modal_mass")
    if mm_val is not None:
        items = mm_val if isinstance(mm_val, list) else [mm_val]
        words = [str(x).lower() for x in items if isinstance(x, str)]
        nums = [x for x in items if isinstance(x, (int, float)) and not isinstance(x, bool)]
        if (words and (len(items) != 1 or words[0] not in ("unit", "file"))) or any(x <= 0 for x in nums):
            rep.add("CFG-VALUE-001", Severity.ERROR,
                    f"modal_mass {mm_val!r}: give positive numbers (one per mode, file units), unit or file.",
                    field_name="modal_mass", location=pc.location("modal_mass"),
                    hint="modal_mass unit   # shapes normalised to phi^T M phi = 1")
    if "elastic_min_hz" in vals and isinstance(vals["elastic_min_hz"], (int, float)) and vals["elastic_min_hz"] < 0:
        rep.add("CFG-VALUE-002", Severity.ERROR, "elastic_min_hz must be >= 0.", field_name="elastic_min_hz",
                location=pc.location("elastic_min_hz"))
    if "structure_file" not in vals:
        rep.add("CFG-REQ-002", Severity.ERROR, f"structure {s} needs the {W.label('structure_file')}: {_FILE_DESC[s]}.",
                field_name="structure_file", location=pc.location("structure"), hint=_HINTS[s])
        return
    src = _path(pc, vals, "structure_file")
    for k in ("bulk_file", "frequency_file"):
        if k in vals and k in pc.values and s in IMPORT_KEY_STRUCTURES[k] and not _path(pc, vals, k).is_file():
            rep.add("CFG-PATH-001", Severity.ERROR, f"{W.label(k)} not found: {_path(pc, vals, k)}.",
                    field_name=k, location=pc.location(k))
    if "bulk_file" in vals and s in _BULK_EXTS and _path(pc, vals, "bulk_file").suffix.lower() not in _BULK_EXTS[s]:
        rep.add("CFG-VALUE-007", Severity.WARNING,
                f"{W.label('bulk_file')} of structure {s} is usually {' / '.join(_BULK_EXTS[s])}; got "
                f"{_path(pc, vals, 'bulk_file').name}.", field_name="bulk_file", location=pc.location("bulk_file"),
                hint="abaqus: the .inp of the run; nastran_pch / nastran_op2: the bulk data deck with the GRIDs")
    if not src.is_file():
        if src.exists():
            from .structure_probe import sentence
            rep.add("CFG-PATH-001", Severity.ERROR, sentence(s, src, "is a folder, not a file"),
                    field_name="structure_file", location=pc.location("structure_file"), hint=_HINTS[s])
        return                                            # a missing file is reported by _structure_rules
    ext = src.suffix.lower()
    if ext not in IMPORT_EXTS[s]:
        other = [k for k, e in IMPORT_EXTS.items() if ext in e and k != s]
        hint = (f"structure {other[0]} reads {ext} files" if other and ext != ".dat" else
                "structure nastran reads .f06 (and .bdf / .dat run decks)" if ext in (".f06", ".bdf", ".nas") else
                "structure calculix reads .frd" if ext == ".frd" else f"structure_file {_HINTS[s].split()[1]}")
        from .structure_probe import sentence
        rep.add("CFG-VALUE-007", Severity.WARNING,
                sentence(s, src, f"does not end in {' / '.join(IMPORT_EXTS[s])} (the file is read anyway)"),
                field_name="structure_file", location=pc.location("structure_file"), hint=hint)
    if src.stat().st_size > _PROBE_LIMIT:
        rep.add("CFG-DEFAULT-001", Severity.NOTICE, f"{src.name} is larger than {_PROBE_LIMIT >> 20} MB: its content "
                "is checked at run time only.", field_name="structure_file")
        return
    try:
        info = _probe(s, src, vals)
    except Exception as exc:  # noqa: BLE001 - a reader message becomes a diagnostic, never a traceback
        hint = ("op2_backend pynastran (pip install pyNastran) reads OP2 variants the native reader does not"
                if s == "nastran_op2" and not _has_pynastran() and "pyNastran" in str(exc) else
                f"check that structure_file is {_FILE_DESC[s]}")
        from ..io.modal_import import BadRowError
        from .structure_probe import sentence
        reason = str(exc).replace(f"{src}: ", "").replace(str(src), src.name).strip().rstrip(".")
        if isinstance(exc, BadRowError):
            rep.add("CFG-IMPORT-001", Severity.ERROR, f"{src.name} cannot be read: {reason}.",
                    field_name="structure_file", location=pc.location("structure_file"),
                    hint="correct that line, or export the file again if it was cut")
            return
        rep.add("CFG-IMPORT-001", Severity.ERROR, sentence(s, src, f"is not one: {reason}"),
                field_name="structure_file", location=pc.location("structure_file"), hint=hint)
        return
    why = info.get("why")
    if why or not info.get("nmodes"):
        hint = {"abaqus": "*NODE PRINT, FREQUENCY=1 with the data line U, UR inside the *FREQUENCY step",
                "nastran_pch": "DISPLACEMENT(PUNCH) = ALL (SORT1, REAL) in the SOL 103 case control",
                "nastran_op2": "DISPLACEMENT(PLOT) = ALL with PARAM,POST,-1 (or -2) in a SOL 103 run",
                "unv": "export the modes as dataset 55 or 2414 (analysis type normal / complex modes)",
                "modal_txt": "use the modes.txt written by model modal",
                "zaero_fre": "NGRID NMODE, the grid table, then per mode 'omega gen_mass' and the grid shape rows"}[s]
        from .structure_probe import sentence
        rep.add("CFG-IMPORT-001", Severity.ERROR,
                sentence(s, src, "has no modes" + (f": {str(why).replace(f'{src}: ', '').replace(str(src), src.name).rstrip('.')}"
                                                 if why else "")), field_name="structure_file",
                location=pc.location("structure_file"), hint=hint)
        return
    fmin = float(vals.get("elastic_min_hz", 1e-3))
    fz = [abs(float(x)) for x in info.get("freq_hz", [])]
    n_el = sum(1 for x in fz if x >= fmin)
    if s == "abaqus" and info.get("nvectors", 0) < info["nmodes"]:
        rep.add("CFG-IMPORT-002", Severity.WARNING, f"{_rd('abaqus')}: eigenvectors printed for {info['nvectors']} of the "
                f"{info['nmodes']} modes of {src.name}; modes without them are skipped.",
                field_name="structure_file", location=pc.location("structure_file"),
                hint="*NODE PRINT, FREQUENCY=1 prints every mode")
        n_el = min(n_el, info["nvectors"])
    nm = vals.get("nmodes")
    if isinstance(nm, int) and not isinstance(nm, bool) and nm > n_el:
        rep.add("CFG-IMPORT-002", Severity.WARNING, f"nmodes {nm}, but {src.name} has only {n_el} elastic mode(s) "
                f"(>= {fmin:g} Hz): {n_el} are used.", field_name="nmodes", location=pc.location("nmodes"),
                hint=f"nmodes {n_el}", promote_in_strict=True)
    units_given = any(k in pc.values for k in ("units", "length_scale", "mass_scale"))
    if s == "unv":
        if info.get("units_error"):
            rep.add("CFG-UNITS-001", Severity.WARNING if units_given else Severity.ERROR,
                    f"{_rd('unv')}: {info['units_error']}" + (" (overridden by the unit system you gave)" if units_given else ""),
                    field_name="units", location=pc.location("structure_file"),
                    hint="units si | mm_tonne_s | mm_kg_s | cm_g_s | in_lbf_s | ft_slug_s")
        elif info.get("units") is None and not units_given:
            rep.add("CFG-UNITS-001", Severity.WARNING,
                    f"{_rd('unv')}: {src.name} has no units dataset 164 and is read as SI (m, kg, s): give the unit system of "
                    "the file.  The run log prints the structure bounding box, and an aircraft of 20000 m is a "
                    "model in mm.", field_name="units", location=pc.location("structure_file"),
                    hint="units si | mm_tonne_s | mm_kg_s | cm_g_s | in_lbf_s | ft_slug_s")
        elif info.get("units") is not None and "units" in pc.values:
            from .specs import UNIT_SYSTEMS, unit_system
            want = UNIT_SYSTEMS.get(unit_system(pc.values["units"]))
            have = info.get("unit_scales")
            if want and have and any(abs(a - b) > 1e-6 * abs(b) for a, b in zip(want, have)):
                rep.add("CFG-CONFLICT-002", Severity.WARNING,
                        f"The {W.label('units').lower()} {pc.values['units']} overrides the units dataset 164 of {src.name} ({info['units']}).",
                        field_name="units", location=pc.location("units"),
                        hint="remove the units line to use the file's units")
        for p in info.get("cs_problems") or []:
            rep.add("CFG-IMPORT-004", Severity.ERROR, f"{_rd('unv')}: {p}", field_name="unv_cs_matrix",
                    location=pc.location("structure_file"),
                    hint="unv_cs_matrix rows   (or columns), then check one mode against the source program")
        if info.get("complex"):
            rep.add("CFG-DEFAULT-001", Severity.NOTICE,
                    f"{_rd('unv')}: {info['complex']} complex mode(s): reduced to real normal modes (best phase); the run log "
                    "gives the modal phase collinearity (MPC, 1 = real mode).", field_name="structure_file")
    if s == "nastran_pch":
        subs = info.get("subcases") or []
        if "subcase" in vals and vals["subcase"] is not None and subs and int(vals["subcase"]) not in subs:
            rep.add("CFG-VALUE-001", Severity.ERROR, f"{W.label('subcase')} {vals['subcase']} is not in {src.name} "
                    f"(it has subcase {', '.join(str(int(x)) for x in subs)}).", field_name="subcase", location=pc.location("subcase"),
                    hint=f"subcase {subs[0]}")
        if "bulk_file" not in vals:
            from ..io.nastran import companion_bulk
            if not companion_bulk(str(src)):
                rep.add("CFG-IMPORT-005", Severity.ERROR,
                        f"{_rd('nastran_pch')}: it has no grid coordinates and no bulk data file named "
                        f"{src.stem}.bdf or {src.stem}.dat is next to it.", field_name="bulk_file",
                        location=pc.location("structure_file"), hint="bulk_file run.bdf   # deck with the GRID cards")
    if s == "nastran_op2":
        subs = info.get("subcases") or []
        if "subcase" in vals and vals["subcase"] is not None and subs and int(vals["subcase"]) not in subs:
            rep.add("CFG-VALUE-001", Severity.ERROR, f"{W.label('subcase')} {vals['subcase']} is not in {src.name} "
                    f"(it has subcase {', '.join(str(int(x)) for x in subs)}).", field_name="subcase", location=pc.location("subcase"),
                    hint=f"subcase {subs[0]}")
        if not info.get("geometry") and "bulk_file" not in vals:
            from ..io.nastran import companion_bulk
            if not companion_bulk(str(src)):
                rep.add("CFG-IMPORT-005", Severity.ERROR,
                        f"{_rd('nastran_op2')}: {src.name} has no grid coordinate block (GEOM1) and no "
                        f"bulk data file {src.stem}.bdf or {src.stem}.dat is next to it.", field_name="bulk_file",
                        location=pc.location("structure_file"), hint="bulk_file run.bdf   # deck with the GRID cards")
    if s == "abaqus" and "bulk_file" not in vals:
        from ..io.abaqus import _companion_inp
        if not _companion_inp(str(src)):
            rep.add("CFG-IMPORT-005", Severity.ERROR,
                    f"{_rd('abaqus')}: the node coordinates are in the input file, and no {src.stem}.inp is next to {src.name}.",
                    field_name="bulk_file", location=pc.location("structure_file"),
                    hint="bulk_file job.inp   # the flat input deck of the run")
    if s == "abaqus":
        from ..io.abaqus import _companion_inp, _deck_checks
        inp = _path(pc, vals, "bulk_file") if "bulk_file" in vals else _companion_inp(str(src))
        if inp and os.path.isfile(inp):
            try:
                _deck_checks(str(inp))
            except Exception as exc:  # noqa: BLE001
                rep.add("CFG-IMPORT-001", Severity.ERROR, f"{_rd('abaqus')}: {exc}", field_name="bulk_file",
                        location=pc.location("bulk_file" if "bulk_file" in vals else "structure_file"))
    # generalized masses
    if "modal_mass" in vals and str(vals["modal_mass"]).lower() != "file":
        return
    missing = info.get("gen_mass_missing")
    if s == "nastran_pch":
        from ..io.nastran_pch import companion_f06
        missing = 0 if ("frequency_file" in vals or companion_f06(str(src))) else n_el
    elif s == "nastran_op2":
        from ..io.nastran_pch import companion_f06
        missing = 0 if (info.get("lama") or "frequency_file" in vals or companion_f06(str(src))) else n_el
    if missing:
        rep.add("CFG-IMPORT-003", Severity.WARNING,
                f"{_rd(s)}: no generalized mass in {src.name} for {missing} mode(s): unit generalized mass is assumed, "
                "right only for mass-normalised shapes.  The aerodynamic forces scale with the square of the shape "
                "amplitude, so a wrong value changes the mass ratio and the flutter speed.",
                field_name="modal_mass", location=pc.location("structure_file"), promote_in_strict=True,
                hint="modal_mass unit   (mass-normalised shapes)  or  modal_mass m1, m2, ...  (file units)"
                     + ("; or frequency_file run.f06 with the eigenvalue table" if s.startswith("nastran") else ""))


def _modal_mass(v):
    mm = v.get("modal_mass")
    if mm is None:
        return None
    if isinstance(mm, list):
        return [float(x) for x in mm] if all(isinstance(x, (int, float)) for x in mm) else " ".join(map(str, mm))
    return mm if isinstance(mm, str) else [float(mm)]


def build_import(s: str, v: dict, base: Path, nm, log=print):
    """Modal model + viewer dict ``vis`` of an imported structure (``builder._build_structure_raw``)."""
    def path(k):
        p = Path(str(v[k]))
        return str(p if p.is_absolute() else base / p)

    src = path("structure_file")
    ls, ms = float(v.get("length_scale", 1.0)), float(v.get("mass_scale", 1.0))
    if s in FILE_UNITS and "units" not in v and ls == 1.0 and ms == 1.0:
        ls = ms = None                                   # the file's own unit system (or SI)
    kw = dict(length_scale=ls, mass_scale=ms, modal_mass=_modal_mass(v), rigid=bool(v.get("rigid_modes", False)),
              skip_below_hz=float(v.get("elastic_min_hz", 1e-3)), log=log)
    bulk = path("bulk_file") if v.get("bulk_file") else None
    freq = path("frequency_file") if v.get("frequency_file") else None
    sub = int(v["subcase"]) if v.get("subcase") is not None else None
    if s == "unv":
        from ..io.unv import read_unv_modal
        cs = v.get("unv_cs_matrix")
        mm = read_unv_modal(src, nm, cs_matrix=None if cs is None else str(cs).lower(), **kw)
    elif s == "nastran_pch":
        from ..io.nastran_pch import read_pch_modal
        mm = read_pch_modal(src, bulk, nm, frequency_file=freq, subcase=sub, **kw)
    elif s == "nastran_op2":
        from ..io.nastran_op2 import read_op2_modal
        mm = read_op2_modal(src, bulk, nm, frequency_file=freq, subcase=sub,
                            backend=str(v.get("op2_backend", "auto")).lower(), **kw)
    elif s == "abaqus":
        from ..io.abaqus import read_abaqus_modal
        mm = read_abaqus_modal(src, bulk, nm, **kw)
    elif s == "modal_txt":
        from ..io.modal_txt import read_modal_txt
        mm = read_modal_txt(src, nm, **kw)
    elif s == "zaero_fre":
        from ..io.zaero_fre import read_zaero_fre
        mm = read_zaero_fre(src, nm, **kw)
    else:
        raise ValueError(f"unknown imported structure {s!r}")
    els = {k: (x.tolist() if hasattr(x, "tolist") else x) for k, x in (getattr(mm, "elements", None) or {}).items()}
    vis = {"nodes": mm.nodes.tolist(), **els}
    return mm, vis
