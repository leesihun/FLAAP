"""What each ``structure`` reader needs from ``structure_file``, checked before the run.

One cheap probe per format (file or folder as the reader needs, extension where it is decisive, a signature
the reader requires, read from at most the first :data:`PROBE_BYTES`) and one sentence pattern for every format::

    The <format> reader needs <what>; <file> is not one.

``builder.build_structure`` turns a reader failure that the probe could not foresee into a
:class:`StructureReadError` (``.key`` the field to change, ``.message`` the sentence, ``.hint`` the config
syntax) so a caller sees the same wording as at the preflight and no Python exception class name.
"""
from __future__ import annotations

import re
from pathlib import Path

PROBE_BYTES = 8 << 20            # a signature is looked for in at most this much of the file

# structure -> (reader name, what it needs)
READERS: dict[str, tuple[str, str]] = {
    "nastran": ("Nastran .f06", "the .f06 of a normal-modes run (SOL 103) with an eigenvalue table and printed "
                                "eigenvectors"),
    "nastran_deck": ("Nastran deck", "a bulk or run deck (.bdf, .dat, .nas) with GRID cards"),
    "ansys": ("ANSYS", "a result file (.rst), a folder of Workbench exports or a MAPDL listing of the mode shapes"),
    "openradioss": ("OpenRadioss deck", "a starter deck (<run>_0000.rad) with a /NODE block"),
    "openradioss_eig": ("OpenRadioss modes", "the run listing or the folder of mode VTK files (<run>A001.vtk ...)"),
    "calculix": ("CalculiX", "an ASCII .frd result file with displacement blocks (DISP)"),
    "gmsh": ("Gmsh", "a .geo, .msh or CAD file (.step, .iges, .brep)"),
    "stl": ("STL", "a .stl file (or another mesh file: .obj, .ply, .off)"),
    "geometry": ("geometry", "a CAD file (.step, .iges, .brep) or a mesh file (.stl, .obj, .ply, .off)"),
    "legacy": ("legacy deck", "the folder that holds LEE_input.txt, M_K.txt and MODESHAPE_input.txt"),
    "unv": ("I-DEAS universal file", "an I-DEAS universal file (.unv / .uff) with mode shapes"),
    "nastran_pch": ("Nastran punch file", "a Nastran punch file (.pch) with DISPLACEMENT(PUNCH) eigenvectors"),
    "nastran_op2": ("Nastran OP2", "a Nastran OP2 (.op2) of a SOL 103 run"),
    "abaqus": ("Abaqus", "the Abaqus .dat of a *FREQUENCY step with *NODE PRINT eigenvectors"),
    "modal_txt": ("FLAAP modes", "a FLAAP modes.txt (the output of the modal route)"),
    "zaero_fre": ("ZAERO modal file", "a ZAERO free-format modal file (.fre: NGRID NMODE, grids, per mode omega, generalized mass and the grid shapes)"),
}
HINTS: dict[str, str] = {
    "nastran": "structure_file run.f06   # or run.bdf / run.dat (a deck: FLAAP solves the modes)",
    "nastran_deck": "structure_file wing.bdf",
    "ansys": "structure_file modes.rst   # or a listing modes.out, or the folder of Workbench exports",
    "openradioss": "structure_file model_0000.rad",
    "openradioss_eig": "structure_file run_0001.out   # the folder of the mode VTK files, or mode_files folder",
    "calculix": "structure_file job.frd",
    "gmsh": "structure_file wing.geo",
    "stl": "structure_file wing.stl",
    "geometry": "structure_file wing.step",
    "legacy": "structure_file path/to/deck_folder   # holds LEE_input.txt",
    "unv": "structure_file modes.unv",
    "nastran_pch": "structure_file run.pch",
    "nastran_op2": "structure_file run.op2",
    "abaqus": "structure_file job.dat",
    "modal_txt": "structure_file ../output/modal_case/modes.txt",
    "zaero_fre": "structure_file modes.fre   # + units in_lbf_s for FMLUNIT IN / FMMUNIT SLIN",
}
# the structure model that reads a file extension (for "this looks like ..." hints)
EXT_OWNER = {".f06": "nastran", ".bdf": "nastran", ".nas": "nastran", ".unv": "unv", ".uff": "unv",
             ".pch": "nastran_pch", ".op2": "nastran_op2", ".frd": "calculix", ".rst": "ansys",
             ".rad": "openradioss", ".fre": "zaero_fre", ".stl": "stl", ".obj": "stl", ".geo": "gmsh", ".msh": "gmsh",
             ".step": "gmsh", ".stp": "gmsh", ".iges": "gmsh", ".igs": "gmsh"}
MESH_EXTS = (".stl", ".obj", ".ply", ".off", ".glb", ".gltf")
CAD_EXTS = (".step", ".stp", ".iges", ".igs", ".brep", ".brp")
DECK_SUFFIXES = (".bdf", ".dat", ".nas", ".bulk", ".blk")        # flaap.launcher.builder.NASTRAN_DECK_SUFFIXES


def reader_key(structure: str, path=None) -> str:
    """``nastran`` is two readers: an .f06 of a run or a bulk / run deck (by the file's suffix)."""
    if structure == "nastran" and path is not None and Path(str(path)).suffix.lower() in DECK_SUFFIXES:
        return "nastran_deck"
    return structure


def sentence(structure: str, src, given: str | None = None, *, path=None) -> str:
    """``The <format> reader needs <what>; <file> <given>.``  ``given`` defaults to ``is not one``."""
    name, need = READERS[reader_key(structure, path if path is not None else src)]
    return f"The {name} reader needs {need}; {Path(str(src)).name} {given or 'is not one'}."


def _owner_hint(structure: str, src: Path) -> str | None:
    owner = EXT_OWNER.get(src.suffix.lower())
    if owner and owner != reader_key(structure, src) and not (owner == "nastran" and structure == "nastran"):
        return f"{src.suffix.lower()} files belong to the structure model {owner}:  structure {owner}"
    return None


def _head(src: Path) -> tuple[bytes, bool]:
    """(first PROBE_BYTES of the file, whether that is the whole file)."""
    with open(src, "rb") as fh:
        head = fh.read(PROBE_BYTES)
    return head, len(head) < PROBE_BYTES


def probe(structure: str, src: Path, vals=None):
    """``None`` when the file looks readable (or cannot be judged cheaply), else
    ``(message, hint)`` in the sentence pattern.  Formats with their own probe (calculix, gmsh, openradioss_eig,
    the importers) are not handled here."""
    s = structure
    key = reader_key(s, src)
    hint = HINTS[key]
    if s == "legacy":
        if src.is_file():
            return (sentence(s, src, "is a file, not that folder"),
                    "structure_file path/to/deck_folder   # the folder that holds LEE_input.txt")
        if src.is_dir():
            miss = [f for f in ("LEE_input.txt", "M_K.txt", "MODESHAPE_input.txt") if not (src / f).is_file()]
            if miss:
                return (sentence(s, src, f"lacks {', '.join(miss)}"), hint)
        return None
    if s == "ansys":
        if src.is_dir():
            exts = (".out", ".lis", ".txt", ".log", ".csv", ".tsv", ".xls")
            if not any(f.suffix.lower() in exts for f in src.iterdir() if f.is_file()):
                return (sentence(s, src, "is a folder without exports or listings"), hint)
            return None
        ext = src.suffix.lower()
        if ext in (".rst", ".rstp", ".rth"):
            return None
        if ext == ".cdb":
            return (sentence(s, src, "is a .cdb, which holds no results"),
                    "structure_file modes.out   # the listing; bulk_file model.cdb gives the nodes")
        head, whole = _head(src)
        if re.search(rb"(?i)NODAL SOLUTION PER NODE|NODAL DEGREE OF FREEDOM LISTING|node\s*number", head):
            return None
        return (sentence(s, src), _owner_hint(s, src) or hint) if whole else None
    if src.is_dir():
        return (sentence(s, src, "is a folder, not a file"), hint)
    ext = src.suffix.lower()
    if s in ("stl", "geometry"):
        if ext not in MESH_EXTS + CAD_EXTS:
            return (sentence(s, src), _owner_hint(s, src) or hint)
        if ext == ".stl":                                  # text: facet lines; binary: 84 bytes and 50 per triangle
            head, _ = _head(src)
            if b"facet" not in head.lower() and src.stat().st_size < 84 + 50:
                return (sentence(s, src, "has no triangles"), hint)
        return None
    if s == "openradioss":
        head, whole = _head(src)
        if re.search(rb"(?im)^\s*/NODE\b", head) or re.search(rb"(?im)^\s*#include", head):
            return None
        return (sentence(s, src, "has no /NODE block"), _owner_hint(s, src) or hint) if whole else None
    if s == "nastran":
        head, whole = _head(src)
        if key == "nastran_deck":
            if re.search(rb"(?im)^\s*GRID\b|^\s*INCLUDE\b", head):
                return None
            return (sentence(s, src, "has no GRID cards"), hint) if whole else None
        if re.search(rb"R E A L\s+E I G E N V A L U E S", head):
            if re.search(rb"R E A L\s+E I G E N V E C T O R", head) or not whole:
                return None
            return (sentence(s, src, "has an eigenvalue table but no eigenvectors"),
                    "DISPLACEMENT(PRINT) = ALL (SORT1, REAL) in the SOL 103 case control, then run again")
        return (sentence(s, src, "has no eigenvalue table"), _owner_hint(s, src) or hint) if whole else None
    return None


class StructureReadError(ValueError):
    """A structure file the reader could not use, in the preflight's wording.

    ``key`` is the field the user has to change (``structure_file``), ``message`` the full sentence (reader
    needs ... and why it stopped), ``hint`` the config syntax.  ``str(exc)`` is the message, so every
    ``except ValueError`` of a caller keeps working."""

    def __init__(self, key: str, message: str, hint: str | None = None):
        super().__init__(message)
        self.key, self.message, self.hint = key, message, hint


def read_error(structure: str, path, exc: BaseException) -> StructureReadError:
    """Wrap the exception ``exc`` of the reader of ``structure`` in the unified sentence."""
    p = Path(str(path))
    from ..io.bad_fields import explain
    reason = explain(p, exc) or str(exc).strip() or type(exc).__name__
    reason = reason.replace(f"{p}: ", "").replace(f"{path}: ", "").replace(str(p), p.name)
    if isinstance(exc, FileNotFoundError):
        reason = f"{Path(str(getattr(exc, 'filename', None) or p)).name} was not found"
    elif isinstance(exc, NotImplementedError) and "file_type" in reason:
        reason = f"{p.suffix or 'this file type'} is not a file type it reads"
    name, need = READERS[reader_key(structure, p)]
    msg = f"The {name} reader stopped on {p.name}: {reason.rstrip('.')}."
    advice = getattr(exc, "advice", None)                # what to change, given by the reader that knows the cause
    if advice:
        msg += f"  {advice}"
    elif _is_not_that_format(structure, p, exc):         # the generic sentence only for a file of another kind
        msg += f"  It needs {need}."
    return StructureReadError("structure_file", msg, getattr(exc, "hint", None) or HINTS[reader_key(structure, p)])


def _is_not_that_format(structure: str, p: Path, exc: BaseException) -> bool:
    """Whether ``exc`` means that the file is not of the kind the reader needs (so "It needs ..." is advice that
    fits): a missing file, a file type the reader does not know, an exception that is not a reader's own message
    (KeyError, IndexError, ...), or a file the probe of the format refuses.  A reader's own ValueError about a
    file that has the right kind of content (``grids 3, 4 have no GRID card``) already says what is wrong."""
    if isinstance(exc, (FileNotFoundError, NotImplementedError)):
        return True
    if not isinstance(exc, ValueError) or isinstance(exc, UnicodeError):
        return True
    try:
        return probe(structure, p) is not None
    except Exception:                                      # noqa: BLE001 - the probe is only a hint
        return True
