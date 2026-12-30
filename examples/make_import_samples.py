"""Write the sample modal-data files of the structure importers (unv, nastran_pch, nastran_op2, abaqus, modal_txt).

Every file is written by FLAAP's own writers from the FE modes of the swept aluminium plate of
``configs/flutter/ex4/config_plate_pk.txt`` (9 x 15 nodes, 8 x 14 MITC4 shells, root clamped, 6 modes), so the
imported model can be compared with the native one:

    examples/unv/plate_mm.unv                   I-DEAS universal: 164 (mm-tonne-s), 2411, 2412, 2414 per mode
    examples/nastran_pch/plate.pch + plate.bdf  punch eigenvectors (mm) + GRID / CQUAD4 bulk data (mm),
                                                shapes mass-normalised in tonne-mm units (Nastran NORM=MASS)
    examples/nastran_op2/plate.op2              OP2 with GEOM1 / GEOM2 / LAMA / OUGV1, inch-lbf-s units
    examples/abaqus/plate.dat + plate.inp       printed eigenvalue table + *NODE PRINT tables (SI), shapes
                                                normalised to max |u| = 1 like Abaqus' default
    examples/modal_txt/modes.txt                FLAAP modes.txt (SI, 17 significant digits)

Run from the repository root:  python examples/make_import_samples.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from flaap.io.abaqus import write_abaqus_dat, write_abaqus_inp  # noqa: E402
from flaap.io.modal_txt import write_modal_txt  # noqa: E402
from flaap.io.nastran_op2 import write_op2  # noqa: E402
from flaap.io.nastran_pch import write_bulk_grids, write_pch  # noqa: E402
from flaap.io.unv import write_unv  # noqa: E402
from flaap.launcher.builder import build_structure  # noqa: E402
from flaap.launcher.parser import parse_text  # noqa: E402
from flaap.launcher.specs import UNIT_SYSTEMS, resolve  # noqa: E402

SOURCE = ROOT / "configs" / "flutter" / "ex4" / "config_plate_pk.txt"


def plate_model():
    """(ModalModel in SI, display elements as node-index lists) of the ex4 plate."""
    vals, _ = resolve(parse_text(SOURCE.read_text(encoding="utf-8"), SOURCE))
    mm, _, _, _, vis, _ = build_structure(vals, SOURCE.parent, log=lambda *a: None)
    return mm, {k: vis[k] for k in ("quads", "tris", "edges") if vis.get(k)}


def scaled(mm, c):
    """Copy of ``mm`` with mode i scaled by c[i] (generalized mass by c[i]^2)."""
    import copy
    out = copy.copy(mm)
    out.shapes = mm.shapes * np.asarray(c)[None, None, :]
    out.gen_mass = np.asarray(mm.gen_mass, float) * np.asarray(c) ** 2
    return out


def main(dest: Path = ROOT / "examples") -> None:
    mm, el = plate_model()
    ids = np.arange(1, mm.nodes.shape[0] + 1) * 10 + 1000          # non-trivial node ids: 1010, 1020, ...
    mm.node_ids = ids
    for d in ("unv", "nastran_pch", "nastran_op2", "abaqus", "modal_txt"):
        (dest / d).mkdir(parents=True, exist_ok=True)
    write_unv(mm, dest / "unv" / "plate_mm.unv", el, units="mm_tonne_s", dataset=2414)
    ls, ms = UNIT_SYSTEMS["mm_tonne_s"]
    pch = scaled(mm, np.sqrt(ms * ls ** 2 / np.asarray(mm.gen_mass, float)))   # gen. mass 1 tonne mm^2
    write_pch(pch, dest / "nastran_pch" / "plate.pch", units="mm_tonne_s", title="FLAAP plate (ex4) modes")
    write_bulk_grids(pch, dest / "nastran_pch" / "plate.bdf", el, units="mm_tonne_s")
    write_op2(mm, dest / "nastran_op2" / "plate.op2", el, units="in_lbf_s", label="FLAAP plate (ex4)")
    mx = np.abs(mm.shapes[:, :3]).max(axis=(0, 1))
    write_abaqus_dat(scaled(mm, 1.0 / mx), dest / "abaqus" / "plate.dat", units="si")
    write_abaqus_inp(mm, dest / "abaqus" / "plate.inp", el, units="si")
    write_modal_txt(mm, dest / "modal_txt" / "modes.txt", el, normalise=True, structure="plate")
    f = mm.omega / (2 * np.pi)
    print(f"plate (ex4): {mm.nodes.shape[0]} nodes, {mm.nmodes} modes, f = "
          + ", ".join(f"{x:.4f}" for x in f) + " Hz; gen. mass [kg] = "
          + ", ".join(f"{x:.6g}" for x in mm.gen_mass))


if __name__ == "__main__":
    main()
