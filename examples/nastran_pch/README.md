# Nastran punch (`.pch`) modes: sample

**`plate.pch` and `plate.bdf` are synthetic.** FLAAP's writers `flaap.io.nastran_pch.write_pch` and
`write_bulk_grids` produced them; Nastran did not. They follow the SORT1 punch layout of a SOL 103 run. The
modes are the FE modes of the swept plate of `configs/flutter/ex4/config_plate_pk.txt` (135 grids, ids 1010,
1020, ..., 6 modes). Regenerate the samples with `python examples/make_import_samples.py`.

| file | contents |
|------|----------|
| `plate.pch` | `$EIGENVECTOR` / `$REAL OUTPUT` blocks, one per mode, with `-CONT-` rotation lines. Translations in mm. The shapes are mass-normalised in tonne-mm units (phi^T M phi = 1 tonne mm^2, as with Nastran's default `NORM = MASS`). |
| `plate.bdf` | `GRID*` cards [mm] and `CQUAD4` display elements |

A punch file has no unit system, grid coordinates or generalized masses, so the config gives them:

```
structure       nastran_pch
structure_file  plate.pch
bulk_file       plate.bdf        # default: the same name with a bulk extension next to the .pch
units           mm_tonne_s
modal_mass      unit             # or: frequency_file run.f06 (REAL EIGENVALUES table), or m1, m2, ...
```

See `configs/modal/ex12/config_nastran_pch_modal.txt`. Frequencies [Hz]: 2.8421, 15.2018, 17.5493,
41.6878, 49.5144, 79.1862.

To get the file from a real run, put `DISPLACEMENT(PUNCH) = ALL` (SORT1, real) in the case control of the
SOL 103 run. GRIDs with an output system (CD) are rotated to basic with the CORD cards of the bulk data.
