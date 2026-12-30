# Abaqus `.dat` modes: sample

**`plate.dat` and `plate.inp` are synthetic.** FLAAP's writers `flaap.io.abaqus.write_abaqus_dat` and
`write_abaqus_inp` produced them; Abaqus did not.

| file | contents |
|------|----------|
| `plate.dat` | the printed output of a `*FREQUENCY` step: the eigenvalue table with generalized masses, the participation factors, and one `N O D E   O U T P U T` table per mode (U1-U3, UR1-UR3, E13.6), in SI. Shapes are normalised to max \|u\| = 1, the Abaqus default. |
| `plate.inp` | the flat input deck: `*NODE` and `*ELEMENT, TYPE=S4R`, with the step and output request as comments |

The modes are the FE modes of the swept plate of `configs/flutter/ex4/config_plate_pk.txt` (135 nodes, ids
1010, 1020, ..., 6 modes). Regenerate the samples with `python examples/make_import_samples.py`. Config:
`configs/modal/ex14/config_abaqus_modal.txt`. Frequencies [Hz]: 2.8421, 15.2018, 17.5494, 41.6878, 49.5144,
79.1861 (7 significant digits in the file).

## Output request for a real run

The `.dat` only holds eigenvectors when the frequency step asks for them:

```
*STEP
*FREQUENCY, EIGENSOLVER=LANCZOS
20
*NODE PRINT, FREQUENCY=1
U, UR
*END STEP
```

- The node coordinates come from the `.inp` (`bulk_file`, default: the same name next to the `.dat`). Write a
  flat input: inputs with `*PART` / `*INSTANCE` are rejected.
- Nodes under `*TRANSFORM` are printed in their local system and rotated back to global.
- Abaqus has no unit system, so state it with `units`.
