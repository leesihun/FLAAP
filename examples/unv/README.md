# Universal file (`.unv` / `.uff`) modes: sample

**`plate_mm.unv` is synthetic.** FLAAP's writer `flaap.io.unv.write_unv` produced it; no other program
wrote it. The modes are the FE modes of the swept aluminium plate of `configs/flutter/ex4/config_plate_pk.txt`
(9 x 15 nodes, root clamped, 6 modes, node ids 1010, 1020, ...). Regenerate all import samples from the
repository root with

```
python examples/make_import_samples.py
```

| dataset | contents |
|---------|----------|
| 164 | units, code 10 = mm (newton): length factor 1000, force factor 1 (mm, tonne, s) |
| 2411 | node coordinates [mm], definition and displacement system 1 (the global part system) |
| 2412 | the 112 shell elements (display only) |
| 2414 | one per mode: analysis type 2 (normal mode), 6-DOF displacement at nodes, frequency and modal mass [tonne mm^2] in record 12 |

Frequencies [Hz]: 2.8421, 15.2018, 17.5493, 41.6878, 49.5144, 79.1862 (6 significant digits in the file).

Used by `configs/modal/ex11/config_unv_modal.txt` and by the flutter case
`configs/flutter/ex23/config_plate_unv_pk.txt`. That case uses the planform of ex4 and gives the same flutter
speed as the native model within 1e-5 (see `tests/test_import_formats.py`).

## Notes for files from other programs

- The unit system comes from dataset 164. A file without it is read as SI with a warning, and `units` in
  the config overrides the file (CFG-CONFLICT-002 tells you so).
- Modes come from dataset 55 or 2414: analysis type 2 (real) or 3 / 7 (complex, e.g. from a GVT). Complex
  modes are reduced to real modes, and the log prints the modal phase collinearity of each mode.
- Shapes in a rotated dataset-2420 displacement system need `unv_cs_matrix rows | columns`. FLAAP's sources
  do not fix the matrix convention, so check one mode shape against the source program. Export in the
  global system when you can.
- The generalized mass is the modal mass of the dataset. Where it is 0 or missing, give `modal_mass`.
