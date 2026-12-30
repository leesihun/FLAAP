# FLAAP `modes.txt` (neutral modal text file): sample

`modes.txt` is the file that every FLAAP run writes (format: `docs/OUTPUT_FORMAT.md`).
`flaap.io.modal_txt.write_modal_txt` wrote it from the FE modes of the swept plate of
`configs/flutter/ex4/config_plate_pk.txt` (135 nodes, ids 1010, 1020, ..., 6 modes, SI, 17 significant
digits). Regenerate the samples with `python examples/make_import_samples.py`.

`structure modal_txt` reads it back with no loss (`configs/modal/ex15/config_modal_txt_modal.txt`). It is the
recommended way to hand modes from any other tool to FLAAP. Write these blocks yourself:

```
units           si                     # optional: mm_tonne_s, in_lbf_s, ...
table modes
  mode  label     freq_hz   gen_mass   # gen_mass in the file units; nan -> modal_mass rule
     1  "mode 1"  2.842087  1.0
end
table nodes
  node  x  y  z  id                    # id (optional) = node id of the source model
     1  0  0  0  1010
end
table shape.1
  node  ux  uy  uz  rx  ry  rz         # rx ry rz optional
     1  0   0   0   0   0   0
end
```
