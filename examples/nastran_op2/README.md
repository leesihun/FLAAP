# Nastran OP2 modes: sample

**`plate.op2` is synthetic.** FLAAP's writer `flaap.io.nastran_op2.write_op2` produced it; Nastran did not.
It is a 32-bit little-endian OP2 with the record structure of a `PARAM,POST,-1` file and these tables:

| table | contents |
|-------|----------|
| `GEOM1` | GRID coordinates [in] |
| `GEOM2` | CQUAD4 elements (display only) |
| `LAMA` | real eigenvalues, frequencies and generalized masses [lbf s^2 in] |
| `OUGV1` | real SORT1 eigenvectors (single precision), translations [in] |

The modes are the FE modes of the swept plate of `configs/flutter/ex4/config_plate_pk.txt` (135 grids, ids
1010, 1020, ..., 6 modes), written in inch-lbf-s units. Regenerate the samples with
`python examples/make_import_samples.py`. An OP2 has no unit system, so the config states it
(`units in_lbf_s`, see `configs/modal/ex13/config_nastran_op2_modal.txt`). Frequencies [Hz]: 2.8421, 15.2018,
17.5493, 41.6878, 49.5144, 79.1862.

To get the file from a real run, add `PARAM,POST,-1` (or -2) and `DISPLACEMENT(PLOT) = ALL` to the SOL 103
run. The native reader covers 32-bit little-endian MSC / NX files with real eigenvectors. For other variants
(64-bit, big-endian, complex) install pyNastran (optional) and set `op2_backend pynastran`. When the OP2 has
no `GEOM1`, give the bulk data with `bulk_file`. When it has no `LAMA`, give the `.f06` with `frequency_file`
or set `modal_mass`.
