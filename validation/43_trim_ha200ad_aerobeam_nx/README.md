# 43 static aeroelastic trim and stability derivatives - FSW canard aircraft (MSC HA200AD "aerobeam", NX Nastran f06)

Reference: `input/reference_aerobeam_nx_f06.txt` (NX Nastran 8.5, f06 line numbers given there). FLAAP outputs: `output/run_aerobeam_*/results.txt` (re-run 2026-12-14).

| quantity | FLAAP | NX Nastran | diff |
|---|---|---|---|
| pull-up (nz 6, M 0.9) alpha | 1.4169 deg | 1.3851 deg | +2.3 % |
| pull-up elevator | 5.048 deg | 5.081 deg | -0.7 % |
| roll (aileron 10 deg) pb/2V | 0.10909 | 0.10902 | +0.07 % |
| roll rudder | 0.4764 deg | 0.4771 deg | -0.1 % |
| roll sideslip | -0.4694 deg | -0.4670 deg | +0.5 % |
| rigid CL_alpha / Cm_alpha | 2.535488 / -1.435466 | 2.535487 / -1.435465 | 0.0 % |
| rigid CL_q / Cm_q | 6.037143 / -4.976999 | 6.037141 / -4.976997 | 0.0 % |
| elastic restrained CL_alpha / Cm_alpha | 2.9536 / -1.6675 | 2.9603 / -1.6770 | -0.2 % / -0.6 % |
| elastic restrained CL_q / Cm_q | 6.0349 / -4.9005 | 6.0411 / -4.9121 | -0.1 % / -0.2 % |
| elastic unrestrained CL_alpha / Cm_alpha | 3.5176 / -2.0644 | 3.5252 / -2.0747 | -0.2 % / -0.5 % |
| elastic unrestrained CL_q / Cm_q | 7.5245 / -5.9299 | 7.5309 / -5.9427 | -0.1 % / -0.2 % |

- Inputs: `input/aerobeam_sym.bdf` (SUBCASE 1, symmetric) and `input/aerobeam_anti.bdf` (SUBCASE 3, antisymmetric), adapted from `input/original_aerobeam.bdf`; every change is in `input/ADAPTER.txt`.
- The elastic derivatives are computed by a direct static solution of the FE with the support held (`derivative_basis "direct static (FE, support held)"`), so they do not depend on the number of modes.
- Pull-up alpha +2.4 %: NX's own trim and NX's own unrestrained derivative table differ by 1.2 % in CL at the trim state. Solving the trim with NX's derivatives and FLAAP's mass gives 1.4075 deg; FLAAP is +0.8 % from that value (`validation/research/run_2026-12-14/fix_trim/FIX_REPORT.md`).

Changes on 2026-12-14 (previous values in brackets):
- Roll sideslip [-0.385 deg, -17 %]: FLAAP applied the W2GJ jig twist in the antisymmetric half model; NX does not. FLAAP now drops the jig for `symmetry antisymmetric` and writes a notice.
- Restrained derivatives [CL_alpha -2.20, "not compared"]: the old modal basis did not converge. They are now compared, see the table.
- Modes and pull-up [alpha 1.3595 deg, -1.8 %]: the free-free eigen-solution of `aerobeam_sym.bdf` was wrong (singular K passed Cholesky at shift 0). Two further fixes also change the modes: a residual check in the eigensolver and the CBEAM lumped torsional inertia ρ(I1+I2). The previous -1.8 % agreement was based on wrong modes.
- The earlier note "unrestrained CL_alpha +0.06 %" was a coincidence of the 10-mode basis; the converged value is -0.3 %.

- License: pyNastran repository model (license of the deck not confirmed).

- Re-run 2026-12-14 after the PBEAML BOX shear factors K1/K2 were added to the Nastran FE reader (Nastran inserts them in the PBARL/PBEAML -> PBEAM conversion, UIM 4379; `validation/research/run_2026-12-14/fix_pbarl_k/`). Free-free modes 3-10 of `aerobeam_sym.bdf` moved by -0.5 to -12.6 %. The NX f06 holds no eigenvalues, so the modes themselves are not compared. The table values moved by at most 0.2 %; the earlier outputs are kept in `fix_pbarl_k/val43_before/`.
