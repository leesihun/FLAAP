# Nastran bulk deck → FLAAP FE (`flaap.io.nastran_fe`)

`structure nastran` with a bulk or run deck (`.bdf`, `.dat`, `.nas`) instead of an `.f06` makes FLAAP build
the FE model of the deck itself. It then solves the normal modes (like SOL 103) or a linear static case (like
SOL 101) without Nastran.

```
structure          nastran
structure_file     wing.bdf          # INCLUDEs are followed; the case control (SPC = n, MPC = n, METHOD) is read
nmodes             8                 # default: ND of the case control's EIGRL / EIGR, else 10
unsupported_cards  error             # default; ignore = drop unsupported cards with a warning
nastran_corner_thickness  mean       # CQUAD4 / CTRIA3 T1..T4: mean (default) | interp, see below
rigid_modes        false             # free-free deck: true keeps the rigid-body modes in front of the elastic ones
```

`python FLAAP_main.py --config <cfg> --check` scans the deck before the run.

| code | level | meaning |
|------|-------|---------|
| CFG-NASTRAN-001 | ERROR, or WARNING with `unsupported_cards ignore` (`--strict` makes it an error again) | The deck has cards that would change stiffness, mass or constraints but that FLAAP does not model. The message lists their names and counts. |
| CFG-NASTRAN-002 | ERROR | A missing INCLUDE file. |
| CFG-NASTRAN-002 | NOTICE | Load cards that are not supported (they matter only for static load sets). |
| CFG-VALUE-001 | ERROR | `unsupported_cards` is neither `error` nor `ignore`. |

`results.txt` reports the outcome in three keys:

- `summary.skipped_cards`: the cards dropped (`none` normally);
- `summary.n_modes_requested`;
- `summary.n_modes_returned`. A warning is issued when fewer modes come back than were requested.

## Supported cards

| cards | model |
|-------|-------|
| GRID, GRDSET | CP, CD, PS (permanent SPC). GRDSET fills blank CP, CD and PS. SPC, MPC and scalar-element components refer to the grid's CD frame. |
| CORD1R/C/S, CORD2R/C/S | coordinate systems, chains resolved |
| CQUAD4, CQUADR | MITC4 bending with QM6 membrane. Supports THETA/MCID, ZOFFS, corner thicknesses T1–T4 (TFLAG 0/1) and membrane–bending coupling. |
| CTRIA3, CTRIAR | DKT with Allman membrane. Supports THETA/MCID (material x axis = G1→G2), ZOFFS, membrane–bending coupling (unsymmetric PCOMP, MID4) and T1–T3. DKT has no transverse shear: a warning is issued for thick triangles (D/(S·A) > 0.1). |
| PSHELL | MAT1, MAT2 or MAT8. A = T·G1; D = 12I/T³ · T³/12 · G2; S = TS/T · T · G3; B = −T²·G4 (MID4). Mass ρT + NSM. |
| PCOMP, PCOMPG | MAT8, MAT1 or MAT2 plies give A, B, D by classical lamination theory. Z0 defaults to −T/2. LAM blank or SYM. Transverse shear 5/6 Σ Gs·t. |
| CBAR, CBEAM, BAROR | Timoshenko 12-DOF beam with K1/K2 (blank = rigid in shear). Orientation by X or G0; OFFT B/G/O; offsets WA/WB as rigid links; pin flags PA/PB (released DOFs condensed); I12; distributed NSM. |
| PBAR, PBEAM | constant or tapered (PBEAM stations: A, I1, I2, I12, J, NSM linear between stations; 8 constant pieces, inner nodes condensed) |
| PBARL, PBEAML | ROD, TUBE, BAR, BOX and I (symmetric) sections, Euler–Bernoulli; PBEAML taper by linear dimensions |
| CROD, PROD, CONROD | axial and torsion |
| CSHEAR, PSHEAR | shear panel with constant shear flow (centre shear strain), mass lumped at the corners. F1/F2 must be blank or 0. The panel has no in-plane normal stiffness, so a box made of CSHEAR webs needs posts or rods (as a GFEM has). |
| CHEXA, CPENTA, CTETRA, PSOLID | 8/20, 6/15 and 4/10 nodes with MAT1; full Gauss integration (hex8 with incompatible modes). Translations only. Rotations at grids used only by solids are removed from the solution and rebuilt from the translations for the mode shapes, so splines and nodal loads still work. Linear tet4/penta6 lock in bending, so use the quadratic ones. |
| CELAS1/2, PELAS | scalar springs. The spring is grounded when the 2nd grid is blank. |
| CBUSH, PBUSH | K1–K6 in the element frame (CID, or GA→GB with X/G0); location S |
| CONM1, CONM2, CMASS1/2, PMASS | lumped masses. CONM2 offset and inertia follow Nastran's sign of the products of inertia. |
| RBE2, RBE3, RBAR, MPC, MPCADD | eliminated by a transformation u = T·u_ind (chains resolved). Mode shapes include the dependent DOFs. |
| SPC, SPC1 (THRU), SPCADD | the set chosen by case-control `SPC = n`; a bare bulk file with one SPC set uses that set |
| FORCE, MOMENT, GRAV, LOAD | static loads |
| EIGRL, EIGR, PARAM WTMASS, PARAM COUPMASS | number of modes, mass units, lumped or consistent mass |

Aero, design, dynamic-load, damping, reduction-set and plot cards are classified as irrelevant to the structural
model and skipped silently (`card_class` in `flaap/io/nastran_fe.py`).

## Errors by design

These stop the run instead of being approximated silently:

- unsupported cards, e.g. CQUAD8, CTRIA6, DMIG, or an unknown name (default; see `unsupported_cards`);
- beam cards:
  - PBEAM warping, NSI, or offsets of the neutral or mass axis;
  - other PBARL/PBEAML types;
- shell cards:
  - PCOMP LAM other than blank/SYM;
  - PCOMP with corner thicknesses;
  - ZOFFS together with corner thicknesses;
- PSHEAR F1/F2 (edge stiffening);
- solids with a material other than MAT1;
- PBUSH mass; CBUSH OCID ≥ 0;
- constraints:
  - RBE3 UM;
  - an SPC on a dependent DOF;
  - two constraints on one dependent DOF;
  - a deck that defines SPC sets but whose case control selects none (it would otherwise run free-free);
  - several SPC sets in a bare bulk file;
  - enforced SPC displacements in a static solution;
- load sets that use unsupported load cards (PLOAD4, TEMP, ...);
- missing INCLUDE files.

## Conventions and choices (not checked against a Nastran run unless stated)

- **Shell bending.** FLAAP's fibre strain is ε = ε0 + zκ, while Nastran's curvature has the opposite sign, so MID4 enters as B = −T²·G4. This sign matches Nastran SOL 103/101 on the uCRM-9 wing box (`validation/ucrm9/ucrm9_shell_fe.py`); the other sign gives frequencies 6 % higher. `tests/test_nastran_fe.py` pins the sign with an analytic eccentric layer.
- **ZOFFS.** It moves the reference plane: B' = B + z0·A and D' = D + 2z0·B + z0²·A. It was cross-checked against a CalculiX C3D20 solid model of the offset plate: statics +0.3 to +0.6 %, frequencies −0.4 to +1.4 %.
- **Membrane–bending coupling on quads.** It is condensed together with the QM6 incompatible modes. This keeps strongly coupled sections (ZOFFS, unsymmetric laminates) positive definite.
- **Mass.** It is lumped (COUPMASS −1) unless `PARAM COUPMASS 1` is given.
- **RBE3.** Rotational weights are scaled by Lc², the mean squared distance of the weighting grids from the reference grid. The translational part agrees with a CalculiX distributing coupling (5e-8). No reference was obtained for the rotational weighting.
- **PCOMP transverse shear.** 5/6 Σ Gs·t. This is FLAAP's own choice, not Nastran's shear model.
- **Drilling (K6ROT).** The shell normal rotation has a penalty of 1e-6·K6ROT (PARAM K6ROT, default 100, as in the MSC Quick Reference Guide).
  - A rotational inertia about the shell normal on a single shell grid is held only by this fictitious stiffness. This covers a CONM2 with inertia or an in-plane offset, and a mass hung off one grid by an RBE2/RBAR arm.
  - Such a mass gives a spurious low mode, and the aeroelastic routes then report spurious flutter.
  - FLAAP warns with the grid ids (`info["drill_mass"]`) and flags the modes (`info["drill_modes"]`).
  - The fix is to spread the mass with an RBE2/RBE3 patch over several grids, or to raise K6ROT.
- **Corner thickness T1–T4** (`nastran_corner_thickness`). The MSC Quick Reference Guide defines Ti as membrane thicknesses and does not say how bending uses them.
  - `mean` (default): an element with T1..Tn is a constant-thickness element of the mean Ti (membrane and shear with t, bending with t³, MID4 coupling with t²; the CQUAD4 mass follows the corner thicknesses in both options, so a bevelled element's nodal mass is 1/3 : 2/3 thin : thick side as in MSC). This is an empirical choice: on the MSC HA145E/G plate (LE/TE rows bevelled 0 → T, `validation/swept15_plate/ha145_deck.py`) it gives +0.1 / +0.3 / −0.8 / +2.8 % (Al) and +0.3 / +0.7 / −0.9 / +3.4 % (Mg) on f1–f4 against MSC's printed frequencies (`flaap/io/nastran_fe.py` module docstring).
  - `interp`: the quad interpolates Ti to the integration points (t³ for bending), as COSMIC NASTRAN-95 `quad4d.f` does; this gives +3.0 / +3.8 / +2.8 / +6.4 % (Al) and +3.1 / +4.1 / +2.8 / +6.9 % (Mg) on the same plate.
  - Triangles always use the element mean. The documentation does not settle which Nastran does; `tests/test_nastran_fe_cards.py` pins both options.
- **Free-free models.** A deck with no SPC selected by the case control and no SPC cards at all is solved free-free (six rigid-body modes plus `nmodes` elastic ones, shifted solve); the rigid-body modes (below `rigid_hz`, default 0.5 Hz) are dropped unless `rigid_modes true`, which keeps them for free-flying flutter or body-freedom analysis, with `rigid_body_axes` giving the ideal body-axis motions. A deck that defines SPC sets but selects none by case control is an error (see above); a constrained model with modes below `rigid_hz` gets a mechanism warning.
- **Stick models.** With bars only (no shells, shear panels or solids), the modal model also holds the grids carried by RBE2/RBAR arms (LE/TE grids). This gives the spline its chordwise extent.
- **Tapered beams, CSHEAR.** These are FLAAP formulations (see the table above). No Nastran reference was obtained.
- **Frames.** K and M are assembled in the basic frame; mode shapes are returned in basic.

## Verification

- `tests/test_nastran_fe_cards.py` checks every card group against closed-form solutions or an equivalent deck:
  - CBAR statics, modes, shear factors and offsets; pin flags, taper, I12, OFFT O and NSM;
  - springs, CBUSH, CONM2 offset and inertia;
  - the SPC and PS variants;
  - MPC, RBE2 and RBAR ties against merged nodes; the RBE2 spider; RBE3 balance;
  - corner thicknesses, and the HA145 plate against MSC's printed frequencies (pinned);
  - single-ply and cross-ply PCOMP against PSHELL/MAT2, and the unsymmetric [0/90] strip (quads and triangles);
  - ZOFFS against PCOMP Z0;
  - CSHEAR with a rod edge;
  - solid patch tests;
  - solid cantilevers (hex8/20, penta15, tet10) against Timoshenko and against the same model in shells, within 2–3 %;
  - a mixed solid–RBE2–bar model;
  - the drilling-mode warnings (CONM2 inertia, rigid-arm mass, K6ROT, RBE2/RBE3 patches);
  - the stick-model spline grids;
  - free-free modes.
- `tests/test_nastran_fe.py` checks the MID4 sign against an analytic eccentric layer, plus the launcher, force-card and unit paths.
- `validation/ucrm9/ucrm9_shell_fe.py` compares the uCRM-9 wing box with its Nastran SOL 103/101 results (the deck is not in the repository).

Nothing in this folder or in the tests was produced by running Nastran. The CalculiX cross-checks were run outside the repository.
