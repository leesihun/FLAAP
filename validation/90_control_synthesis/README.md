# LQR / LQG / H-infinity control synthesis (consistency)

Module: `flaap/control_synthesis.py` (headless, numpy + scipy; no route, no config key, no Studio).
Script: `synthesis_consistency.py`, log: `output/synthesis_consistency.log`.

**Reference level: none.** The repository holds no experimental result and no other-code result for control
synthesis. The checks are analytic identities and internal consistency, so this section belongs under
"consistency" and is not a validation claim.

## Capability

| function | what it does |
|---|---|
| `lqr(plant, Q, R, N)` | `u = -K x`, Riccati `P`, closed-loop poles (`scipy.linalg.solve_continuous_are`) |
| `kalman(plant, W, V)` | observer gain `L = P C' V^-1` |
| `lqg(plant, Q, R, W, V)` / `lqg_design` | output-feedback controller as a FLAAP `StateSpace` (inputs = measured outputs, outputs = control inputs); plugs into `ase.feedback` / `ase.connect` / `ASEModel.margins` |
| `hinf_state_feedback(plant, Bw, Cz, Dzu, gamma=None)` | full-information H-infinity state feedback, gamma bisection to 0.5 %, general cross term `Dzu'Cz` |
| `hinf_norm(sys)` | sigma-max grid + golden-section peak polish, or Hamiltonian bisection |
| `closed_loop_poles`, `output_weight`, `is_stabilizable`, `is_detectable` | helpers |

Conventions: `u = -K x`; the controller contains the sign (positive interconnection in `ase.feedback`); the loop is
broken at the plant input (`L = -K_c G`, as in `flaap.ase`). Assumptions and refusals are in the module docstring;
violations raise `flaap.errors.InputError` with `field_name` and `hint`.

## Checks

| id | check | criterion |
|---|---|---|
| a | scalar LQR vs closed form `P = r (a + sqrt(a^2 + q b^2/r))/b^2`, `K = bP/r` (5 plants) | 1e-10 |
| b | LQG separation: closed-loop poles = LQR poles U Kalman poles (SISO-noise case, and 2-input / 3-output case with `D != 0`) | 1e-8 |
| c | scalar H-infinity `gamma_opt` closed form (derived in the log / script), 5 plants incl. unstable | within the bisection tolerance |
| c | 4-state lightly damped 2-mode plants (stable; flutter-unstable pair; cross term `Dzu'Cz != 0`): achieved norm <= gamma (1 %), stable, grid and Hamiltonian norms agree, gamma below the bracket is refused | see log |
| c | LQR stabilises a 2-mode plant with one right-half-plane pole; H-infinity solver at gamma = 1e6 reproduces the scipy LQR gain | stable; 1e-6 |
| d | real FLAAP ASE plant: Vasconcellos/Conner section with flap at 12 m/s (open loop flutter pair), LQR and LQG (pitch + plunge measured), loop margins with `ase.loop_margins` / `ASEModel.margins`, LQR guaranteed margins (GM <= 1/2, PM >= 60 deg) | stable, Nyquist consistent |
| e | refusals: not stabilizable / detectable, `R <= 0`, indefinite `Q`, `Dzu` rank deficient, gamma < gamma_opt, bad names | `InputError.field_name` |

The plant of (d) is built with existing API only: `section_system(vasconcellos2016(), flap="control")`,
`ASEModel(..., [Actuator.second_order("beta", 30 Hz, 0.7)], sensors, rho).plant(12.0, gust=False, extra_outputs=[])`.
Runtime of the whole script about 2 s.

## Limits (stated, not hidden)

* For an unstable plant `gamma_opt` is an infimum: the gain grows without bound as gamma approaches it; use
  `gamma = 1.05 gamma_opt` for a usable gain.
* H-infinity here is state feedback (full information). Output-feedback H-infinity (two-Riccati DGKF) is not implemented.
* No frequency weighting, no gain scheduling, no discrete-time version.
* The `validation/_layout.py` registry does not exist in the tree; register the case (`CASES`, `FILE_CASE`) when it returns.
