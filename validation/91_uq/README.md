# Uncertainty propagation of flutter margin (consistency)

Module: `flaap/uq.py` (Monte Carlo over modal-parameter scatter on top of `flaap/margin.py`).
Script: `python validation/91_uq/uq_consistency.py` (about 85 s; log in `output/uq_consistency.log`).

**Reference level: none.** There is no experimental and no other-code reference for uncertainty propagation in
this repository; the checks below are code-internal consistency checks (analytic scaling, first-order
propagation, identity under zero perturbation) and are not a validation against measurement. Aerodynamic
uncertainty is not part of the model; only generalized stiffness / mass of the retained modes are perturbed.

Case: Goland wing, `configs/flutter/ex1/config_goland_pk.txt`, DLM + PK, sea level, M = 0, V = linspace(60, 260, 101) m/s.

| check | result |
|---|---|
| b) zero perturbation: Goland pin 153.2855 m/s TAS, 11.24785 Hz; std 0 | 153.2855 m/s, 11.24785 Hz (relative difference 1.6e-7 / 3.0e-7); std 0 |
| a) global stiffness (1+d), mass fixed, V_F ratio vs sqrt(1+d), tolerance 0.5 % | worst 0.0025 % on the fixed grid (d = -0.10 ... +0.20); 0.000 % on a grid scaled with sqrt(1+d) |
| c) 2 % lognormal global stiffness, n = 200, seed 0: mean / std vs first-order | mean +0.011 %, std -3.7 % (sampling error of a std at n = 200 is ~5 %); sample-wise deviation from V0 sqrt(s_i) at most 0.003 % |

Layout note: `validation/_layout.py` (CASES / FILE_CASE) is not present in this working tree, so the case is not registered there yet.
