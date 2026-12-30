# FLAAP output format

Every launcher run writes one folder (`output_dir`, default `output/<config stem>`).
Results are **plain-text files in the same `key value` grammar as the input configs**
(AI-CAE4ALL style). You can read them in any editor, diff them and grep them. Coordinates
are in metres; x points downstream, y to the right (span) and z up.

FLAAP Studio, the tests and the white paper all read these files with one parser,
`flaap.io.results_txt.read_result(path)`. It returns the same dictionary as the former JSON
contract. To get JSON as well, add `output_json true` to the config. To convert one file
on the command line, run `python -m flaap.io.results_txt output/<run>/flutter_pk.txt`. It prints JSON.

## Text format (`flaap-txt 1`)

```text
% ==========================================================================
% FLAAP result file  flutter_pk.txt
% Goland wing - PK flutter
% written 2026-11-26 14:02:11  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          flutter
title         "Goland wing - PK flutter"
method        pk
density       1.225
names         "mode 1", "mode 2", "mode 3", "mode 4"
branch_base   1

% branch = 1-based branch number (its V-g table is branch.<branch>)
table points records
      kind  branch  velocity  freq_hz        k  density
   flutter       2  153.2871  11.2702  0.4253    1.225
end

% branch 2: mode 2
table branch.2
        V          g   freq_hz         k
       60  -0.01523     7.712    0.2563
      ...
end
```

### Rules

* **Lines and comments.** Each line holds one `key value` pair. `%` starts a comment line and `#` starts an inline comment.
* **Nesting.** A dotted key stands for a nested value. `summary.flutter_pk.velocity 153.29` reads back as
  `{"summary": {"flutter_pk": {"velocity": 153.29}}}`.
* **Values.**
  * Comma-separated values form a list. `[x]` is a one-element list and `[]` is an empty list.
  * `true` and `false` are booleans.
  * `none` marks a missing value.
  * `nan`, `inf` and `-inf` are the non-finite floats (outside tables they read back as float NaN / ±inf; a JSON consumer must map them, e.g. to `null`).
  * A string is put in `"..."` quotes in two cases: when it would otherwise read as a number, boolean or list, and when it contains `,`, `#` or `"`.
* **Tables.** A `table <name> [records|matrix]` … `end` block holds an array.
  * The first line names the columns. The rows below are separated by whitespace.
  * In a table, `nan` marks a missing value, and a string with spaces is quoted.
  * A `records` table reads back as a list of dicts. A `matrix` table reads back as a list of rows. A plain table holds column data, which the reader for that file kind interprets.
* **Numbered tables.** `shape.N`, `aero_h.N`, `cp.N` and `branch.N` give one table per mode, reduced frequency or branch. N starts at 1.
* **Precision.** Scalars are written at full precision, so they round-trip exactly. Data tables use 5–8 significant digits.
* **Node numbers in `modes.txt`.** Nodes are numbered from 1. The connectivity tables use the same numbers, and the reader converts them back to 0-based indices.

## Always written

| file | content |
|---|---|
| `config_resolved.txt` | the resolved config (user keys and defaults of the keys this route / mode reads; path keys relative to the folder of this file; the mode of the model that actually ran), which re-runs as is with no preflight error or warning; `% note:` header lines name keys left out because the run ignored them |
| `results.txt` | the run record (see below) |
| `log.txt` | solver log (stage lines read `[stage i/n] name`) |
| `progress.txt` | where the run is (kind `progress`), replaced atomically while the run is going: `state` (`running`, `finished`, `failed`), `stage` (plain name, e.g. `Aerodynamic matrices`), `stage_index` / `stage_count` (the stage plan of the route is known at its start), `item_done` / `item_total` / `item_what` (the loop inside the current stage, e.g. reduced frequencies or gust gradients; cleared at the next stage), `elapsed_s` [s]. A value that does not apply reads `none`; a stage outside the plan has no index or count. The file ends `state finished` or, when the run stops on an error, `state failed` |
| `figures/*.png` | matplotlib figures (unless `plots false`); mode shapes are six per figure: `modes.png`, `modes_2.png`, … |

### `results.txt` (kind `results`)

```text
kind          results
title         "Goland wing - PK flutter"
model         flutter
mode          pk
status        ok                 % or error; then `error` holds the traceback
elapsed_s     4.6
created       "2026-11-26 11:23:18"
config        C:/.../config_goland_pk.txt
summary.frequencies_hz      7.67, 15.24, 38.85, 55.36
summary.flutter_pk.kind     flutter
summary.flutter_pk.velocity 153.29

table artifacts records
           file   kind  title
      modes.txt  modes  "Mode shapes and frequencies"
  ...
end
```

`artifacts[].kind` is one of `config, modes, aero_mesh, cp, gaf, flutter, timehist, freqresp,
curves, tsd_steady, nodal_loads, study, table, text, figure`. Viewers choose how to display a file from this kind.

A run that stops because of an input (a value the check could not judge before the model was built, e.g. a node
id of a file model) writes no traceback: `error` is one sentence in the words of the settings, `error_field` the
config key to change, `error_hint` a config-syntax example and `error_code` `RUN-INPUT`. `progress.txt` carries
the same four keys, and `log.txt` the lines `ERROR: <sentence>`, `  Field: <key>`, `  Example: <hint>`. An
unexpected error keeps its traceback in `error`.

## Structural and aerodynamic model

### `modes.txt` (kind `modes`)

| item | content |
|---|---|
| `name`, `structure`, `n_modes`, `n_nodes` | model name, structure source and sizes |
| `table modes` | `mode label freq_hz omega_rad_s gen_mass shape_scale` |
| `units` | optional: unit system of the file (`si`, `mm_tonne_s`, `in_lbf_s`, ...). FLAAP writes SI and omits the line; `structure modal_txt` reads it |
| `table nodes` | `node x y z [id]`: structural node coordinates; `id` = node id of the source FE model, written when the model has ids (Nastran, ANSYS, CalculiX, imported files, ...) |
| `table edges` / `quads` / `tris` | connectivity in 1-based node numbers, whichever exists |
| `table shape.N` | `node ux uy uz [rx ry rz]`: translations of mode N, normalised to max \|u\| = 1; physical shape = `shape.N` × `shape_scale` of mode N. `rx ry rz` (nodal rotations, same scaling) are written when the model has rotation DOFs with nonzero values |
| `table aero_h.N` | `box h1 h2 h3 h4`: normal displacement of the 4 corners of each aero box, from the spline, normalised to max \|h\| = 1 |
| `aero_scale`, `aero_names` | per aero mode: the factor that restores the physical `aero_h.N` (× `aero_scale[N]`), and the mode labels (the modes the aerodynamics uses, after `mode_symmetry` selection) |

With these factors a modal time history η(t) (`timehist_*.txt`, series `eta:<mode>`) becomes a physical
displacement: w = Σ η_i · `aero_scale`_i · `aero_h.i` on the boxes, u = Σ η_i · `shape_scale`_i · `shape.i` at the nodes.
Older files without the factors are read with them missing (Studio then shows only the normalised shapes).

**Neutral modal import format.** `structure modal_txt` reads a `modes.txt` back as the structural model
(`configs/modal/ex15`, `examples/modal_txt/README.md`), and it is the recommended way to bring modes from any
other tool into FLAAP. Only `table modes` (`mode freq_hz gen_mass`, `label` optional), `table nodes` and one
`table shape.N` per mode are needed; `units`, `id`, `rx ry rz`, `shape_scale` and the connectivity tables are
optional, the aero tables are ignored. `gen_mass` is the generalized mass of the shape as tabulated × `shape_scale`
(1 when the shapes are mass-normalised in the file units); `nan` falls back to the `modal_mass` rule of the
importers. Shapes are written with 10 significant digits and frequencies / coordinates with 12
(`flaap.io.modal_txt.write_modal_txt` can write more).

### `grid_forces.csv`: grid point forces of the modes (modal, `grid_force_balance true`)

One row per mode, grid and contribution: `sample` (mode number), `grid`, `source` (`elastic`, `inertia` with the `element` id; `spc`, `autospc`, `mpc`; `residual`), `Fx Fy Fz Mx My Mz` on the grid in basic axes and the units of the deck, for generalized mass 1. The rows of a grid without `residual` add up to `residual`, which is zero at a free grid. `results.txt` holds `grid_force_balance.relative_residual` per mode (norm of the residual / norm of the elastic forces).

### `gvt.txt` (kind `gvt`): ground vibration test against the model (modal / correlation, modal / update)

| item | content |
|---|---|
| `test_modes` | the test modes used, by their number in the test file |
| `table pairs` | `test_mode test_hz model_mode model_hz error_percent mac [start_error_percent start_mac] [test_damping]`: one row per test mode that found a partner; error = (model - test) / test; the `start_*` columns (update only) are the values before the fit; `test_damping` is the damping ratio of the file, when it has one |
| `model_modes_without_test` | model modes that no test mode was paired with |
| `table mac`, `table auto_mac` | matrix, test modes in the rows and model modes (`mac`) or test modes (`auto_mac`) in the columns |
| `table points` | `point x y z node distance agreement`: each measured point in the model axes [m], the nearest structural node, their distance [m] and the agreement of the shapes at that point over all pairs (COMAC, 1 = same) |
| `measured_frequencies` | the pairs as a ready-made config line for any other analysis of the same structure |
| `target`, `table parameters` | update only: what was fitted (test file or list of frequencies) and `name start updated change_percent remark` |
| `sensitivity_modes`, `table sensitivity` | update only: relative change of each frequency per relative change of each parameter, modes in the rows, parameters in the columns |

An update also writes `updated_structure.txt`: the fitted settings as config lines, to paste into the config of any other
analysis of the structure. Figures: `figures/gvt_mac.png`, and for an update `figures/gvt_errors.png`. When the update has
only `measured_frequencies` as its target there are no measured shapes: `mac` then compares the modes of the fitted
model with those of the start model, and there are no `auto_mac` and `points` tables.

### `aero_mesh.txt` (kind `aero_mesh`)

The key-value lines are `surfaces`, `symmetry`, `bref`, `mach`, `controls` and `n_boxes`.
Then `table boxes` has the columns `box surface area xc yc zc x1 y1 z1 … x4 y4 z4 ctrl:<name>`:

* The corners are ordered root-LE, tip-LE, tip-TE, root-TE.
* `surface` is the 0-based surface index.
* `(xc, yc, zc)` is the 3/4-chord collocation point.
* `ctrl:<name>` is `true` when the box is part of that control surface.

## Unsteady aerodynamics

### `cp.txt` (kind `cp`)

The key-value lines are `mach`, `bref`, `modes`, `k` (a list) and `n_boxes`. `modes` holds nm + 1 labels; the last one is `gust` when a gust column is present.
Then there is one `table cp.N` for each reduced frequency k_N, with the columns `box re:<mode> im:<mode> …`.
Each value is the lifting-pressure jump ΔCp per unit generalized coordinate. For the gust column it is per unit gust angle.

A half model with `symmetry antisymmetric` and boxes in the symmetry plane y = 0 (a centreline fin or tail) adds a `note` key. Such a box is its own mirror image, so the image doubles its influence and its solved ΔCp is half the physical pressure jump. Q and the loads refer to the modelled half, like every other box. The note names the surfaces and the number of boxes (`centreline_cp_note` in `flaap/aero/gaf.py`). The key is absent for other cases. `symmetry symmetric` with such boxes is refused earlier, because the AIC matrix is singular.

Three routes write a steady (k = 0) `cp.txt` whose columns are not only modes:
- `model aero` (steady VLM, rigid planform): the columns are `load case` (ΔCp of `alpha` + `deflections` + camber,
  angles already in radians), then `alpha` and each control per radian, then `camber` (the ΔCp of the `airfoil` /
  `airfoilN` mean lines at zero incidence; only with camber), `twist` (the ΔCp of `incidenceN` + `twistN` at α = 0;
  only with an incidence or twist) and `jig` (their sum; only when both are present). The `load case` includes the
  whole jig shape. There are no structural mode columns: the static VLM
  uses no spline and no elastic modes (the planform may still come from the structure model).
- `model trim`, `mode control`: the columns are `flexible` and `rigid` (the ΔCp of the restrained wing at `velocity` for
  `amplitude_deg`, with and without the elastic deformation), then the control per radian.
- `model uvlm`, `mode steady`: one column `alpha <value> deg` per incidence of the `alphas` sweep (the box ΔCp at
  that incidence, positive for lift; boxes in the order of `aero_mesh.txt`). Summed over the boxes with their
  areas it gives the CL of `vlm_steady.txt`.

### `gaf_table.npz` / `gaf_table.txt` (kind `gaf`)

These files hold the complex generalized aerodynamic forces, normalised by the dynamic pressure (F = q Q(k) η):
`k` (nk), `Q` (nk, nm, nm) and the gust column `Qg` (nk, nm). They also store `mach`, `bref` and `names`.
The table has the same layout for every `aero_method` (`dlm`, `tsd`, `uvlm`, `machbox`, `piston`).

### `gaf_tables.txt` / `*.npz` (kind `gaf_table`, `gaf_save`): stored GAF tables for reuse

With `gaf_save auto` the run writes `gaf_tables.txt` in the output folder, with a path it writes that file (relative to the config; a `.npz` suffix gives the binary form, any other suffix the text form). It is read back with `gaf_file` (and `gaf_mach_interp linear` between stored Mach numbers). Both forms round-trip bit-identically. The text form follows the output grammar:
- **Header keys:** `kind gaf_table`, `format flaap-gaf 1`, `nsets` (one set per Mach number).
- **Per set `setN.*`:** `mach`, `bref` (the semi-chord of k = ωb/V), `nmodes`, `names`, `k_list`, `symmetry`, `method` (the aero method), `mesh_hash` (aero boxes and symmetry) and `modes_hash` (mode shapes on the boxes), `section_hash` (only for a TSD table computed with wing sections from `tsd_sections` or section files), `freq_hz` (structural frequencies of the modes, when known) and `gust` (whether the gust column is stored).
- **Tables:** `table "Q.N"` with the columns `ik row col re im` (one row per k index, row and column, full double precision) and, when `setN.gust` is true, `table "Qg.N"` with `ik row re im`.
- **Reuse check:** `gaf_file` compares the mode count, `bref`, Mach, k list, symmetry, aero mesh, mode shapes and TSD wing sections (by the hashes) with the case and stops with an error on any mismatch. The tables serve the flutter, gust and tsd flutter / gaf routes.
- **Panel pressures:** the loads of a gust run are integrated from the pressures on the panels. When the run that saves the tables has them, the `.npz` holds them as `setN_cp` (k, box, mode), `setN_cpg` (k, box) and, with bodies, `setN_body_cp` / `setN_body_cpg`; a text file gets them in `<name>_pressures.npz` beside it, so keep the two files together. `setN_key` ties them to the matrices: pressures of another table are not used. A gust run with load stations stops before the start when the file has no pressures (CFG-AERODB-032); without stations it gives the motion only.

**Own aerodynamic matrices** (`gaf_replace_file`): results.txt gets `summary.gaf_replaced` (which blocks were replaced and at how many reduced frequencies, e.g. `QHC at 17 of 17 k`) and `summary.gaf_replaced_change` (largest change of an entry, relative to the largest computed entry). `gaf_tables.txt` of the same run holds the computed tables, `gaf_table.npz` of a flutter run the tables that were used. The `QHHnnn` / `QHGnnn` matrices of FLAAP's own export (below) can be read back this way. Box pressures and everything integrated from them (cp, station loads, stresses) stay the computed ones.

### `aic_correction.txt` (kind `aic_correction`)

Factors of the correction to a target loading (`aic_correction`), one set per Mach number of the run.

- **Per set `setN.*`:** `method`, `level`, `mach`, `source`, `boxes`, `factor_min`, `factor_max`, `limited` (factors at `aic_correction_min` / `aic_correction_max`), `guarded` (boxes left uncorrected), `CLalpha_dlm`, `CLalpha_target`, `CLalpha_corrected` (area-weighted mean dCp per unit of the motion); `motion`, `values_per`, `corrected` (columns that use the correction) when `aic_correction_motion` / `aic_correction_modes` are not the defaults; `unsteady`, `k_list` for frequency-dependent factors.
- **Tables:** `strips.N` (section lift and centre of pressure: computed, target, corrected; smallest and largest factor of the strip) and `boxes.N` (computed and corrected dCp and the factor of each box).

### `vlm_steady.txt` (kind `vlm_steady`)

Steady VLM polar (`model uvlm`, `mode steady`): `alpha_deg`, `CL`, `CDi` (Trefftz plane), `Cm` (about `x_ref`,
nose up, divided by `c_ref`), the scalars `CL_alpha` [1/rad], `span_efficiency`, `aspect_ratio`, `s_ref`,
`c_ref`, `x_ref`, `x_ac`, `mach`, and the span loads `y_strip`, `cl_c` (nalpha x nstrip, local cl c / c_ref)
and `cl_local` (local section cl).

### `heating.txt` (kind `heating`): aerodynamic heating (aero / mode heating)

The free stream (`mach`, `alpha` [deg], `air`, `pressure`, `temperature`, `velocity`, `dynamic_pressure`, `reynolds_per_m`,
`total_temperature`), the settings (`flow`, `transition_reynolds`, `wall`, `wall_temperature` or `emissivity`), `units.*`, `notes`,
and three tables:

- `parts`: one row per surface side or body: `part`, `side` (`upper`, `lower`, `left`, `right`, `body`), `kind` (`surface`, `body`),
  the rows of `points` it owns (`first`, `count`, arranged as `rows` x `columns`), the largest heat flux `q_max` [W/m²] with its place,
  the highest wall temperature `Tw_max` [K], `heat_rate` [W] and `area` [m²]. The heat rate of a surface is the one of the modelled
  half, the heat rate of a body counts both halves.
- `stagnation`: rounded leading edges and noses: `part`, `at`, place, `radius` [m], `sweep_deg`, `q`, `h_c`, `Taw`, `Tw`.
- `points`: `part` (row of `parts`, from 0), `box` (row of `aero_mesh.txt` for a surface), `xi` (fraction of chord or body length), `x y z`,
  heat flux `q` (positive into the wall), film coefficient `h_c` with `q = h_c (Taw - Tw)`, recovery temperature `Taw`, wall
  temperature `Tw`, edge pressure, temperature and speed `p Te ue`, the Reynolds numbers `Re_s` and `Re_theta`, `turbulent` (0 / 1).

### `uvlm_wake.txt` (kind `uvlm_wake`)

Final wake of a time-domain UVLM run: `shape` (rows, columns, 3 per surface) and `surface<N>`, the wake node
coordinates (row-major, x y z per node). `free_wake` tells whether the wake was force-free.

### `tsd_steady.txt` (kind `tsd_steady`)

The key-value lines are `mach`, `cp_star` (the sonic Cp), `converged`, `residuals` (a list), `ny` and `nx`.
Then `table grid` has the columns `j i y x cp`. Each row is the upper-surface Cp at chordwise point i of span station j.

This file is also written for TSD GAF / flutter / gust calculations: it records the nonlinear mean flow
actually used for linearisation. `results.txt` reports `tsd_mean_converged`, `tsd_mean_iterations`,
`tsd_mean_residual`, `tsd_sonic_switches_held`, `tsd_grid`, and `tsd_max_linear_residual`. A failed
mean-flow solve retains its diagnostics but sets the run status to `error`; no flutter result is computed
from that state. `tsd_sonic_switches_held` > 0 means the Murman switch of that many shock points was
undecided (the iteration cycled between switch sets, each converged to round-off). The flow was accepted
with those switches held, and the unsteady linearisation uses the same switches.
`tsd_spline_nodes` is the number of structural nodes the mode shapes were splined from: for models with
more than 600 nodes this is a planform subset (the same one the DLM spline uses), otherwise all nodes.
`tsd_thickness_source_relative` is the net thickness source (sum of the sampled thickness slopes) as a fraction
of the sum of their magnitudes. For a closed section it is the sampling error at the round leading edge and
falls as the grid is refined; for a section with an open trailing edge it also holds the trailing-edge gap.
A lifting steady solve that does not converge from rest is restarted from the solution on a grid with half the
wing points (grid sequencing); a solve that still does not converge returns its smallest-residual iterate with
`converged false`.

With `tsd_reynolds` (boundary layer) the file also has `table boundary_layer` with the columns `j i y x` of the
grid and `dstar`, `theta` (displacement and momentum thickness [m]), `hbar` (transformed shape parameter) and `cf`
(skin friction coefficient; `nan` in the laminar part, negative where the flow is separated), and `*_lower` for the
lower surface of a lifting wing. `results.txt` then has `tsd_reynolds`, `tsd_reynolds_length` [m], `tsd_transition`
(x/c), `tsd_layer_iterations`, `tsd_hbar_max` and `tsd_separated_span_percent` (span stations with separated flow
on the worse surface; only when the coupled flow converged).

A `tsd_increment` region that is not a horizontal right wing (dihedral, fin, left wing) is computed in its own plane:
in its TSD tables `y` runs along the span from the root side and is not the global y; `log.txt` names the angle.

With `tsd_mean_file` (steady flow read from a file) `results.txt` has `tsd_mean_file` (file name),
`tsd_mean_quantity` (`mach`, `cp` or `phi_x`), `tsd_mean_points` and `tsd_mean_symmetric` (`true` when the file holds
the flow on one side of the wing only, taken as symmetric). The items of a computed mean flow
(`tsd_mean_converged`, iterations, residual, angle of attack, thickness) are then absent, because FLAAP did not solve it.
The file is a text file of points or, with `tsd_mean_grid`, a PLOT3D solution on that grid (`tsd_mean_quantity` is then
`cp`); `log.txt` gives the number of blocks and of blanked and repeated points left out.

With `tsd_static_q` (mean flow on the statically deformed wing) `results.txt` has `tsd_static_q` [Pa],
`tsd_static_iterations`, `tsd_static_tip_deflection` [m, up positive, mid chord], `tsd_static_tip_twist_deg` (nose up
positive), `tsd_static_CL_undeformed` and, when the wing has one, `tsd_static_divergence_q` [Pa]; a sweep over
`alphas` gives lists. `curves_tsd_static_deflection.txt` and `curves_tsd_static_twist.txt` hold the shape along the
span, the last station at the tip. The flutter route adds `tsd_static_q_critical`, the dynamic pressure of the
critical point: repeat the run with it until it agrees with `tsd_static_q`.

When the mean flow takes its sections from `tsd_sections` or from a section file in `tsd_thickness` /
`tsd_camber`, `results.txt` also has `tsd_sections` (the span stations and sections as used) and one entry per
station in `tsd_section_eta` (span fraction, 0 root, 1 tip), `tsd_section_tc_max` (largest thickness / chord),
`tsd_section_camber_max` (largest mean-line height / chord) and `tsd_section_removed_incidence_deg` (the
inclination of the chord line of a section file, positive nose up; it is taken out of the section and is not
applied to the wing, so it has to be entered as twist / incidence). `thickness` and `camber` then read
`sections`.

With `tsd_pitch_k` (forced pitch) the run also writes `tsd_periodic.npz` (Cp of both surfaces at every station: index 0
the mean, then the complex peak harmonics, `exp(+iωt)`) and `curves_tsd_pitch_yNN.txt` for up to four stations NN: the
first-harmonic Cp over x/c, in phase with the pitch angle and 90 degrees ahead of it, for the given amplitude
(`amplitude_deg` in the meta block). `results.txt` has `tsd_pitch_k`, `tsd_pitch_deg`, `tsd_pitch_axis_x`,
`tsd_pitch_order` (0 = small-amplitude response about the mean flow, the only one with a boundary layer),
`tsd_pitch_iterations` and `tsd_pitch_residual`.

### `tsd_unsteady.npz` (native TSD-grid pressures)

TSD GAF runs save complex pressure jumps `cp` with shape `(nk, ny*nx, nm)` and gust pressures `cpg`
with shape `(nk, ny*nx)`, together with `k`, `x` `(ny,nx)`, `y` `(ny,)`, `names`, `mach`, and `bref`.
The point order is span first, chord second. These are pressures on the TSD grid, not on the boxes in
`aero_mesh.txt`. The common GAF table therefore leaves its panel `cp`/`cpg` fields empty; combining
these pressures with DLM box areas or station loads would be incorrect. Modal gust response uses the
TSD `Qg` column. Pressure-to-panel load transfer and control-column coupling remain unsupported.

### `nodal_loads.txt` (kind `nodal_loads`)

Written by trim / mode loads. It holds the aerodynamic loads on the structural nodes, computed by the spline transpose `f = G_fᵀ (q ΔCp A)`. This is the same virtual work as the GAFs.
- **Key-value lines:** `meta.*` (velocity, q, nz, alpha_deg, lift, frame) and `check.*`. The `check` values are the force and moment about the origin, taken both from the box loads and from the nodal loads, plus `force_rel_error` and `moment_rel_error`.
- **`table nodes`:** columns `id x y z Fx Fy Fz Mx My Mz`, in aero axes and SI units (m, N, N m). Moments are non-zero only for beam splines.
- **Reading it back:** `read_result` returns `{id, xyz, F, meta, check}`.
- **Load card:** the same loads also go to `cload_file`. It is written in the structure deck's own node ids, axes (the inverse of `struct_mirror` / `struct_rotate`) and solver units: force unit `mass_scale·length_scale` N, moment unit `mass_scale·length_scale²` N m.
  - Default: a CalculiX `*CLOAD` card (default name `cload.inp`).
  - `structure nastran` (`.f06` or bulk deck): Nastran large-field `FORCE` / `MOMENT` cards of load set 1, CID 0 (default name `force.bdf`), for an `INCLUDE` in the bulk data. The summary key `cload_format` is `ccx` or `nastran`.
- **Refusal:** the loads are refused (error, no file) when the box normals of one spline differ by more than 1 degree from its plane (`PLANE_TOL_DEG` in `flaap/structures/spline3d.py`): one global plate spline over a wing and a fin, or a beam spline on a dihedral wing. The planar spline would lose the out-of-plane lever arms and the nodal loads would not keep the force and moment of the box loads. The message names the fix (`spline_scope surface`, a plate spline, or a model without dihedral). A 3-D volume spline is not checked.
- **Inertia relief:** the card holds aerodynamic loads only. Its comment gives the gravity card in the deck's units and axes: `*DLOAD / Eall, GRAV, n_z g, direction` (ccx) or `GRAV, SID, 0, n_z g, direction` (Nastran; combine it with set 1 through a `LOAD` card).

### `loads_<run>.txt` (kind `loads`): net structural loads

Written with `loads_output true` (keys in `flaap/launcher/loads_spec.py`) by the gust, trim, maneuver and transient routes. The loads are net: aerodynamic box pressure forces plus the nodal inertia −M Φ η'' (rigid-body and n_z g included) of the structure's FE mass, summed at the stations (`stationN`). The method of the file is `loads_method`: `fsm` (force summation, default), `mdm` (mode displacement, T K Φ η) or `mam` (mode acceleration, with inertia relief on a free-free model); several methods can be listed or `all`. Components are `Fx Fy Fz Mx My Mz` in the global aero axes about the station point, plus `Mb` and `Mt` (bending and torsion about the station axes `e_b = normal × e_z`, `e_t = normal`). The files are:

| file | route | content |
|---|---|---|
| `loads_gust.txt` | gust discrete | peaks with their time and the correlated loads of the station, the ± envelope, `method_comparison`, `critical_sets` (the nodal load sets written as `loads_set_<station>_<comp>_<max or min>.bdf` or `.inp`) |
| `timehist_loads_gust.txt` | gust discrete | station load histories of every method |
| `loads_total_<run>.txt`, `timehist_loads_total_<run>.txt` | gust discrete, maneuver, transient with `initial_trim` | trimmed flight + increment. `peaks` (each peak with its time and the other components at that time), `envelope` (`trim`, `max`, `t_max`, `min`, `t_min`; a discrete gust counts with both signs), `trim` (the station loads of the trimmed flight), meta `initial_trim` and `nz_trim`. The method `fsm` sums the air load of the boxes beyond the cut in both parts, so its trim part can differ from `fsm` of `loads_trim.txt`, which sums the grids; `mdm` and `mam` are the same in both files. The trim run itself is in `cases/initial_trim/`, and `results.txt` has the envelopes under `loads_total` |
| `loads_turbulence.txt` | gust continuous | σ (Ā), N0, correlation coefficients, design values with their correlated loads, equal-probability ellipses; same method, frequency lines and structural damping as `results.txt` (`turbulence_method`, `turbulence_frequencies`, `structural_damping_g`) |
| `loads_trim.txt` | trim static / loads | `totals` (aero, inertia, net) and the support reaction (`reaction.*`, `equilibrium_note`), `stations` rows `station part method Fx … Mt` with `part` = `aero`, `inertia`, `net` (fsm and mam) and `elastic` (mdm); `load_set_files` (`loads_set_net_static.bdf` or `.inp`) |
| `loads_maneuver.txt`, `loads_maneuver_nose_down.txt` | maneuver | `peaks`, `envelope` |
| `loads_transient.txt` | transient | `peaks`, `envelope`, `method_comparison` |

- **Key-value lines:** `kind loads`, `case`, and `meta.*`: `kind_of_loads` (`net (aero + inertia)`, or `aero only` when the structure has no nodal mass: a modal-only import such as an `.f06` gives loads labelled `aero`, never `net`), `methods`, `net`, `mass_source` and `mass_note`, `included`, `excluded` (modal damping forces; with bodies also the fixed zona6 bodies), `bodies`, `axes`, `station_axes.<station>` (point, normal, bending axis), `half_model`, `notes` and, for maneuver / transient, a `note` (the loads are incremental from the trimmed initial state; add the 1 g trim loads for the totals).
- **`table peaks`:** one row per `method station component extreme` (`max` or `min`) with `t`, `value` and the correlated `Fx … Mt` of the station at that time. **`table envelope`:** `method station component max t_max min t_min max_both_signs min_both_signs` (the last two are the ± envelope for the symmetric gust, where the load can have either sign).
- **`table method_comparison`:** `station component peak_<method>` for each method of the run.
- **Summary:** gust writes `summary.loads_net` `{file, method, net, mass_source, peaks.<station>_<component>.{max, t_max, min, t_min}}`; maneuver and transient nest the same under the run name (`loads_net.maneuver`, `loads_net.maneuver_nose_down`, `loads_net.transient`) and add `methods`. Trim static / loads write `loads_net` `{file, net, mass_source, net_sum, equilibrium_residual, load_set_file, stations.<station>.<Fx … Mt>, stations_note}`: `stations` are the `net` / `fsm` rows of `loads_trim.txt`, the loads of the grids (air load after the spline transpose plus the grid inertia, moments about the station point), which are the station loads of the load set file and of the element stresses. The trim's own `summary.loads` (`<station>.<comp>`, used by `trim_constraints` / `trim_load_weights`) sums the box forces beyond the cut with the same grid inertia; the two differ by the air load the spline puts on grids on or before the cut. Trim static also writes `station_ref.<station>` and `root_loads_ref` / `root_loads_surfaces` (the moment point of `root_loads`, the local quarter chord of span cut `span01`). Without a mass model the summary has `loads_net` `{net false, note}`.
- **Limits.** Station loads integrate the lifting-surface boxes outboard of the station and the nodal inertia. The force of a support outboard of the station (constrained grids, a spring to ground, a nonlinear element to ground) is not in them; the run then warns that they are not the internal load at the cut, one message for all stations concerned. Body loads (`bodyN`; `aero_method zona6`, and `sonic` / `zona7` from Mach 1 up, where `summary.body_method` is `axis doublets` or `slender`): `meta.bodies` says what holds. The station loads of the trim, maneuver, transient and gust routes and the nodal load sets (`critical_load_sets`, element stresses) include the body panels beyond the cut when the body is attached to a grid, fitted to at least 4 structural nodes or moved by the modes, and leave out the carry-through wing boxes inside the body. The panels of a body on a straight line of grids count where their point on that line lies, as its mass does. Span loads, automatic span stations, and stations or monitor points that name surfaces or boxes, are lifting-surface boxes only (`summary.station_loads_body` repeats this). In the trim route `summary.body_loads` gives the resultant of the bodies. For a case without bodies `meta.bodies` states that the station loads integrate the lifting-surface boxes only. Modal damping forces are in none of the three methods.

### `survey_cases.txt`, `survey_loads.txt`, `vn_diagram.txt`: load survey (trim / mode survey)

- **`survey_cases.txt`** (kind `survey_cases`): `n_cases`, `n_trimmed`, `meta.*`, and `table cases records`, one row per flight case: `case source altitude_m V_tas V_eas mach q_Pa nz alpha_deg <control>_deg root_Fz root_Mx root_My at_limit status reason` (`source` = `level`, `maneuver`, `gust` or `given`; `mach` = Mach number of the aerodynamics used; `max_stress_Pa` with `element_stress true`). A case that cannot be trimmed keeps its row: `status` says `failed` and `reason` why; the others still run.
- **`cases/<case>/`**: the complete output folder of each trim (the same files as trim / static).
- **`survey_loads.txt`** (kind `survey_loads`): `table envelope records` `load max max_case min min_case` for every station load and hinge moment (station loads: the trim's box sums, `summary.loads` of each case); `table span_envelope records` the same for the automatic span stations; with `loads_output true` `table net_envelope records` for the station loads of each case's nodal load set (`loads_net.stations` of `cases/<case>/results.txt`, the grid loads). `survey_cases.txt` then has a `load_set` column (`cases/<case>/loads_set_net_static.bdf` or `.inp`) and the summary `net_envelope.<load>`.
- **`vn_diagram.txt`** (kind `vn_diagram`, with `survey_source vn` or `both`): `table diagrams records` per altitude (`n_max n_min VS1 VA VG VC VD`, the gust alleviation factor `K_g`, mass ratio `mu_g`, lift slope, derived gust velocities and load-factor increments), `table lines records` `altitude_m line V_eas n` (the curves of the diagram) and `table points records` `altitude_m point kind V_eas n` (the trimmed corners). Speeds are m/s EAS.
- **`spanload_survey.txt`**: the `spanload` layout with the case number in the place of the time.
- **Figures:** `figures/vn_diagram_h<altitude>.png`, `figures/survey_root_Mx_My.png` (bending against torsion of every case), `figures/spanload_survey.png`.
- **Summary:** `n_cases`, `n_trimmed`, `cases_failed`, `mach_numbers`, `vn.*`, `envelope.<load>`, `root_envelope.<component>`, `critical_cases.<case>` (the loads whose extreme the case gives) and `max_stress`.

### `element_stress.txt` (kind `element_stress`): element stresses (trim static / loads / survey, gust, maneuver, transient, ase force, `element_stress true`)

The finite element model is solved for the aerodynamic, inertia and applied nodal loads together; it is not the stress of the modal deflection. `solution` says how the model is held: `restrained static solution`, or `inertia relief` for a free-flying model (`unbalanced_load_share` = the share of the load that the rigid-body inertia did not balance; near 0 for a good trim).

- **Axes:** shell results follow **Nastran's element axes**: z the element normal; CTRIA3 x from the first to the second node; CQUAD4 (and plate / mesh quads) x = the bisector of the angle between the diagonals G1→G3 and G4→G2 (QRG, CQUAD4), y = z × x. For a skewed quad this is a few degrees off the edge G1→G2 (HA144C swept plate: 1.3 to 7.1°; before 2026-12-23 the table was in the G1→G2 axes). `bottom` / `top` = the −z / +z face. Stresses in Pa, shell resultants N in N/m and M in N. **`Mx My Mxy` carry the Nastran sign, M = −∫σ z dz** (the MX MY MXY of the QUAD4 FORCES table; up to 2026-12-22 FLAAP printed +∫σ z dz): a face in tension at +z gives a negative `Mx`. `N` (`Nx Ny Nxy`) and `Q` keep the usual sign (N = ∫σ dz, Q = S γ). Bars keep their own axes.
- **`table shells`:** `element von_mises von_mises_bottom von_mises_top principal_max principal_min sx_bottom … txy_top Nx Ny Nxy Mx My Mxy Qx Qy x y z` at the centroid. `Qx Qy` [N/m] = transverse shear force per length (a vector in the axes above), S times the MITC4 assumed shear strain at the element centre (CQUAD4 and plate quads; blank = `nan` for CTRIA3, which has no centre shear strain in the stress recovery). It balances the load across every strip of elements, but on a coarse mesh the value of a single element is rough: on a swept plate of 4 x 7 elements under uniform pressure it is within about 5-7 % (rms) of the largest shear force away from the edges and 11 % with the edge elements; compare two mesh densities before a single value is used. Layered shells give their stresses in **`table plies`** (material axes of each ply).
- **`table bars`:** `axial_force shear_1 shear_2 torque` and the end moments `moment_1a moment_2a moment_1b moment_2b` in the **Nastran FORCES IN BAR ELEMENTS sign convention** (plane 1 = bending moment about the element z axis, plane 2 about the element y axis, both as the section moment on a +x face; end A / B; checked against the MSC .f06 of CoFE 002 / 003, where the four values have the same sign as printed). `axial_stress` = N / A. `stress_max`, `stress_min` = the extremes over the recovery points of both ends. Per end (`sa_max sa_min sb_max sb_min` = Nastran SA-MAX, SA-MIN, SB-MAX, SB-MIN) and, for PBAR / PBEAM sections, `sa1 … sa4` / `sb1 … sb4` at the recovery points C, D, E, F: normal stress **including the axial stress** (the SXC … SXF of a CBEAM; the SA1 … SA4 of a CBAR in the .f06 are the bending part only, = `sa_k - axial_stress`). Sections without recovery points (PBARL: corners) give only the max / min columns.
- **`table rods`, `panels`, `solids`:** rods the axial stress, shear panels the shear stress, solids the six components and von Mises.
- **`table critical`:** the elements with the largest stress of each group.
- **Summary `element_stress`:** `max_stress critical_group critical_element max_displacement solution unbalanced_load_share groups`, and with `stress_allowable` the `margin_of_safety` = allowable / stress − 1.
- **Responses over time** (gust discrete, maneuver, transient, ase force): the same tables with every element at the instant of its largest stress: columns `t` [s] and, with several gust lengths or runs, `run`. The static solution is made for the nodal loads of the whole response (air loads, inertia, applied loads, force effectors, store weight and inertia), as a superposition of a few load vectors (`load_vectors`), so the stresses do not depend on how well the modes describe them. `basis` says what they are measured from: increments to the steady flight, or total stresses with `initial_trim`. **`table outputs`** has the largest and smallest value of each `stress_outputs` entry with its time and run, and `timehist_element_stress.txt` their histories in the run with the largest stress. Summary additions: `t run basis total outputs.*` and, in ase force, `max_stress_fixed_controls`.
- **Continuous turbulence:** design stress = `U_sigma` × RMS per 1 m/s of gust of every component (von Mises: root mean square of the von Mises stress; both without a sign). `table outputs`: `A_bar N0 design` of each entry.
- **Imported modes** (`mode_stress_file`): `solution` = sum of the stresses of the imported modes, `modes` = their number. The tables follow what the file holds: `shells solids bars rods` as above, `layers` (composite plies: `element ply ...`), `points` (stress points without a known element type) and `quantities` (named results that are not stresses, in SI units, not part of `critical`). A file of a program with named elements gives names in the `element` column; coordinates are left out where the file has none. The sum of the modes misses what the left-out modes carry: take enough modes. The summary of such a run has `mode_stresses`, `mass_matrix`, `mass_matrix_mass_kg`, `mass_matrix_modal_error` (largest relative error of the generalized masses against the mass matrix) and `modal_matrices`.
- **Limits of the responses over time:** not with `nonlinearN` elements or springs in the actuator hinge, not for a half aerodynamic model on a full-span structure; the inertia of a control surface turning about its own hinge is left out.
- **Not included:** thermal loads and buckling.
- **`model modal`, `mode static`:** the same file for the loads of a Nastran deck (its SUBCASE's LOAD set; no aerodynamics, `solution restrained static solution`).

### `static.txt` (kind `static`): static solution of a Nastran deck's own loads (modal / mode static)

`subcase load_set spc_set`, `external_work` = ½ Fᵀu [J] (the EXTERNAL WORK of a Nastran .f06), `load_resultant` = Fx Fy Fz [N], Mx My Mz [N m] about the basic origin, `units.*` (the unit of each column and value), **`table displacements`:** `grid t1 t2 t3 r1 r2 r3 x y z` in the basic axes of the deck (m, rad; not the grids' CD frames; `x y z` = the grid position [m]), and the element outlines `quads`, `tris`, `edges` (0-based rows of the displacements table, as in `modes.txt`; Studio's Deformed shape view and the element-stress card draw them). **Summary `static`:** `file subcase load_set max_displacement max_displacement_grid external_work load_resultant`. The element stresses go to `element_stress.txt`.

### `matched_filter.txt` (kind `matched_filter`): worst gust of each load (gust / mode matched_filter, ase / mode matched_filter)

- **`table loads records`:** `load peak U_sigma_A_bar A_bar time_integration_peak gust_max gust_min`: the largest load of any gust with the design turbulence energy (= `U_sigma` × `A_bar`), and the peak found when that gust is integrated in time (a check of the whole chain). ase / matched_filter adds `peak_open` (the largest load without the controller, each load against its own worst gust) and `reduction` = 1 - `peak` / `peak_open`.
- **`table correlated records`:** every target load at the instant of the peak of `matched_load`. The gust with the opposite sign gives all loads with the opposite sign.
- **`timehist_matched_<load>.txt`:** the gust velocity and the loads over time. Summary: `matched_filter.<load>`.

### `monitors_<run>.txt` (kind `monitors`): Nastran monitor points

Written by the gust (`monitors_gust.txt`, `monitors_turbulence.txt`), maneuver (`monitors_maneuver.txt`, `monitors_maneuver_nose_down.txt`) and trim static (`monitors_trim.txt`) routes when the structure deck (`structure nastran` bulk deck, `bulk_file`) or the `aero_deck` holds `MONPNT1` cards, unless `monitor_points off` (key in `flaap/launcher/loads_spec.py`; reader `flaap/io/nastran_monitors.py`). Each MONPNT1 is computed by FLAAP from its own analysis, about the monitor point (X, Y, Z in frame CP), with the components of `AXES` in the output frame CD:

* `AECOMP ... SET1` (structural grids): the aero box forces moved onto those grids by FLAAP's spline transpose G_fᵀ (the same transfer as `nodal_loads.txt`) plus the inertia −M Φ η'' of those grids (rigid-body motion and, in trim, n_z g included). The value depends on how the spline distributes the box loads onto the grids (deck SPLINE1 / 2 / 4 with `aero_deck`).
* `AECOMP ... CAERO` (every box of the CAERO1 panels) / `AELIST` (listed boxes): the box forces q ΔCp A n (aero only).
* `AECOMPL`: union of components.

The outputs are `<monitor>.<comp>.aero`, `.inertia` and `.total` (Nastran AEROSG2D / INERTIAL / TOTAL; `<comp>` = `Fx Fy Fz Mx My Mz` = Nastran CX CY CZ CMX CMY CMZ in the CD frame; N and N m, SI). Without a nodal mass model (modal-only import such as an `.f06`) only `.aero` is written. In the gust and maneuver routes the histories are also in `timehist_<run>.txt` (and the turbulence realisation); they are not in the summary `peak` / `critical_H` / gust envelope (the station outputs keep the choice of the critical gradient). A monitor named like a station becomes `mon_<name>`. zona6 body panels are in no monitor (lifting-surface boxes only).

- **Key-value lines:** `kind monitors`, `meta.axes`, `meta.parts`, `meta.note` and the run values (`meta.H`, `meta.Uds`, `meta.V`; `meta.nz`; `meta.U_sigma`, `meta.L`).
- **`table monitors records`:** `monitor card aecomp set n_grids n_boxes x y z cp cd components missing_grids label` (point in the case axes, SI; `missing_grids` = set grids that are not nodes of the FLAAP model and are left out, also a warning).
- **`table peaks records`** (time response): `monitor component part max t_max min t_min` of the time history (gust: of the critical gradient H).
- **`table statistics records`**: gust discrete `envelope_max envelope_min critical_H` over every gradient H; turbulence `A_bar N0 design_increment` (= A_bar U_sigma).
- **`table values records`** (trim): `monitor component aero inertia total`.
- **Summary:** `summary.monitor_points.<run>` `{file, monitors}`.
- **Not computed** (listed in the log and as a notice): MONPNT2, MONPNT3 (internal loads of a grid / element set), MONDSP1, MONSUM*. The transient route does not compute monitor points yet.

## Flutter

### `flutter_<method>.txt` (kind `flutter`), method = `pk | k | p | g` (also `whirl`, `open`, `closed`)

| item | content |
|---|---|
| `method`, `method_title` | short key and full title |
| `density`, `bref`, `g_struct`, `names`, `n_velocities` | flight and reference data, branch names |
| `v_per_branch` | `true` when each branch has its own velocity grid (K method) |
| `branch_base` | `1`: branch numbers in every table and key of the file (`points`, `crossings`, `point_modes`, `branch.N`, summary keys) count from 1, so branch 2 is `names[1]` and table `branch.2`. Files written before this key existed count from 0 in `points` / `crossings`; `read_result` shifts them, so readers always get 1-based numbers |
| `table points records` | crossings: `kind branch velocity freq_hz k density g_slope`; kind = `flutter`, `divergence`, `unstable-at-start`, `hump-recovery`, `weak-crossing` (small-growth sensitivity label; an upward crossing is critical only when there is no other instability point) |
| `weak_crossing_g` | bound used for `weak-crossing` (0 = disabled) |
| `table branch.N` | `V g freq_hz k` for branch N: velocity [m/s], damping g (positive = unstable; PK/p: 2 Re(p)/abs(Im(p))), frequency [Hz], reduced frequency |
| `warnings` (optional) | convergence, tracking, weak-crossing and method-limit diagnostics |
| `converged`, `iterations` (optional branch columns) | PK convergence flag and iteration count; frozen neutral roots use zero iterations |
| `table point_mode.N` (PK / p) | mode shape at row N of `points`: `mode name re im participation`. Complex modal amplitudes of the eigenvector at that speed and frequency (the largest = 1 + 0i). participation = abs(q_i)² / Σ abs(q)² |

g method (`flutter_g.txt`): the first branches are the structural modes. A family of other roots (aerodynamic lag /
aperiodic roots) that becomes unstable is appended as an extra branch named `aero root i`, so there can be more
branches than modes. A branch has `nan` in `g`, `freq_hz` and `k` at the speeds where it has no root inside the GAF
table's k range. An aperiodic root (real γ at k = 0) has `freq_hz 0`, `k 0` and the sign placeholder `g` = −1 (stable),
+1 (unstable) or 0 (neutral zero root), so a divergence crossing is located to one velocity step. The file has no
`converged` / `iterations` columns.

The folder `flutter_<method>/` holds the legacy Fortran-style text files (`Vg_save.dat`, `Vf_save.dat`, `pk_results_mode<i>.dat`).
With `animation true` (the default when `plots` is on), `figures/anim_flutter_mode_<method>.gif` shows the aero mesh
deformed by Re(q e^{iθ}) over one cycle at the first flutter point. Its side panel shows the participating modes, each
with its relative amplitude and phase.
In `results.txt`, `summary.flutter_<method>.*` is the critical (lowest) flutter / divergence / unstable-at-start
point; an upward weak crossing is the critical point only when there is no flutter / divergence / unstable-at-start point. Weak crossings are also listed in `table summary.flutter_<method>_weak_crossings records`
(`velocity freq_hz mode`).
For weak crossings, positive `g_slope` indicates instability onset and negative `g_slope` indicates recovery;
zero marks a branch already unstable at the sweep start. Small positive growth is not proof of numerical noise
or physical stability. Older files without `g_slope` do not preserve the crossing direction.
`summary.flutter_<method>_converged` records whether all PK roots converged. Failed samples have
`nan` damping/frequency/k and are excluded from crossing identification; a crossing is never interpolated
across a failed sample. No identified crossing with failed samples is inconclusive, not evidence of stability.
For lightly damped oscillations PK/p g is approximately **minus** twice the physical damping ratio;
it is not `+2*zeta`. The current K route does not include the configured viscous structural damping and
reports a warning when it is nonzero; use PK/p to evaluate that damping.

#### Flutter-parameter options (`sweep`, `mach_list`, `mode_damping`, `damping_table`, `modes_select` / `modes_omit`, `participation`, `variationN`, `sensitivity`, `design_speed`, `asym_massN`)

When any of these keys is set the route is `flaap/launcher/flutter_ext.py`; without them the files above are
unchanged. Additions:

| file / key | content |
|---|---|
| `flutter_<method>.txt`: `sweep` | `speed`, `altitude` (fixed Mach, ZAERO FIXMATM), `pairs` (speed-density / altitude pairs); `sweep mach` runs as `speed` per Mach |
| `flutter_<method>.txt`: `path` (non-speed sweeps) | per sweep point: `t` (increasing sweep parameter: altitude path `h_max − h + 1` [m], pairs path the 1-based pair index) and `tas`, `eas`, `q`, `density`, `altitude`, `mach_flight` (`V / a(h)`), `mach` (aerodynamic Mach) |
| `points` extra columns | the same columns at each crossing (`t` only on altitude / pairs sweeps); `pair` (modes of the two largest participation factors) |
| `table point_mode.N` extra columns | `amplitude` (abs(q_i), largest 1), `phase_deg` (relative to the largest), `factor` = Re(conj(q_i) (M q)_i) / (qᴴ M q) (sums to 1) |
| `curves_readoff_<method>.txt` | V_f, f_f, V_eas, mode at the assumed damping levels `damping_levels` (g_s): a **read-off** of the existing V-g curves (crossing of g = g_s), not a re-solution |
| `curves_machlist_<method>.txt` (+ `.png`) | per Mach of `mach_list`: V_f, f_f, q_f at the given density and the matched point (`matched_altitude`, `matched_V`, `matched_f`; `meta.rows` holds all columns). `matched_status` is `ok` when the matched point exists. Otherwise it gives the reason as text: `no instability`, `no Newton boundary at this Mach`, or why the search failed (for example `no matched altitude inside -1..20 km: V_f < M a at both ends ...`, or for a divergence boundary that the dynamic pressure is not reached inside `matched_alt_range`). The matched columns are then `nan` and `matched_mode` is 0 |
| `curves_variation_<method>.txt` (+ `.png`) | V_f / f_f / mode versus `variation1` values; with `variation2` one column per value of the second (`meta.values2`) |
| `sensitivity_<method>.txt` (kind `flutter_sensitivity`, + `figures/sensitivity_<method>.png`) | ranked rows: `name label value unit dV_dp dfreq_dp dV_pct_per_pct df_pct_per_pct statement` and the central-difference check (`*_fd`, `rel_err_V`; `max_rel_err_V`) |
| `asym_massN` (store on one side of a half model) | the mode list is `sym …` (symmetric) then `anti …` (antisymmetric) names. Summary: `asym_mass` (one entry per store: position, mass, node it hangs on, distance), `asym_mass_coupling` (largest mass term between the two symmetries, relative to the diagonal; 0 = the stores are the same on both sides), `asym_frequencies_hz` (natural frequencies with the store) |
| `figures/flutter_path_<method>.png` | damping and frequency along an altitude / pairs sweep |
| `summary.deck_flight_points` | with `aero_deck_flutter`: the FLUTTER card of the deck, what was read from it and which values the config replaces |
| `summary.deck_card`, `summary.deck_card_text` | with `aero_deck_ase` (route ase) / `aero_deck_gloads` (gust continuous): the ZAERO card the conditions came from (`ASE 1 of wing.inp`) and what was read from it; `deck_card_law_dropped` true when control-law rows of the config replace the card's control system |
| `summary.trim_card` | with `aero_deck_trim` (trim static): the TRIM card the trim case came from (`TRIM 1 of deck.bdf`); a card whose Mach number or q differs from the case's is a run warning (and CFG-TRIM-018 before the run) |
| `summary.flutter_<method>_boundary` | Newton boundary: `kind V_tas V_eas q f_hz k density altitude mach mach_flight converged iterations residual` |
| `summary.flutter_<method>_participation` | `modes factor amplitude phase_deg pair sum` at the boundary |
| `summary.flutter_<method>_margin` | with `design_speed`: `V_flutter`, `required` (EAS, × `margin_factor`, default 1.15), `margin`, `compliant` |
| `summary.flutter_<method>_matched_mach`, `_sensitivity` | `sweep mach`: matched Mach at the altitude; sensitivity: top statements and `max_rel_err_V` |
| `summary.modes_in_use`, `summary.sweep` | 1-based structural mode numbers after `modes_select` / `modes_omit`; the sweep type |
| `flutter_<method>.txt`: `density`, `density_range` (altitude / pairs sweeps) | the header `density` is `none` (the density varies along the path); `density_range` = [min, max] kg/m³; each `points` / `path` row carries its own density |

`sweep mach`: when the base `mach` is not in `mach_list`, the case runs at the first Mach of the list, so no GAF
table is built for the unused base Mach. Sensitivities and `variationN` need `sweep speed`; on altitude / pairs /
mach sweeps the preflight refuses them and says which speed-sweep run gives the same derivative. On a coarse
`sweep pairs` the Newton boundary is accepted when it lies on the segment between the two pairs that bracket the
crossing, even if the linear read-off is more than 5 % away.

#### Crossing table, branch names, k-extrapolation flag and Newton boundary (every pk / k / p / g run)

| file / key | content |
|---|---|
| `names` | branch names: the structural mode each branch starts from (wind-off participation, Hungarian assignment), branches sorted by wind-off frequency; g-method extra branches `aero root i` |
| `table crossings records` | every crossing sorted by speed: `velocity freq_hz k kind type direction branch name dg_dV point`; `type` = `hard`, `hump` (recovers later), `aperiodic` (real root through zero), `static` (det(K − q Re Q(0)) = 0, also when V_D lies below the first speed), `below-range` (unstable at the first speed), `recovery`, `rfa-artefact` (p method, see below); `direction` = `up` / `down` / `unstable`; `point` = 1-based row of `points` |
| `points`: `source` | `static` for a divergence point from det(K − q Re Q(0)) = 0 (needs a regular K; without k = 0 in the GAF table Re Q(0) is the table's low-k extrapolation, the GAFs of the PK method's real roots, and `divergence_note` says so); otherwise the sweep crossing. PK / g divergence crossings are interpolated in Re(p) between the speeds, not taken at the next grid speed |
| `summary.V_divergence` | the one divergence definition of the flutter route: the lowest positive root of det(K − q Re Q(0)) = 0 (the same value as the `static` points). The log line ends `(this is V_divergence)`; the aperiodic sweep crossings of each method follow as `cross-check (<method>)` lines with their difference in %. A sweep crossing can lie on a higher root (a PK branch tracks one of the two real roots) |
| `k_valid`, branch column `k_extrap` | the GAF table's k range; `k_extrap = 1` marks a root whose k lies outside it (extrapolated GAFs; crossings there are not reported) |
| `notices` | information that does not change the answer. k beyond the table: one notice naming each branch and the speed above which it is inside the table, plus any instability that exists on extrapolated GAFs only (stable where the branch enters the table). It becomes a **warning** only when (a) a branch is unstable on extrapolated GAFs and still unstable where it enters the table (a dropped crossing), (b) the critical branch has k > kmax within 10 % below the critical speed or at the last sample before it, (c) no instability is found and a branch is beyond kmax at the highest speed, or (d) a branch's last oscillatory root (finite g, frequency > 0) is still beyond kmax and the branch has only non-converged or aperiodic roots at the higher speeds, so any instability where it would enter the table is not seen. The rule is quoted in the message |
| log `Newton boundary (<method>)` | names the value results.txt reports (`flutter_<method>.velocity`, the sweep crossing) next to the Newton value (`flutter_<method>_boundary.V_tas`) and their difference in % |
| `summary.flutter_<method>.name` | the name of the critical branch |
| `summary.flutter_<method>_crossings` | the crossing table of the run |
| `summary.flutter_<method>_boundary` (pk / k / g, standard route) | Newton solution of the method's own flutter equation at the critical crossing, or the exact static divergence: `kind V_tas f_hz k density q converged iterations residual source`. It only adds this key; `flutter_<method>` stays the sweep crossing. Accepted within 5 % in V and 10 % in f. If Newton does not converge at a pk / g flutter point (a frequency coalescence, where the root is not smooth in V), the method's own sweep is refined inside the bracketing interval instead: `converged false`, `iterations 0`, `residual none`, `source` says so (e.g. configs/flutter/ex9). Otherwise the log says it was not accepted. The sweep-path routes (altitude / mach / pairs) write the same key and log line with the path columns (`V_eas altitude mach mach_flight`) |
| p method: `rfa-artefact` | every p-method crossing (flutter, weak-crossing, hump-recovery) is checked against the PK equation with the tabulated GAFs (Newton from the crossing, accepted within 5 % in V and 10 % in f; else a PK sweep over ±10 %). An unconfirmed crossing exists only in the rational approximation: `kind` and `type` = `rfa-artefact`, never critical, a warning lists remedies; the log has one `p crossing ... confirmed` / `NOT confirmed` line per crossing. With artefacts a PK sweep on the same speeds is compared: `summary.flutter_p_pk_check` `{kind velocity freq_hz mode}` (and a warning) when PK is critical more than 5 % below the p critical point or with another kind below it |
| p method: `summary.rfa_k`, `rfa_fit_error_k` | relative fit error ‖Q_rfa(k) − Q(k)‖_F / ‖Q(k)‖_F at each table k; a warning names the k above 0.10 |
| p method: `summary.rfa_lags`, `rfa_fit_error_default_lags` | with `rfa_lag_opt true` (default false): the optimised lag roots (Nelder–Mead on log β, β in [1e-3, 5] kmax, neighbours ≥ 1.2 apart) and the fit error the default lags 1.7 kmax (l/(nlag+1))² would give |
| `warnings` | additionally: g sign changes across non-converged PK roots, crossings dropped or a critical branch on extrapolated GAFs (rule under `notices`), and an implausible-scale hint (all tracked modes < 0.2 Hz or the lowest > 2000 Hz, first instability < 3 m/s or > 3000 m/s) naming the usual unit slips (tonne / kg, rad/s / Hz, mm / m); a hint only, nothing is changed |

## Time domain and curves

### `timehist_<name>.txt` (kind `timehist`)

The key-value lines are `meta.*`, `units.*` and `series`. `meta` holds case data such as the gust length H, the velocity or the control channel.
Then `table timehist` has the columns `t <series 1> <series 2> …`.
This file comes from the gust route (critical 1-cos response), the maneuver route, the freeplay route (LCO time history), the ASE route (closed loop) and the transient route.
Series names never contain commas (the `series` line is comma separated).

For the discrete gust (`timehist_gust.txt`, the critical gradient H) the series are, in order:

| series | content |
|---|---|
| `wg [m/s]` | gust velocity at the gust reference point (the most upstream aero corner, `meta.x_gust0`) |
| `w [m]:box <i> <surface> y=<y> m` | physical normal displacement of the aero box with the largest peak displacement |
| `a [g]:box <i> <surface> y=<y> m` | normal acceleration of the same box, in g |
| `eta:<mode>`, `etadd:<mode>` | modal coordinates and accelerations (when requested as outputs) |
| `<station>.Fx … <station>.Mz` | station loads (e.g. `root.Fz`, `root.Mx`, `root.My`) |

Continuous turbulence writes `timehist_turbulence.txt` with the same series, for one random von Kármán realisation (σ = U_σ, `turbulence_duration` s, `turbulence_seed`), and the bending of the root span cut. The aircraft is already in the turbulence at t = 0: the gust grows from zero over a run-in of `meta.run_in_s` seconds before the record, and the drift of a free aircraft counts from t = 0. The record is decimated to at most 2000 samples. `meta` gives `V`, `U_sigma`, `L`, `seed`, `wg_rms_sample`, `band_hi_rad_s` (the upper end of the simulated PSD band, the same value as `summary.turbulence_band_rad_s[1]`), `variance_represented` (the PSD integral over the band, in (m/s)²; its ratio to U_σ² is `summary.turbulence_variance_fraction`) and a `note`. This record only illustrates the response: A_bar, N0 and the design increments are computed analytically from the PSD.

`meta` holds `H`, `Uds`, `V`, `x_gust0` and `critical_output` (the output whose peak chose H). The gust front is at x = `x_gust0` + V t, the gust ends at
x = `x_gust0` + V t − 2H. The 1-cos gust has a discontinuous second derivative at its start and end, so the
acceleration (which follows wg'' when the response is quasi-static, long H) rises quickly there; this is
physical in the linear model, not a numerical step.

For the freeplay and ASE GLA plants built on the Goland wing with a flap (`structure goland_flap`), the series are
`eta:<mode>` for each structural mode plus `eta:flap`. Together with `modes.txt` and `aero_mesh.txt`, which these
routes now also write, Studio uses them to play the 3-D deformation. The typical-section plant keeps `hinge [deg]`,
`h` and `alpha`.

The transient route (`timehist_transient.txt`, modes `force` and `eject`) writes increments from the trimmed
steady state, in this order:

| series | content |
|---|---|
| `F:<load>` | applied force / moment history of each `loadN` (name from `name=`, else the key) [N, N m]; a released store weight is `F:<store>.weight` |
| `acc:n<id>.<dof>` | acceleration of a response node (`uz` [m/s^2], `ry` [rad/s^2], …): the loaded and store nodes, then `response_nodes`, dofs from `response_dofs` (loaded nodes also get the loaded dofs) |
| `disp:n<id>.<dof>` | displacement of the same nodes [m, rad] |
| `dnz` | load-factor increment [g] (free-flying models with a plunge rigid-body mode: plunge acceleration of the current c.g. / g) |
| `<station>.<Fz/Mx/My/…>.fsm`, `.mdm` | monitor-station loads (`stationN`) by summation of forces (aero + inertia + store inertia + applied loads outboard of the cut) and by mode displacement (T K Φ η); `.aero` when only the aerodynamic part is available, and next to `.fsm` for a model whose mass comes from a deck or a mass matrix (the air load alone, for comparison). FSM has no damping force, so FSM ≠ MDM even with a complete basis when the modal damping is not zero |
| `vel:n<id>.<dof>` | velocity of the response nodes |
| `eta:<mode>` | modal coordinates |

`meta` holds `mode`, `in_vacuo`, `V`, `q`, `dt`, `release_times` and `loads` (= "incremental from the trimmed
steady state"); `units.*` gives the unit of every physical series.

#### Nonlinear elements in a time response (`nonlinearN` in gust discrete, transient force / eject, ase gla / response / force / matched_filter)

The run is integrated with the elements and once more with the linear model (every element at its outer stiffness).

| where | content |
|---|---|
| series `element:<name>`, `element_load:<name>` | total deflection [deg or m] and restoring load [N m or N] of the element; the same names with `:linear` are the linear model |
| series `<output>:linear` (gust, transient), `<output>:nonlinear` (ase matched_filter) | the other of the two runs for the same output |
| `summary.elements`, `summary.nonlinearity` | the elements of the run: name, type, place, stiffnesses, gap |
| `table summary.element_response` | per element `max min` (deflection), `load_max load_min`, the same with `_linear`, `steady_load`, `steady_deflection`; `after_load` = `decays`, `grows`, `steady oscillation`, `irregular`, `still shrinking` or `still growing`: the motion after the last load has ended, with `after_load_amplitude`, `after_load_frequency` [Hz] and, for an amplitude that still changes, `after_load_amplitude_limit` (the value it tends to); gust runs add `envelope_*` over all gradients and `envelope_critical_H` |
| `summary.element_events` | how often an element changed to another straight-line piece; 0 = the loads are those of the linear model |
| `summary.element_note`, `element_gust_note`, `element_flutter_note` | stability of small motions inside the gaps; the peaks hold for the gust velocities of the run only; flutter speeds are those of the linear model |
| `summary.peak_linear.<output>` | peak of the linear model beside `peak` |
| `summary.gla.rows` | column `<output>:closed_linear` |
| `summary.force.outputs.<output>.closed_linear` | peak of the linear closed loop |
| `matched_filter.<load>.peak_nonlinear` | the load with the elements in the worst gust of the linear loop (another gust can give more); with actuator limits as well, `peak_limited` has both |
| `figures/element_loads.png` | load against deflection |

### `spanload_<name>.txt` (kind `spanload`)

This file holds the spanwise internal-load distribution on the main wing.
- It is written by the gust (`spanload_gust`, envelope over all gradients H), maneuver (`spanload_maneuver`), trim (`spanload_trim`, one row) and ASE GLA routes. The GLA route writes `spanload_gla` (closed loop) and `spanload_gla_open`.
- Continuous turbulence writes `spanload_turbulence`. Its envelope is ± Ā U_σ, the CS-25.341(b) design load increment per station. Its frames are a window of one random von Kármán realisation around the largest root bending moment; `meta.window` gives the start and end time. Peaks of the realisation can exceed Ā U_σ, because Ā U_σ is the statistical design value, not a peak.
- The `span_stations` key sets the number of cuts; 0 switches it off.

| item | content |
|---|---|
| `method` | `fsm` (aero + inertia force summation; needs the FE matrices or a deck / mass matrix that gives the mass of the nodes) or `aero` (aerodynamic part only) |
| `components`, `units.*` | `Fz, Mx, My` (shear [N], bending [N m], torque [N m]) |
| `meta.*` | case data (H, Uds, which cases the envelope covers) |
| `table stations` | `station name y x_ref z_ref`. Each cut has normal +y. The free body is everything outboard of y; moments are taken about (x_ref, y, z_ref), with x_ref at the local quarter chord |
| `table envelope` | `station y Fz_max Fz_min Mx_max Mx_min My_max My_min` |
| `table frames` | `t Fz:1 … Fz:n Mx:1 … My:n`. The time-resolved distribution, with at most 2000 rows |

`figures/spanload_<name>.png` plots the envelope together with the distribution at the root-load peak.

### Animations and deformed shapes (`figures/*.gif`, `*.png`)

These files are written when `plots` and `animation` are on (both default to true) and Pillow is installed. The GIFs run at 12 fps.

| file | route | content |
|---|---|---|
| `anim_gust.gif` | gust discrete | deformed aero mesh (colour = w) over the critical response, gust velocity, spanwise Mx at the same instant |
| `anim_turbulence.gif` | gust continuous | one random von Kármán realisation (σ = U_σ), window at the largest root Mx: deformed mesh, root Mx, spanwise Mx with the ± Ā U_σ band |
| `anim_maneuver.gif` | maneuver | elastic deformation and control deflection, n_z, spanwise Mx |
| `anim_flutter_mode_<method>.gif` | flutter (PK / p, also with TSD, Mach-box, ZONA6 aerodynamics), tsd flutter, uvlm flutter | flutter mode over one cycle, participating modes with amplitude and phase |
| `anim_flutter_mode_open.gif`, `anim_flutter_mode_closed.gif` | ase flutter_suppression (typical section) | open- and closed-loop critical eigenvector at V_f_open / V_f_closed (2-D airfoil: plunge, pitch, flap). A divergence root is shown as its static shape, oscillating for display. The amplitude is scaled for display (largest rotation 10°) |
| `anim_lco.gif` | freeplay | last LCO cycles: 3-D Goland-flap mesh with the flap motion, or a 2-D typical section (airfoil, flap, plunge) |
| `anim_gla.gif` | ase gla | closed-loop deformation including the flap, root Mx, spanwise Mx |
| `trim_deformed.png` | trim static | trimmed elastic shape coloured by ΔCp, spanwise Mx |
| `divergence_mode.png` | trim divergence; flutter (when a divergence speed is found) | static divergence mode shape |
| `control_deformed.png` | trim control | static deformation of the restrained wing under `amplitude_deg` of `control` at `velocity`, coloured by ΔCp |
| `aero_load_cp.png` | aero steady | planform ΔCp of the load case (`alpha` + `deflections` + camber), with CL, CDi, Cm in the title |
| `anim_whirl.gif` | whirl (`animation true`) | shaft-tip orbit of the critical whirl mode over one cycle |
| `spanload_gla_compare.png` | ase gla | spanwise max abs(Fz), abs(Mx), abs(My), open loop vs closed loop |

Rigid-body coordinates are left out of the display, so the animation shows elastic deformation and control deflection, not the flight path.
Displacements are magnified; the factor is written in each frame title.

### `freqresp.txt` (kind `freqresp`): frequency response (transient / frequency)

`outputs` lists the series names; `meta` holds `velocity`, `density`, `dynamic_pressure`, `mach`, `structural_damping_g`,
`gaf_interp`, `in_vacuo`, `tabulated_k`, `excitation` (one line per `loadN` row: kind, amplitude with its unit, phase,
delay), `phase` (the convention) and `amplitude`; `units.*` the unit of each series. `table freqresp` has the columns
`f_hz`, then for every series `<series>.abs` (amplitude of the complex steady-state amplitude) and `<series>.phase_deg`
(0 .. 360, time dependence `exp(i w t)`, so a lag is a larger angle than the lead). The series are `eta:<mode>`, `disp:n<id>.<dof>`
and `acc:n<id>.<dof>` of the response nodes and of the nodes where a force acts, `<station>.<Fz/Mx/My/...>.fsm` / `.mdm` of the stations, `reaction<id>.<fz/my/...>`
(`reaction_dofs`, SPC force of the deck's node: `K u (1 + i g) + M u''`, N and N m, viscous dampers not included), and
`force:n<id>.<dof>` (the force the prescribed motion `loadN node= motion=` exerts on the structure). The amplitude is per the
excitation as given: control rows in degrees, prescribed motions in m or rad, forces in N or N m. A frequency line without a
solution (singular system) is NaN; `summary.singular_frequencies_hz` lists it. `summary` also has `frequencies` (first, last,
count), `natural_frequencies_hz`, `excitation`, `reduced_frequency_range`, `tabulated_k`, `peak` (per series, the maximum amplitude) and `peak_frequency_hz` (its frequency), `outputs`, `k_clamped_from_hz` (lines above the last tabulated reduced frequency: Q held at its last value) and
`zero_hz_note` (a 0 Hz line of a model with rigid-body modes: not a static solution). The same amplitudes and phases of the first
12 physical series (the modal coordinates when there is none, e.g. a control rotation alone) are in `curves_freqresp_amplitude.txt` / `curves_freqresp_phase.txt` (kind `curves`) and
`figures/freqresp.png`. Examples: `configs/transient/ex5` (tip force), `ex6` (flap rotation); validation 33 (HA146D).

### `curves_<name>.txt` (kind `curves`)

The key-value lines are `xlabel`, `ylabel`, `logy`, `meta.*` and `curves`. Then `table curves` has the columns `x <curve 1> …`.
These files hold, for example, the gust envelope vs. H, turbulence PSDs, the describing-function LCO amplitude vs.
velocity, and ASE loop-gain and margin curves.

### `study.txt` (kind `study`): parameter study

A config with `study_key` runs the case once per value (or per combination of values with `study_key2`). Each run is a
full output folder of its own, `cases/<setting>_<value>/`, or `cases/<setting>_<value>__<setting2>_<value2>/`, with
its `results.txt`, figures and a `config_resolved.txt` that re-runs this run alone. The study folder holds:
- **Header keys:** `model`, `mode`, `n_runs`, `n_done` (runs finished so far; the file is rewritten after every run)
  and `n_ok`.
- **`table settings records`:** one row per setting that changes: `key`, `label` (plain name), `unit`, `n_values`, `numeric`.
- **`table outputs records`:** the results that can be compared: `path` (place in the `summary` of a run), `label`,
  `unit`, `main` (a compared result; `study_outputs` chooses them) and `varies` (the value is not the same in all runs).
- **`table runs records`:** one row per run: `run`, one column per setting, `status`, one column per main result,
  `note`, `n_warnings` and `folder`. A result that a run does not have is `nan`.
- **`values.<path>`:** the other results, one value per run in the order of the table.

`results.txt` of the study has `summary.study` (`n_runs`, `n_ok`, `settings`) and `summary.study_range` (smallest and
largest value of each main result). `figures/` has one figure per main result.

## Route summaries (`results.txt` → `summary`)

**Root loads and station loads.** `root_loads` is the span cut of the main wing at the root (`root_loads_ref` = its moment reference point, the quarter chord of the cut; `root_loads_surfaces` = the surfaces it sums; for a T-tail it is the tailplane cut). Station loads (`peak.<station>.<component>`, `peak_loads`) use the station's own point, normal and surfaces (`station_ref`). Both hold the inertia when the model gives the mass of the nodes (built-in FE, Nastran or ccx deck, imported mass matrix); without it both are the air load alone, and the log says so. The two therefore differ, most visibly in My (different moment axis). `root_loads_note` and `station_loads_note` state for the run at hand what each holds: reference point, surfaces, incremental or total, with or without inertia. A station whose cut normal is mostly z (a vertical fin) reports `Fy, Fz, Mx, My, Mz`: a fin carries its load in Fy, Mx and Mz, not in Fz.

**Thickness of supersonic bodies (`body_thickness shock_expansion`; every route with `zona7` bodies).** `body_thickness` names the method. `body_lift_slope_bodies` lists the bodies it was used for; `body_lift_slope_linear` and `body_lift_slope` give, in the same order, dC_N/dα of each body alone per radian on its largest section, by linear theory and with the thickness. A body whose section is not round keeps the linear lift; a notice names it and it is missing from the lists.

**Given stability derivatives (`aero_derivativeN`; trim, maneuver, gust, transient, ase, flutter).** `derivatives_computed` and `derivatives_given` `{<coef>_<variable>}` list the replaced rigid derivatives of the complete aircraft before and after the correction, per rad (rates per p b/2V, q c_ref/2V, r b/2V; `CL0`, `Cm0`: the load at zero incidence). The coefficients are on the reference values of the measurement (`aero_derivative_area`, `_chord`, `_span`, `_point`). The `drag=` field of a row enters only the force equation along the flight path of a trim (`surge` in `rigid_body_axes`). Derivatives that are not given keep their computed value; the elastic modes keep their computed loads.

**Control commands and flight states (`commandN`; maneuver command, transient force / eject, ase force).**
- `commands.<n>` `{control, shape, unit, amplitude, t0, duration}` (transient, ase force) repeats the rows. `unit` is `deg` for a control surface, `N` or `N m` for a force effector. `peak_controls_deg.<control>` is the largest deflection behind the actuator, with its sign (`peak_control_deg` of the maneuver route is the largest absolute value of all controls).
- A model with rigid lateral modes writes `peak_bank_deg`, `peak_roll_rate_deg_s`, `peak_yaw_deg`, `peak_yaw_rate_deg_s`, `peak_beta_deg`, `peak_ny` and the same names without `peak_` under `final`. A model with rigid pitch writes `peak_alpha_deg` and `peak_q_deg_s` in the transient route too. Peaks are the values of largest size, with their sign.
- Signs: bank and roll rate positive right wing up, yaw and yaw rate positive nose left, sideslip `beta` positive wind from the right, `n_y` positive to the right. The states are changes from the steady flight before the command.
- The histories `phi`, `p`, `psi`, `r`, `beta`, `n_y` (and `alpha`, `q`) stand in `timehist_maneuver.txt` and `timehist_transient.txt`, each control under its own name. The ase force runs add `:open loop`, `:closed loop` or `:closed loop, limited` to the name.
- The weight component along the span of a banked aircraft (`m g phi`) acts in these runs; it is linear, and a bank angle above 0.6 rad gives a warning.

**Decay check (time-domain gust, maneuver, transient and ASE results).** `max_real_root` [1/s] is the largest real part of the roots of the state matrix that are not exactly zero (negative: every mode decays; the neutral rigid-body / integrator roots are excluded and counted in `max_real_root_note`), `max_real_root_mode` names it. `response_growth` judges it against the length of the record: `none` when every non-zero root decays, `slow` when a growing root grows the response by less than 10 % over the record (`response_growth_factor` = exp(`max_real_root` x record length) < 1.10; `response_decayed` stays true and `response_growth_note` gives the root, its doubling time and the growth), `growing` otherwise. Only `growing` sets `response_decayed false`: the response still grows at the end of the window, the peaks are not design values, and `summary.warnings` says so. The ASE gust-load-alleviation result carries the open-loop pair as `response_decayed_open` / `response_growth_open`.

| route | summary keys |
|---|---|
| modal | `frequencies_hz`, `nmodes`, `n_boxes` |
| modal correlation / update | `gvt_test_modes`, `gvt_pairs`, `gvt_max_error_percent`, `gvt_rms_error_percent`, `gvt_min_mac`; update also `gvt_start_rms_error_percent`, `gvt_start_max_error_percent`, `gvt_models_solved`, `gvt_updated_settings` |
| every route with a modal model | `n_modes_total`, `n_rigid_modes` and, when rigid-body modes are present, `modes_note`; `n_modes_requested` / `n_modes_returned` of an FE solve count the elastic modes only (`nmodes 4` with six rigid-body modes gives 10 modes and 10 flutter branches). Default mode labels are `mode N` for every structure source |
| aero steady (VLM) | `aero_method` (`vlm`), `mach`, `s_ref`, `c_ref`, `x_ref`, `span`, `aspect_ratio` (of the reference wing = the largest lifting surface, with its mirror image when the left half is a separate surface; a tail adds lift and moment, not area), `symmetry`, `airfoil`, `n_boxes`, `controls`, `derivatives` `{CL_alpha_per_deg, CL_alpha_per_rad, Cm_alpha_per_deg, x_ac, CL0_camber, Cm0_camber, alpha_zero_lift_deg, CL_<c>_per_deg, Cm_<c>_per_deg, Cl_<c>_per_deg}` (no α derivatives with `symmetry antisymmetric`; camber terms only with a cambered `airfoil`), `load_case` `{alpha_deg, deflections_deg, airfoil, CL, CDi (Trefftz-plane induced drag), cd0, CD = cd0 + CDi, Cm, span_efficiency, L_over_D, Cl_roll, note, drag_note; with velocity: velocity, density, q, s_force, lift_N, induced_drag_N, drag_N, pitch_moment_Nm, roll_moment_Nm, force_note}`, with `alphas`: `sweep` `{alphas, CL_min, CL_max, CD_min}` |
| aero heating | `heating` `{file, flow, wall, q_max, q_max_part, q_max_at, Tw_max, heat_rate, q_stagnation, q_stagnation_part, Tw_stagnation, total_temperature, velocity, dynamic_pressure, reynolds_per_m, notes}`; the `_stagnation` values are those of the hottest rounded leading edge or nose |
| flutter gaf / tsd gaf | `nk`, `mach`, `bref`, `Q0_diag` (unsteady aerodynamic table only, no flutter) |
| flutter | `density`, `flutter_<method>`, `V_divergence` (static divergence from Re Q(k=0); null when there is none), `rfa_fit_error` (p method), `hinge_dof.<control>.{I_h, S_h, K_h, f_hz, zeta}` (with `hinge_dof true`: hinge inertia, static moment, stiffness, frequency, damping) |
| flutter uq (Monte-Carlo flutter scatter) | `density`, `uq_n_samples`, `uq_seed`, `uq_stiffness_cov`, `uq_frequency_cov`, `uq_distribution`, `uq_n_flutter` (samples with a flutter point below the highest analysed speed), `uq_n_stable` (samples without one), `flutter_speed_nominal` / `flutter_freq_nominal` (the unperturbed structure, equal to the `pk` result of the same config), `flutter_speed_{mean, std, min, max, p05, p50, p95}` [m/s, TAS at `density`] and `flutter_freq_{mean, std}` [Hz] (statistics of the `uq_n_flutter` samples only; `uq_n_stable > 0` biases them towards low speeds), `uq_n_divergence` and `divergence_speed_eas_{mean, std}` (static divergence, EAS), `uq_runtime_s`, `uq_note`. Only the modal stiffness / frequency scatter is modelled (lognormal factors of mean 1): mode shapes, damping and aerodynamics are nominal |
| gust discrete | `critical_H`, `critical_output`, `peak` per output (with the root cut that decides the critical gradient, e.g. `span01.Mx`), of a free aircraft `dnz_max` / `dnz_min` (`dny_max` / `dny_min` with a free side motion): load factor increment of the centre of gravity [g], output `dnz` / `dny`, `rfa_fit_error`, `root_loads` `{Fz_max, Fz_min, Mx_max, …, y}` (root cut of the span-load envelope), `root_loads_note`, `station_loads_note`, `root_loads_ref`, `station_ref`, `root_loads_surfaces` (see "Root loads and station loads" below), `response_decayed` with `max_real_root*` (see "Decay check" below), `spanload_envelope`; `gust_direction` (`vertical`, or the unit vector `gx, gy, gz` with `gust_direction lateral` or three components), `gust_shape` (`1-cos`, `sharp`, `ramp`, `sine`, `table`), `F_g`, `F_g_source`, `gust_refine` `{rounds, added, sweep_peak, sweep_H}` (extra gradients inserted around the worst H of the key output; `sweep_peak` and `sweep_H` are the values before the refinement; with `gust_refine 0` or a single gradient the key is absent), `post_gust_time` (record length after the gust has passed the reference point, s) |
| gust continuous | `A_bar`, `N0` per output, `U_sigma`, `U_sigma_ref`, `U_sigma_source`, `design_increment` (Ā U_σ per output), `root_loads` (± Ā U_σ at the root span cut y = 0, which is not a `station` key), `A_bar_note`, `design_increment_note`, `root_loads_note` (the same definitions in plain words with units: Ā is the output RMS per 1 m/s of gust RMS), `spanload_envelope`, `rfa_fit_error`; `gust_direction`, `gust_psd` (`vonkarman` or `dryden`), `F_g`, `F_g_source`, `turbulence_band_rad_s` `[0, ω_hi]` and `turbulence_variance_fraction` (share of σ² that the PSD integral over that band holds: the random realisation of `timehist_turbulence.txt` does not simulate the variance above the band; A_bar and the design increments do not depend on it) |
| gust `F_g` keys | `F_g` is the flight profile alleviation factor at the analysis altitude (14 CFR 25.341(a)(6), (b)(3)); `F_g_source` says where it came from: `fg = <value>` (applied as given at that altitude when there is no `zmo`), the `gust_weights` formula with `zmo` (then `F_g_sea_level` is also written and F_g rises linearly to 1.0 at Z_mo), or `not used (gust_velocity gives U_ds)` / `not used (turbulence_intensity gives U_sigma)` when the amplitude is given directly. `U_sigma_ref` is the reference turbulence intensity at the altitude (only without `turbulence_intensity`; U_σ = U_σ_ref F_g) |
| trim static | `alpha_deg`, `<control>_deg` (the solved control), `trim_control`, `controls_deg` (every control: the solved one and those held by `deflections`), `control_positive` (which way a positive deflection moves the trailing edge, read from the model: a deck control follows its hinge axis), `loads`, `trim_state` (all trim unknowns incl. elastic modal coordinates), `root_loads` `{Fz, Mx, My}` (first automatic span cut at the wing root: main-wing boxes and wing nodes only, equal to station `span01` of `spanload_trim.txt`), `root_loads_note` and `loads_note` (what each load holds: `loads` are the monitor stations of the `station` keys with every lifting surface outboard of the cut, so a root station differs from `root_loads` by the aerodynamic load of the tail) |
| trim static (general solver: `trim_fixed`, `ny`, rates / accelerations, `control_limits`, `trim_weights`, or a jig shape) | additionally `velocity`, `density`, `q`, `nz`, `ny`, `equations` (e.g. `Fz, My`), `trim_free`, `trim_kind` (`determined`, or `minimum` for redundant free variables), `trim_solution` (one-line description), `residual`, `beta_deg`, `<rate>_deg_s` with the non-dimensional `pb_2V` / `qc_2V` / `rb_2V`, for a trim with the force equation along the flight path (`surge` in `rigid_body_axes`) `nx` (load factor along the flight path, forward positive), `CD_trim` (drag coefficient in that equation), `drag_N`, `drag_area` [m²], `drag_basis` (`half model` or `whole aircraft`: what `drag_N` and `drag_area` refer to) and `lift_to_drag`, for a `minimum` trim `trim_objective` (`deflection`, `induced_drag`, `pressure_drag`), `objective` (its value with the `trim_load_weights` terms) and `active_limits` `{control: lower / upper}`, `constraint_values` `{label: value}` (`trim_constraints`), `element_loads` `{elementN.result: value}` (element results named in `trim_load_weights` / `trim_constraints`, SI), `CDi_trim` (induced drag of the trimmed pressures in the far wake; M < 1, no bodies), `CD_pressure_trim` (only `trim_objective pressure_drag`: pressures times surface slopes, no leading-edge suction; reference area as `CL_trim`), `jig_shape` (true when the twist / incidence / camber w0 entered) |
| trim derivatives | `velocity`, `density`, `q`, `mach`, `s_ref`, `c_ref`, `span`, `x_ref`, `x_cg` (free aircraft), `variables`, `coefficients`, `derivatives_rigid` / `derivatives_restrained` / `derivatives_unrestrained` `{<coef>_<variable>}` (per rad; rates per p b/2V, q c_ref/2V, r b/2V), `neutral_point_<form>` [m], `static_margin_<form>` [c_ref, about x_cg or x_ref], `q_divergence_restrained` / `q_divergence_unrestrained` (null when none), `intercepts_<form>` `{CL0, Cm0, …}` (jig shape only) |
| trim divergence | `q_divergence`, `V_divergence`, `divergence_mode` (modal coordinates of the divergence eigenvector) |
| trim control | `control`, `effectiveness_output` (`lift`, `roll` or `pitch`), `density`, `q_reversal`, `V_reversal`, `q_divergence`, `V_divergence`, `response` `{velocity, q, deflection_deg, effectiveness, lift_N, lift_rigid_N, <output>_flexible, <output>_rigid}`, `response_state` (modal coordinates of the static response) |
| trim loads | `velocity`, `density`, `q`, `nz`, `flexible`, `lift_target` (n_z g lift_mass; null with a fixed `alpha`), `alpha_deg`, `lift`, `lift_rigid` (rigid wing at the same α), `q_divergence`, `controls_deg`, `load_state` (modal coordinates and α [rad]), `nodal_force_sum`, `nodal_force_rel_error`, `nodal_moment_rel_error`, `cload_file`, `cload_format` |
| whirl forward / upward | `flutter_whirl` `{kind, velocity, freq_hz, mode}`, `whirl_direction` (`forward` / `backward`), `rotor` (tip speed, solidity, advance ratio, thrust, collective, induced velocity, shaft power, static tilt, uncoupled frequencies, `torque` [N m], `through_flow` = V_n + v_i [m/s], `momentum_residual` [N], `inflow_status` `ok` / `clamped` (thrust below the momentum-theory limit −ρA V_n²/2, v_i held at −V_n/2) / `not_converged` / `none`), `whirl_derivatives` `{velocity, names, K_aero, C_aero, Q0}`, `defaults`; with `in_vacuo true` there is no `rotor` / `whirl_derivatives` (no air, no trim); with `rpm_range` (rotor speed sweep) no `flutter_whirl` / `rotor` but `whirl_rpm` `{velocity (the speed of the sweep, default 0), rpm_range, in_vacuo, names (the tracked branches), rotor_sense (+1 / -1), kind (`flutter` = first Re(λ) = 0 crossing, `unstable-at-start`, `stable`), rpm (the critical \|rpm\|: with the coupled model refined by bisection of Re(λ) = 0 inside the grid interval, `rpm_grid` = the interpolated g = 0 crossing of the grid), freq_hz, mode (branch number), branch (name of the tracked branch), name (the mode at the onset, named by its DOF shares there), whirl_direction, max_decay_rate (largest Re(λ) over the range [1/s]), crossings (table kind, rpm, freq_hz, mode, name)}` |
| whirl airframe (`rotorN` on the elastic airframe) | `whirl_airframe` `{coupling, symmetry, nmodes, mount_dofs, names (the structural modes, then the mount DOFs `<rotor> pitch` / `<rotor> yaw`), mirror_sense, rotors}`; for each coupling run `flutter_whirl_<coupling>` `{kind, velocity, freq_hz, mode, name, coupling, whirl_direction, whirl_index, whirl_direction_rotors.<rotor>}` with its `_crossings` and `_converged`, and `whirl_derivatives_<coupling>.<rotor>` (`velocity`, `rpm`, `collective_deg`, `thrust`, `torque`, `induced_velocity`, `through_flow`, `momentum_residual`, `inflow_status` as in whirl forward / upward `rotor`, rotor-axis derivatives at the critical point). `<coupling>` = `coupled` (wing GAF + rotor aero, `whirl_coupling full`), `rotor` (`rotor_aero_only`), `wing` (`wing_aero_only`); `whirl_coupling compare` runs all three and adds `whirl_compare.{rotor, wing, coupled}` `{velocity, freq_hz, mode, name, kind}`. With the rotor-speed sweep: `whirl_rpm` `{velocity, coupling, rpm_range, kind, rpm, freq_hz, mode, name, whirl_direction}`; with the mount-stiffness map: `whirl_map` |
| transient force / eject | `in_vacuo`, `integrator`, `dt`, `t_end`, `steps`, `max_real_root` (largest real part of the state-space roots that are not exactly zero, over the phases; see "Decay check" below), `max_real_root_mode`, `max_real_root_note`, `response_decayed`, `velocity`, `density`, `dynamic_pressure` (not in vacuo), `loads` `{<name>: {node, shape, amplitude, t0, duration, pattern, impulse}}`, `stores` `{<name>: {node, mass, t_release, in_model, released_weight}}`, `store_release` `{basis_converged, tolerance, release_times, frequencies_hz {initial, after_1, …}, basis_change, fe_frequency_error, quasi_static_modes_hz {initial / after_i: modes above the range of the aerodynamic table whose unsteady aerodynamics is left out in that phase; only when the fit alone would make them grow}, quasi_static_note}`, `nz`, `static_completeness` (share of the static deflection energy the retained modes carry per load), `peak` / `peak_time` / `max` / `min` per output series, `final`, `static` (steady state under the loads that stay on; restrained stable models only), `warnings`, `assumptions`; with `loads_output true` also `loads_net.transient` (see the net loads section) |
| maneuver | with `maneuver_method direct`: `maneuver_method`, `gaf_interp`, `fourier_period_s`, `frequency_lines`, `frequency_max_hz`; always `short_period_wn`, `short_period_zeta`, `peak_control_deg`, `peak_nz`, `peak_alpha_deg`, `peak_q_deg_s`, `final` `{n_z, alpha_deg, q_deg_s}`, `peak_loads`, `root_loads` (with the notes and reference points of "Root loads and station loads" below), `response_decayed` with `max_real_root*`; with several controls or a lateral motion the keys of "Control commands and flight states" below; `mode checked` adds `min_nz`, `checked` (`checked.nz_peak` is the governing extreme of that direction, `nz_peak_kind` = `max` or `min` and `nz_peak_note` say which; `peak_nz` / `min_nz` are the maximum / minimum over the whole window) and, with `checked_direction both` (default), a `nose_down` block (see below); with `loads_output true` also `loads_net` (see the net loads section) |
| tsd steady | `converged`, `iterations`, `n_supersonic`, `cp_min`, `cp_star` |
| freeplay describing_function | `V_f_linear` (K = K_h), `V_f0` (K = 0), `V_fold` (lowest stable LCO speed), `time_marching` rows `{V, kind, A_tm_deg (peak), A1_tm_deg (1st harmonic), f_tm_hz, A_df_deg, f_df_hz}`; on the section plant with a flap also `flap_rel_rms_deg` (rms of the flap rotation β relative to the wing) and `flap_abs_rms_deg` (rms of α + β, relative to the free stream), both mean removed over the last 40 % of the record, explained in `flap_rms_note` |
| freeplay time | `lco` `{V, kind (decay/lco/growing), amplitude_deg, amplitude_h1_deg, mean_deg, freq_hz, growth, switches, status}`; `status diverged` (with `t_stop_s`, `status_note`) when the hinge rotation passed 10^6 half-gaps and the march was stopped there (kind `growing`); section plant with a flap: `flap_rel_rms_deg`, `flap_abs_rms_deg` as above. `freeplay_dof alpha` (pitch freeplay of the section) adds `freeplay_dof` to the summary; the amplitudes then refer to the pitch |
| freeplay bifurcation | `bifurcation` `{first_lco_up, first_lco_is_first_speed, first_lco_up_note, kinds_up, kinds_down, diverged_up, diverged_down}` (amplitudes in `curves_bifurcation.txt`). `first_lco_is_first_speed true` means the LCO already exists at the first swept speed, so the onset lies below the sweep; `diverged_up` / `diverged_down` list the speeds whose response still grew at the end of the run (not limit cycles), flagged 1 in the marker columns `diverged:sweep up` / `diverged:sweep down` of the curves file |
| freeplay on a general FE structure (`nonlinearN` elements) | `kmax` (largest tabulated reduced frequency), `k_flutter_<label>` and `k_lco_<element>` (k = ωb/V of each flutter or LCO point; labels such as `nominal`, `gap`, `outer`). When a point has k above `kmax` (by more than 0.1 %) it rests on extrapolated GAFs: the list `k_extrapolated` `{point, V, k, kmax}` and a warning are written. The key is absent when every point is inside the table |
| ase flutter_suppression | `flutter_open`, `flutter_closed`, `V_f_open`, `V_f_closed`, `increase` (fraction; empty with `increase_note` when the open loop and the closed loop lose stability by unlike kinds, flutter against divergence), `V_f_criterion`, `V_f_open_kind`, `V_f_closed_kind` (`V_f_open` / `V_f_closed` are the lowest speeds at which a root of the open / closed-loop state matrix has Re ≥ 0; the kind is `flutter` or `divergence`. An onset that the branch tracking of `flutter_<loop>.txt` missed is written there as a point with `source state-space`; its branch is the tracked branch with the largest g and is approximate), `flutter_mode_open` / `flutter_mode_closed` `{V, freq_hz, kind (flutter / divergence), h/b, alpha, beta: {amp, phase_deg}}` (critical eigenvector, largest component = 1) |
| ase margins | `margins` `{V, P, N_ccw, nyquist_stable, closed_loop_stable, gm_lower_db, gm_upper_db, pm_deg, w_pm}`, `margins_vs_V` |
| ase gla | `gla` `{V, Uds, rows: [{H, Mx_open, Mx_closed, Mx_reduction, Fz_open, Fz_closed, flap_peak_deg, cut_Mx_open_max, cut_Mx_open_min, cut_Mx_closed_max, cut_Mx_closed_min}], root_Mx_envelope_reduction}` (`Mx_open` / `Mx_closed` belong to the station `root.Mx`; the `cut_Mx_*` columns are the loads of the span cut y = 0 that the `root_loads` envelope uses, so the envelope equals their extreme over H; `gla_note` says this in words), `response_decayed` / `max_real_root` (closed loop) and `response_decayed_open` / `max_real_root_open`, `root_loads_alias`, `V_f_open`, `V_f_closed`, `root_loads` (closed loop, the same as `root_loads_closed`), `root_loads_open` (the same cut without the controller; both hold max / min per component and `y`), `root_loads_note` |
| ase, general plant (builder structure + `controlN` / `actuatorN` / `sensorN` / `elementN`; all modes) | `sensors`, `actuators`, `actuator_orders`, `control_law` (text), `rfa` (`roger` / `minstate`), `aero_states` (+ `aero_states_roger_equivalent` with minstate), `rfa_fit_error*`, `rfa_gate` (`passed` / `off` when `rfa_max_error` is 0 / `failed` before the run is refused); `V_f_open`, `V_f_closed` (nan + `V_f_open_note` / `V_f_closed_note` = "none up to V_max m/s" when no crossing; a loop already unstable at the first speed of the sweep has that speed, `V_f_<loop>_at_start` true and the note "unstable already at the first speed ...", and its flutter table an `unstable-at-start` point there; `V_f_<loop>_slow_roots` when slow growing rigid-body roots, |λ| ≤ 0.1 V / L with L the turbulence scale length or 762 m, were left out of the criterion) |
| ase margins (general) | `margins` `{V, cuts: {<cut>: {P, N_ccw, nyquist_stable, closed_loop_stable, gm_upper_db, gm_lower_db, w_gm, pm_deg, w_pm}}}` (`none` = no crossing), `margins_vs_V.<cut>` rows `{velocity, gm_upper_db, gm_lower_db, w_gm, pm_deg, w_pm, P, N_ccw, nyquist_stable, closed_loop_stable}`, `required_gm_db`, `required_pm_deg`, `V_gm_lost`, `V_pm_lost`, `V_margin_lost` (first speed where the requirement is lost, bisected; nan + `_note` when held up to V_max), `margin_lost_per_cut.<cut>.{gm, pm}` |
| ase mimo_margins | `mimo_margins` `{signals, sigma_min_I_plus_L (α = min σ_min(I+L)), w_sigma_min, gm_lower_db, gm_upper_db, pm_deg (from α), sigma_min_I_plus_Linv (β = min σ_min(I+L⁻¹)), w_sigma_min_inv, gm_lower_inv_db, gm_upper_inv_db, pm_inv_deg (from β), P, N_ccw, nyquist_stable, closed_loop_stable, V, formula, source}` (Lehtomaki, Sandell, Athans 1981; simultaneous independent changes in all loops), `siso_margins.<cut>`. Both margin modes: `margins_method` (`rfa`, or `direct` = tabulated GAFs at every frequency; then `margins_f_max_hz` = frequency of the largest tabulated k at `velocity`) |
| ase gla (general) | `gla` `{V, Uds, outputs, rows}`; `rows` columns `H`, `<output>:open`, `<output>:closed`, `<output>:reduction` for every station load (`<station>.Fz/Mx/My.fsm`), sensor and control deflection (no reduction for a deflection) |
| ase turbulence | `turbulence` `{V, L, U_sigma, U_sigma_source, outputs: {<output>: {Abar_open, Abar_closed, design_open, design_closed, N0_closed_hz, reduction}}}` (Ā per m/s; design value = Ā U_σ); `slow_root_open` / `slow_root_closed` when a slow rigid-body root (phugoid, spiral) of a free aircraft is slightly unstable and was left out of the stability decision |
| ase response | `response` `{V, signal, input, closed_loop_stable, peak.<output>, final.<output>}` |
| ase force | `integrator`, `dt`, `t_end`, `steps`, `velocity`, `density`, `dynamic_pressure`, `response_decayed`, `max_real_root*` (closed loop), `max_real_root_open`; `force` `{V, outputs.<output>: {open, closed, reduction, t_open, t_closed}}` (largest absolute value and its time without and with the controller); `actuator_use.<control>` `{deflection_peak_deg, rate_peak_deg_s}`, of a force effector `{force_peak_N, rate_peak_N_s}` / `{moment_peak_Nm, rate_peak_Nm_s}` / `{load_peak, rate_peak}` (load on the modes); `effector_static_completeness.<effector>` (share of the static deflection under its force that the modes hold; every ase mode); `loads`, `stores`, `store_release`, `static_completeness` as in transient force / eject; `V_f_open`, `V_f_closed` only without stores |
| ase matched_filter | `matched_filter.<load>` as in gust matched_filter plus `peak_open`, `reduction`; `turbulence_level` `{V, L, U_sigma, U_sigma_source}`; `actuator_use.<load>` `{<control>_deflection_peak_deg, <control>_rate_peak_deg_s}` (the use in the worst gust of that load); `slow_root_open` / `slow_root_closed`; `V_f_open`, `V_f_closed` |
| ase statespace | `statespace` `{velocities, blocks, roundtrip_rel_error (txt read-back vs computed), states_closed, stability [{V, loop, states, max_real, max_real_freq_hz, unstable_roots, least_damping_ratio, least_damping_freq_hz, stable}]}` |
| ase synthesis | `ase_synthesis.txt` (kind `ase_synthesis`; header `method design_velocity density`, `weights.*`, `table gain records` with one row per command and plant state `command state K` (`u = -K x`; for lqg `K` is the LQR part and the estimator is inside the closed loop only), `table poles_open` / `table poles_closed` with `re im freq_hz damping` at the design speed; hinf adds `gamma` ...), `curves_synthesis_stability.txt` (groups `max Re(lambda) [1/s]:open loop` / `:closed loop` versus V), `figures/synthesis.png`, `figures/curves_synthesis_stability.png` |
| ase flutter_freq | `flutter_freq` `{V_f_open, f_open_hz, V_f_closed, f_closed_hz, V_f_open_statespace, V_f_closed_statespace}`, `flutter_freq_open` / `flutter_freq_closed` (+ `_crossings`) |
| ase synthesis | `synthesis_method`, `design_velocity`, `plant_states`, `synthesis_q`, `synthesis_r`, `gain_max_abs`, `open_max_re` / `closed_max_re` (largest real part of the open / closed-loop roots at the design speed, 1/s), `closed_stable_at_design`, `closed_min_damping` (oscillatory closed-loop roots), `V_f_open` / `V_f_closed` (first speed of `velocities` with a root of non-negative real part; `V_f_closed_note` when the closed loop is already unstable at the first speed or has none), `V_f_increase_pct`, `closed_unstable_speeds`, `closed_stable_over_sweep`, `closed_stable_band` (contiguous stable speed range of the sweep around the design speed); hinf: `gamma`, `gamma_opt` (when gamma is auto), `hinf_norm`, `hinf_norm_peak_rad_s`; lqg: `controller_states`, `lqg_estimator_gain_max`, `kalman_max_re` |
| uvlm (all) | `s_ref`, `c_ref`, `x_ref`, `n_panels` |
| uvlm steady | `CL_alpha_per_rad`, `CL_alpha_per_deg`, `span_efficiency`, `aspect_ratio`, `x_ac`, `CL_max_alpha`, `CDi_max_alpha` |
| uvlm impulsive / harmonic / gust | `velocity`, `density`, `dt`, `nsteps`, `CL_final`, `CD_final`, `Cm_final` |
| uvlm impulsive | `CL_steady_vlm`, `CDi_steady_vlm`, `CL_final_over_steady` |
| uvlm harmonic | `CL_mean`, `CL_1st_harmonic_amplitude`, `CD_mean_last_cycle`, `CT_mean_last_cycle` (= -CD, thrust), `Cm_1st_harmonic_amplitude`; with a prescribed motion also `harmonic_phase_reference` (`pitch` if a pitch amplitude is given, else `plunge`), `CL_1st_harmonic_phase_deg` and `Cm_1st_harmonic_phase_deg` (phase against that reference motion) and `CL_phase_vs_<motion>_deg`, `Cm_phase_vs_<motion>_deg` for every motion present (`pitch`, `plunge`). The phase is arg(Y / motion) of the last-cycle first harmonic Y with the motion written as sin(ωt + phase): positive means the coefficient leads the motion (`configs/uvlm/ex3`, plunge: `CL_phase_vs_plunge_deg` = -80.73 deg) |
| uvlm gust | `dCL_gust_peak`, `t_peak`, `dL_gust_peak`, `dMy_gust_peak`, `CL_at_peak` (increments over a gust-free run when `alpha` ≠ 0; all four are read at the one sample `t_peak`, the time of the largest \|ΔC_L\|), `dMy_gust_max` and `t_dMy_max` (the largest \|ΔM_y\| and its own time), `gust_increment_basis`, `gust_peak_note` |
| uvlm flutter | `density`, `flutter_pk` (PK on linearised-UVLM GAFs), `flutter_uvlm_state_space` `{velocity, freq_hz, mode}` |

All freeplay / ase summaries also carry `plant`, `rho` and `defaults` (plant-specific
defaults that were applied because the key was not in the config).

**Keys that say what a number is** (written next to the keys of the table above; a viewer shows them, it does not
compute with them):
- `summary.model.<fact>.{value, unit, source, reason}` is written once by every route. The facts are `total_mass`,
  `cg`, `inertia_pitch`, `inertia_roll`, `n_rigid_modes`, `n_elastic_modes`, `first_elastic_hz`, `bounding_box`,
  `units`, `length_scale` and `mass_scale` (`flaap.launcher.builder.model_facts`). `value none` always comes with a
  `reason` (a clamped model has no rigid-body mass properties).
- `s_ref_basis` = `half | full | deck` next to every `s_ref` (aero steady, trim, uvlm): the reference area of the
  half model, of the full aircraft, or the value the deck gives. Trim static adds `mass_kg`, `gravity_m_s2`,
  `weight_N` and `CL_trim`.
- Trim control: `control_roll_effectiveness` (table `control`, `roll_rigid_Nm_per_deg`, `roll_flexible_Nm_per_deg`,
  `roll_effectiveness`, `V_reversal`) at `control_roll_effectiveness_velocity`. A symmetric half model has no rolling
  moment, then only `control_roll_effectiveness_note` is written.
- Trim loads: `nodal_force_sum` is the sum over the lifting-surface boxes. `nodal_force_sum_with_bodies` adds the body
  forces and equals `lift`; `nodal_loads_note` gives the two parts.
- Divergence: `divergence_in_range` (true / false) and `divergence_note` say whether `V_divergence` lies inside the
  analysed speeds. Above the sweep the note gives the ratio to the highest analysed speed (Goland ex1: 1.15, the STL
  wing example: 761): no divergence occurs at the analysed speeds, and the number assumes that the aerodynamics of
  the analysis Mach number still hold at that speed. The number itself is kept as computed.
- tsd steady, thickness only: `alpha_deg 0`, `CL 0` and `CL_note` (zero by symmetry).
- Gust continuous: `N0_hz` (the same numbers as `N0`) and `N0_unit`. ASE turbulence: `N0_open_hz` next to
  `N0_closed_hz`, and `turbulence.N0_unit`. Both are sqrt(m2/m0)/(2π) of the output PSD.
- Gust continuous, further keys:
  - `turbulence_method` (the method used, `rfa` or `direct`; the key's default `auto` takes `direct` when `rfa_fit_error_gust_between_k`, the misfit of the rational gust column halfway between the tabulated k, is above 5 %). `gust_phase_step_rad`: largest turn of the gust phase over the aircraft length between two tabulated k (a warning above 1.5 rad: the k list is too coarse).
  - `turbulence_frequency_lines`, plus `turbulence_zero_line` when the rigid-body zero line is left out.
  - `turbulence_band_rad_s` and `turbulence_variance_fraction`, for the realisation used in the figures.
  - With `structural_damping_g`: `structural_damping_g` and `structural_damping_note`.
  - With `gust_psd table | deck`:
    - `gust_psd_source`, `gust_psd_interp`, `gust_psd_rms` (RMS of the table as given, m/s) and `gust_psd_range_hz`.
    - `gust_psd_variance_on_lines`: the share of the table's variance that the frequency lines carry.
    - `rms` (per output: `A_bar` × `gust_psd_rms`) and `rms_note`.
- ASE (built-in section and Goland flap plants): `control_law` in words (`beta_cmd = 1.6 x pitch + ...`),
  `control_law_active` (false when every gain is 0, so closed loop = open loop) and `control_law_note`.
- ASE gla: `gla.critical_H`, `gla.critical_output` and `gla.critical_note`. The critical gradient is the H with the
  largest closed-loop peak of `root.Mx`; its record is `timehist_gla_critical.txt` (`meta.critical true`, `meta.H`).
- ASE margins: `margins_vs_V` has 8 equally spaced speeds between the first and the last speed of the sweep; the
  first speed is the start of the scan and has no row (`margins_vs_V_note` says so).
- ASE turbulence writes `flutter_open.txt` / `flutter_closed.txt` like flutter suppression; when the sweep fails the
  reason is in `flutter_files_note`.
- ASE flutter_freq branch tables: column `real_root` (1 = real root; `freq_hz` and `k` are exactly 0 and g is the
  ±10 placeholder, the same rule as the PK real roots).
- `timehist_*.txt`: `units` come from one table (`flaap/launcher/signal_units.py`). Modal coordinates `eta` get the
  unit that follows from the model: m for a rigid translation, rad for a rigid rotation or a control, kg^0.5 m for an
  elastic mode with generalised mass 1, m for a mode scaled to a largest translation of 1. ASE sensor signals take
  the unit of the sensor type, freeplay α and h those of the section model. Only a column whose unit cannot follow
  from the model stays without one; it is listed in `meta.units_unknown` and `meta.units_unknown_reason` says why.
- Maneuver, gust (discrete and continuous) and transient runs: `loads_basis` (`increment`) and
  `loads_basis_note` (one sentence) say that the station and root loads are increments from the trimmed state,
  not totals.
- Whirl (rotor alone and on the airframe): the warnings of `flutter_whirl*.txt` are also in `warnings` of
  `results.txt`; thrust and induced-velocity values that are zero for the case are written as exact zeros.
- A failed run: `progress.txt` keeps the stage in which it failed (`state failed`).
- Freeplay describing function: when no limit cycle is found in the analysed speeds, `lco_note` says which of
  the two linear flutter speeds (zero hinge stiffness / nominal stiffness) is the lower one and what follows.
- Trim loads: `nodal_loads_note` is written for every structure. For a structure that is not a deck (built-in
  beam, drawn plate) it also says that the load card uses FLAAP's own node numbers (`modes.txt node_id_source`).
- `loads_gust.txt`: `case` names the gust shape of the run (`discrete 1-cos`, `discrete sine`, ...), and the
  figure titles follow it.
- `modes.txt`: `node_id_source` says where the numbers of the `nodes.id` column come from (the ids of the deck, or
  `none: ...` when the structure source has no ids). `vis_edges none` means the source has no element connectivity:
  a viewer draws the nodes only.
- A sharp-edged gust has no gradient: titles read `sharp-edged gust (step), U_ds = ...` instead of `H = 0.0 m`.

**Checked pitch maneuver** (`model maneuver`, `mode checked`: 14 CFR 25.331(c)(2) as the code implements it; the log says that item (iv), the effect of systems on the pitch control motion, is not modelled, so the input is the open-loop control history):
- `checked_direction both` (default) runs two conditions. The nose-up case (to `nz_limit`) writes the usual names (`timehist_maneuver.txt`, `spanload_maneuver.txt`, `loads_maneuver.txt`, `figures/*_maneuver*.png`, `anim_maneuver.gif`). The nose-down case writes the same files with the suffix `_nose_down` and its summary keys under `summary.nose_down.*` (`peak_control_deg`, `peak_nz`, `min_nz`, `peak_alpha_deg`, `peak_q_deg_s`, `final`, `peak_loads`, `root_loads`, `checked`, `loads_net.maneuver_nose_down`). With `nose_up` or `nose_down` alone there is one case and its keys stay at the top level.
- `n_z` and `n_y` are the acceleration of the centre of gravity (row of the mass matrix of the free translation / mass), not of the reference point of the rigid modes. The gust outputs `dnz`, `dny` and the transient `dnz` follow the same definition.
- `min_nz` is the smallest n_z of the record of a free-flying maneuver (the nose-down condition aims at 0 g).
- `peak_control_deg`, `peak_alpha_deg` and `peak_q_deg_s` are the values of the largest magnitude, with their sign (a nose-down maneuver has them below zero).
- `checked` holds what the case solved: `direction`, `case` (`scaled_down`: the amplitude is scaled down so that δ1 sin(ωt) just reaches the limit; `held_input`: it does not reach it and δ1 is held for the shortest Δt that does; `held_input_not_reached`: not reached even with the longest hold (5 s); `scaled_no_delta_max`: no maximum control deflection given, so the sine is scaled to the limit and δ1 is not checked) and `rule` (the sentence for that case, with the sub-paragraph of 25.331(c)(2)), `omega` with `omega_source` (`short period`, `pi V / (2 V_A)` when `v_a` is given and gives the larger frequency, or `given`; also `omega_short_period`, `omega_min`, `frequency_bound` = `applied` or `not applied (no v_a)`), `V`, `V_A`, the times `t1`, `t2`, `hold`, `t_max`, `t_cut` (the loads are counted up to `t_cut`, `cut_reason` says why), `t_peak` and `nz_peak` (the governing n_z), `nz_target`, `amplitude_deg`, `delta1_deg`, `reverse_limit_deg`, `reverse_truncated`, `nose_up_sign` and `dt`. Control limits come from `control_limits` of the control.
- The same keys are repeated in `timehist_maneuver*.txt` as `meta.direction`, `case`, `omega`, `t_max`, `t_cut`, `t_peak` and `nz_peak`.

**Lifting-surface geometry and jig shape** (`incidenceN`, `twistN`, `airfoilN`, `twist_axisN`; global `airfoil` of
route aero):
- Every route that writes `aero_mesh.txt` also writes `summary.geometry.<surface>` with these keys:
  - `span`, `area`, `aspect_ratio` with `aspect_ratio_basis` (`panel`, or `panel and mirror image` for a symmetric or
    antisymmetric half model);
  - `taper`, `sweep_le_deg`, `sweep_c4_deg`, `sweep_te_deg` (in the plane of the surface) and `dihedral_deg`;
  - `mac`, `x_mac_le` and `y_mac`;
  - `incidence_deg`, `twist_root_deg` and `twist_tip_deg` (streamwise);
  - `mean_line_root` and `mean_line_tip` (with camber only), and `twist_axis` (with `twist_axisN normal` only).
- With a jig shape, aero steady adds three things:
  - `derivatives` gets `CL0`, `Cm0`, `CL0_twist` / `Cm0_twist` (incidence + twist part), `CL0_camber` / `Cm0_camber`
    and `alpha_zero_lift_deg`.
  - `jig` = `{CL0, Cm0, CDi_alpha0, alpha_zero_lift_deg, Cm_zero_lift, CDi_zero_lift, note}`.
  - `per_surface.<surface>` = `{CL, Cm, CL_alpha_per_deg, CL0, Cm0}`, on S_ref and c_ref. It is also written for
    more than one surface without a jig shape, then without CL0 / Cm0.
- uvlm steady writes `CL0`, `Cm0` and `alpha_zero_lift_deg` when the jig shape gives lift or moment at α = 0.
- uvlm impulsive / gust put the jig shape into the boundary condition from t = 0+.
- tsd steady takes it as local incidence + twist(y) + mean-line slope of the lifting mean flow.
- The linear flutter, gust and unsteady-aero routes stay linear about the flat planform. The log says so when a jig
  shape is given.

### Deterministic station histories and structural load sets

`vectors_loads_*.npz` stores unrounded times in seconds and a matrix per station and method. The `histories` section of `case_manifest.json` maps the arrays to the cut geometry, method and component order. A missing component uses NaN throughout its column. The load database rejects intermittent missing values, inconsistent peak vectors, changed results and non-increasing times.

`loads_hull_sets true` writes `loads_hull*.zip` archives for discrete gust and maneuver runs with `loads_output` and `critical_load_sets` enabled. For each history the archive covers the union of all Mb/Mt hull times over the selected methods and stations. Each entry is an external load increment with explicit inertia in structural coordinates. Attached ZONA6 body pressures are transferred to the structure and buried wing boxes are excluded. Fixed bodies contribute no direct structural load. A local cut of the transferred nodal loads can differ from an aerodynamic panel cut.

```text
python -m flaap.load_database build loads.sqlite output/run_a output/run_b
python -m flaap.load_database hull loads.sqlite moments.csv --pair Mb Mt
python -m flaap.load_database extract loads.sqlite 37 84 sample.inp
```

Use the series ID and sample number from the exported CSV and the extension of the archived file. Different component pairs and general linear combinations can reach a sample without an archived deck. The original station vector remains available. See the [Studio guide](../studio/README.md) for interactive selection and multi-station combinations.

### Keys that say how far a result can be trusted

A viewer shows these next to the number they qualify; `summary.warnings` repeats each one that is a warning.

- **Rational-function fit** (flutter p, freeplay, gust, maneuver, transient, ase): `rfa_fit_error`,
  `rfa_fit_limit`, `rfa_fit_ok` and `rfa_fit_range_k` (the reduced frequencies the error is measured over). A poor
  fit adds `rfa_fit_suggestion` = `{nlag, predicted_fit_error, predicted_element_error, note}`: the setting to try
  and the error the refit predicts (`meets_limit` false: better, but still above the limit).
  `rfa_artefact_root` = `{V, freq_hz, k, growth}` is a growing root of the time-domain model above the largest
  reduced frequency of the table (`growth` = σ/ω): it comes from the fit, not from the aircraft, and makes a time
  response grow without limit; the suggestion then names fewer lag terms. Flutter speeds and
  limit cycles of the freeplay route leave out roots above 1.5 times that reduced frequency while others exist. A maneuver of a free-flying aircraft also writes `short_period_k`,
  `rfa_fit_error_band` = `{k_from, k_to, error}` around it and, with a poor fit,
  `short_period_wn_reference_fit`, `short_period_zeta_reference_fit` and `short_period_fit_change` (the short
  period of a converged refit and how far it moved).
- **Atmosphere** (`summary.atmosphere`, only with `atmosphere_file`): the table file the air of the run comes from. Density,
  speed of sound and temperature at an altitude, and an altitude found from a density, are read from it.
- **Flight Mach number at the flutter speed** (`summary.flutter_<method>` and `flutter_<method>.txt`):
  `flight_mach`, `aero_mach`, `speed_of_sound`, `speed_of_sound_source` (the altitude given, in the standard atmosphere or the table of `atmosphere_file`, else the standard
  atmosphere at the altitude of the density; then `flight_mach_note` says the Mach number is a standard-atmosphere
  display value because the config has neither `speed_of_sound` nor `altitude`), `mach_matched`, `mach_difference` (not written next to Mach 1; relative difference of
  √|1 − M²|, limit 5 %) and, when not matched, `mach_note`. It is a warning for a compressible aerodynamic Mach
  number and a notice for Mach 0.
- **Roots that did not converge** (`summary.flutter_<method>.unconverged_from`, speed sweep, only when
  `flutter_<method>_converged` is false): the lowest speed [m/s] with a PK root that did not converge. Above the critical
  speed it does not touch the result; below it a crossing may be missing.
- **Branch already unstable where it enters the GAF table** (`summary.flutter_<method>_unstable_entry`, every
  route that writes `flutter_<method>` through the flutter writer: flutter pk / k / p / g, ase, uvlm, whirl on the
  airframe; only when there is one): at low speed
  k = ωb/V is large, and a branch beyond the table (k > kmax) runs on extrapolated GAFs. A crossing there is not a
  flutter point (the warning "crossing(s) dropped ..." of `flutter_<method>.txt`). When the branch is still clearly
  unstable (g − g_struct > 0.005, and above `weak_crossing_g`) at its first root inside the table, and there is no
  critical point or its onset on the extrapolated GAFs lies below the critical speed, an instability may lie below
  the answer. The entry names the branch with the lowest entry speed: `mode`, `name`, `entry_velocity` [m/s],
  `entry_k`, `entry_freq_hz`, `entry_g` (first root inside the table), `onset_velocity_extrapolated` [m/s] and
  `onset_k_extrapolated` (where it turned unstable on the extrapolated GAFs: an estimate, not a result), `kmax`,
  `critical_velocity` (`none` without a critical point), `modes` (only with several such branches) and `note` (the
  same sentence as the warning in `summary.warnings`, with the action: raise kmax above `onset_k_extrapolated`, or
  start the sweep at a speed where k <= kmax). The points, crossings and `flutter_<method>` are not changed. The
  margin API (`flaap.margin`) gives the same per envelope point as `per_point[i].unstable_entry` and lists the points
  in `unstable_entry_points`. K method: its k sweep starts at kmax, so the entry is a branch already clearly unstable
  at the first k of the sweep; `onset_velocity_extrapolated` / `onset_k_extrapolated` are `none` (the method does
  not solve beyond the table) and the entry is written when its `entry_velocity` lies below the critical speed (or
  there is none). PK roots that did not converge where the branch enters the table: when its last root beyond the
  table is clearly unstable, the entry is written with `entry_converged false`, `entry_velocity` = the first speed
  whose root did not converge, `entry_k` / `entry_freq_hz` / `entry_g` `none` (not known) and `last_velocity`,
  `last_k`, `last_g` of that last root beyond the table; the note says that its stability inside the table is not
  known.
- **Strip-theory circulation function** (`summary.strip_theodorsen`, `aero_method strip`): what the strips really
  used. Without CAERO4 strips the key value (`exact` / `jones`); with an aero_deck's CAERO4 strips one entry per group,
  `CAERO4 <eid>: exact (PAERO4 CIRC 0)` or `CAERO4 <eid>: PAERO4 CIRC n (AEFACT m) at M x`, and `CAERO1 box rows:
  <key>` for CAERO1 rows of a mixed deck, joined by `; `. `strip_control_strips` is the number of strips with a
  trailing-edge control (`controlN`, CAOC of PAERO4, a flap surface joined to the wing, or a hinged part of the
  structure).
- **Notices of a flutter file**: `notice_details` holds, in the order of `notices`, the explanation and rule
  behind each one-sentence notice.
- **UVLM harmonic motion**: `cycles_asked`, `cycles_run`, `cycles_used_for_harmonic`, `cycles_min_for_harmonic`
  and `cycles_set_by`. The simulation end time rules when it is given; a record shorter than the start-up needs is
  a warning.
- **Freeplay**: `lco_ranges` lists the speed ranges in which a stable limit cycle was found (with amplitude and
  frequency at both ends, and whether the range starts at the first speed of the sweep, so that the onset lies
  below it); `lco_ranges_note` says in words when there is none. A curve with no finite value is not written. In
  `curves_bifurcation.txt` a frequency is `none` where the response decays, and the columns `diverged:sweep up` /
  `diverged:sweep down` mark where a sweep left the bounded response.
  With harmonic balance (`lco_harmonics` above 1, several elements, a law that is not symmetric, or `alpha0`)
  `lco_method` is `harmonic balance`, `lco_harmonics` the number of harmonics, `lco_turning_points` `{V, A_<unit>,
  f_hz}` the speeds where a branch of cycles turns back, and `lco_instability_note` the speeds at which a cycle gives
  way to a motion of twice the period or with a second frequency. `time_marching` has one row per speed and element:
  `V`, `element` (several elements only), `kind`, `A_tm_<unit>` / `A_hb_<unit>` (half peak-to-peak), `mean_tm_<unit>` /
  `mean_hb_<unit>` (middle of the range), `f_tm_hz` / `f_hb_hz`, `start` (`initial deflection`, or `next to the cycle`
  when that deflection decays); `<unit>` is `deg` or `m`. `curves_lco_df.txt` holds one group of curves per element
  (`A <element> [deg]`, `mean <element> [deg]`, without the name for one element) plus `f [Hz]`, each split into
  `stable n` and `all n` for branch n, with `meta.method` and `meta.harmonics`.
  An element with friction adds to its row `friction` [N m or N], `K_stick` and `breakaway` (deflection at which it
  starts to slip) and to the summary `V_f_stuck` (linear flutter speed of small motions, contact stuck),
  `lco_ranges_no_friction` and `friction_note`; `timehist_lco.txt` gets a column `friction_<element>`,
  `curves_lco_df.txt` the curves `without friction`, and `time_marching` the column `from_initial_deflection`
  (what the initial deflection alone leads to; a cycle that it does not reach is started next to the
  describing-function cycle). In mode time `lco.decay_note` says when the response decays although a stable cycle
  exists at that speed, and from which amplitude on it is reached.
  An element with a damper adds to its row `damping` (viscous, N m s/rad or N s/m) and `damping_quadratic` (force per
  velocity squared, N m s²/rad² or N s²/m²).
- **Net loads** (`summary.loads_net.<run>` and the meta of `loads_<run>.txt`): per station the ratio of each load
  method to force summation for Fz, Mb and Mt, and which one to use. Two methods that differ by more than the
  limit, and a method that was asked for but is not available, are warnings with the reason (mode displacement
  cannot carry the load of a surface that has no structural nodes).
- **Discrete gust**: `response_growth_root` = the largest root of the state matrix (real part, dominant state,
  share of the aerodynamic lag states, growth over the record); it is a property of the model, not a measure of a
  signal. Per output `peak_time`, `peak_at_end`, `record_end_s` and `peak_at_end_rule` say whether that output
  has its largest value at the end of the record. `gust_gradients_run` lists the gradient lengths really run
  (sweep plus refinement, ascending), `gust_gradients_sweep` the sweep and `gust_gradients_source` where it came
  from.
- **Control effectiveness**: `effectiveness_velocity` and `effectiveness_velocity_given` (false: no velocity was
  given and the headline value is at the middle of the sweep).

### Files written by the freeplay, ase, uvlm, aero, trim control / loads, whirl and transient routes

| route / mode | files |
|---|---|
| freeplay describing_function | `curves_lco_df.txt` (groups `A/delta0:...`, `f [Hz]:...` per branch, `nan` off-branch), `curves_lco_tm_vs_df.txt`, `timehist_lco.txt`, `figures/lco_bifurcation.png`, `figures/anim_lco.gif` |
| freeplay time | `timehist_lco.txt` (hinge, pitch, plunge or `eta:` modal coordinates), `figures/phase_plane.png`, `figures/anim_lco.gif` |
| freeplay / ase on `goland_flap` | additionally `modes.txt`, `aero_mesh.txt` (3-D display) |
| freeplay bifurcation | `curves_bifurcation.txt` (groups `A [deg]:sweep up/down`, `f [Hz]:sweep up/down`) |
| flutter uq | `modes.txt`, `uq_samples.txt` (kind `uq_samples`; header `n_samples seed uq_stiffness_cov uq_frequency_cov density`, `table samples records` with one row per sample: `sample stiffness_scale flutter_found flutter_speed flutter_freq_hz divergence_speed_eas freq_scale_<i>`; `nan` where no flutter / divergence was found; read back with `flaap.io.results_txt.read_result`), `figures/uq_flutter_speed.png` (histogram with nominal, mean, P5 / P95; frequency versus speed) |
| ase flutter_suppression | `flutter_open.txt`, `flutter_closed.txt` (+ legacy folders), `figures/ase_vg_rootlocus.png`, `figures/anim_flutter_mode_open.gif`, `figures/anim_flutter_mode_closed.gif` |
| ase margins | `curves_bode.txt` (groups `|L| [dB]:loop`, `phase [deg]:loop`; `meta` = the margins), `figures/nyquist_bode.png` |
| ase gla | `timehist_gla.txt` (open / closed root Mx, flap angle, w_g and the closed-loop `eta:<mode>` / `eta:flap` at the middle H), `spanload_gla.txt`, `spanload_gla_open.txt`, `figures/spanload_gla_compare.png`, `figures/anim_gla.gif` |
| ase force / matched_filter with `actuator_limit`, `actuator_rate_limit` | force: `force.outputs.<output>` gets `limited`, `reduction_limited`, `t_limited`, the time history the series `<output>:closed loop, limited`; matched_filter: the records get `peak_limited` (the largest load with the limits in the same gust, which is the worst gust of the linear loop), `timehist_matched_<load>.txt` the series `<output>:limited`; both: `summary.actuator_limits` as below (matched_filter: the largest values over the worst gusts, the time share over the written part of the record) |
| ase gla / response with `actuator_limit`, `actuator_rate_limit` | `summary.gla.rows` gets the columns `<output>:limited` (peak with the limits) and `limited_time_share`; the time histories get the series `<output>:closed loop, limited` (gla) or `<output>:limited` (response); `summary.actuator_limits` `{limit_deg, rate_limit_deg_s, H, <control>.{demand_peak_deg, deflection_peak_deg, rate_peak_deg_s, limited_time_share, limited_time}, note}` (`limited_time` in seconds; a force effector has the ending `_N` or `_Nm` in place of `_deg`, e.g. `demand_peak_N`, `force_peak_N`, `rate_peak_N_s`, and with a force effector the limits are in each actuator's own group: `limit_deg` / `limit_N` / `limit_Nm`, `rate_limit_deg_s` / `rate_limit_N_s` / `rate_limit_Nm_s`). The limits act on the actuator command; the deflection behind the actuator can overshoot them slightly |
| ase gla / response / force / matched_filter with nonlinear `elementN` (`limit`, `deadband`, `table`, `scale`, `product`) | the same `limited` columns, records and time histories as with actuator limits; `limited_by` says what they contain (`actuator limits`, `nonlinear control elements`, or both joined by `and`). `law_nonlinear.<element>`: `{type, linear_gain, input_peak, output_peak, time_share}` in the units of the signals (`time_share`: share of the time at the limit or inside the dead band; absent for the other types), and `law_nonlinear_note`. The `closed` results and all linear analyses use `linear_gain` |
| ase, general plant | `modes.txt`, `aero_mesh.txt`; flutter_suppression: `flutter_open.txt`, `flutter_closed.txt`; margins: `curves_bode_<cut>.txt`, `curves_margins_vs_V.txt` (groups `GM [dB]:<cut> upper/lower`, `PM [deg]:<cut>`), `figures/nyquist_bode.png`; mimo_margins: `curves_sigma.txt` (`sigma_min:I + L`, `sigma_min:I + L^-1` vs f [Hz]); gla: `timehist_gla.txt` (`<output>:open loop` / `:closed loop`, `w_g [m/s]`, middle H); turbulence: `curves_turbulence_psd.txt`; response: `timehist_response.txt` (`<signal> input` and the outputs); force: `timehist_force.txt` (`F:<load>`, `<output>:open loop` / `:closed loop`), `figures/force_response.png`; matched_filter: `matched_filter.txt`, `timehist_matched_<load>.txt`; flutter_freq: `flutter_freq_open.txt`, `flutter_freq_closed.txt` |
| ase statespace | `ase_statespace.txt` (blocks `open_<i>` / `closed_<i>` per `statespace_velocities` entry: `velocity`, `density`, `q`, `A`, `B`, `C`, `D`, `states`, `inputs`, `outputs`; open inputs `wg`, `wg_dot`, `<control>_cmd`, closed inputs `wg`, `wg_dot`, `<control>_cmd_ext`), `ase_statespace.npz` (the same as `<block>.A` … `<block>.outputs`); read back with `flaap.ase.load_state_space(path, prefix="closed_1")` |
| uvlm steady | `vlm_steady.txt`, `cp.txt` (box ΔCp per incidence), `curves_vlm_lift.txt` (CL, Cm vs α), `curves_vlm_polar.txt` (CDi vs CL + elliptic CL²/πA), `curves_vlm_spanload.txt`, `aero_mesh.txt` |
| uvlm impulsive / harmonic / gust | `timehist_uvlm.txt` (CL, CD, Cm, L [N], D [N], My [N m], plus `pitch_deg`, `plunge`, `gust_at_LE` and, for gusts at α ≠ 0, `dCL_gust`, `dL_gust`, `dMy_gust`), `curves_uvlm_spanload.txt`, `uvlm_wake.txt`, `figures/uvlm_wake.png` |
| uvlm flutter | `modes.txt`, `gaf_table.*`, `flutter_pk.txt`, `curves_uvlm_ss_damping.txt`, `curves_uvlm_ss_frequency.txt` |
| aero steady (VLM) | `aero_mesh.txt`, `cp.txt` (load case + per-unit columns), `curves_aero_spanload.txt` (cl c / c_ref and local cl of the load case vs y), with `elastica_ei` also `curves_elastica_shape.txt` (deflected wing axis z over y; with `elastica_gj` also `curves_elastica_twist.txt`, with `elastica_duration` also `curves_elastica_tip_time.txt`; written with `plots false` too), `figures/aero_load_cp.png`, `figures/geometry.png`; with `alphas`: `aero_sweep.txt` (α, CL, CDi, CD, Cm), `curves_aero_lift.txt` (CL, Cm vs α), `curves_aero_drag.txt` (CDi, CD vs α), `curves_aero_polar.txt` (CD vs CL + the e = 1 reference cd0 + CL²/πA); with a jig shape: `curves_aero_spanload_jig.txt` (cl c / c_ref of the jig shape at α = 0 and at the zero-lift α) |
| trim control | `modes.txt`, `aero_mesh.txt`, `cp.txt` (flexible / rigid / per rad), `curves_control_effectiveness.txt` (flexible / rigid vs V, clipped to ±3; `meta` = V_reversal, V_divergence), `curves_control_spanload.txt` (flexible and rigid lift per span), `figures/control_deformed.png` |
| trim loads | `modes.txt`, `aero_mesh.txt`, `cp.txt` (`load case`, `alpha` per rad), `nodal_loads.txt`, `cload.inp` or `force.bdf` (`cload_file`), `figures/loads_cp.png`, `figures/loads_deformed.png` |
| trim static (general solver) | `trim.txt` (plain text: each trim variable with free / prescribed / limit / weight tags, the residual and the `GeneralTrimResult` summary), `cp.txt` (one column `trim`), `spanload_trim.txt`, `figures/trim_cp.png`, `figures/trim_deformed.png` |
| trim static with `trim_other_half` | also `trim_sides.txt` and the run of the other config in `cases/other_half/`. Keys `symmetric_run`, `antisymmetric_run` (`this run` or `cases/other_half`), `sense_note`, `loads_part` and `span_part` (what the station loads and the `table span` hold: `aero + inertia` or `aerodynamic part only`); `table variables` (`name value unit from`), `table controls` (`control right_deg left_deg right_hinge left_hinge`, N m), `table centre_controls` (`control deg hinge`: a control in the plane y = 0, whole surface), `table loads` (`load unit right left symmetric antisymmetric`, `load` = `<station>.<component>`), `table centre_loads` (`load unit whole`: a station of a centreline surface, twice the half model), `table span` (`y`, then `Fz`, `Mx`, `My` each as `_right` and `_left`). Right = symmetric + antisymmetric, left = symmetric - antisymmetric; the left values are in the mirrored sense (bending up and trailing edge down are positive on both sides). A table without rows is left out. `summary.trim_sides` `{file, other_run, other_config, other_residual, nodal_file}`. With `loads_output` or `element_stress`: `nodal_loads_sides.txt`, `table nodes` (`grid side x y z Fx Fy Fz Mx My Mz`, `side` = `right`, `left` or `centre`; aircraft axes on both sides, grids in the plane y = 0 with the load of both halves; grids without load are left out). With `element_stress`: `element_stress_right.txt` and `element_stress_left.txt` in the format of `element_stress.txt`, recovered from the sum and the difference of the two displacement solutions; the left file is the mirror image (ids, axes and `x y z` of the right-hand element, key `side_note`), summaries `element_stress_right` and `element_stress_left` |
| trim static with `trim_links` | `summary.trim_links.<follower>` = `ratio x variable` (several joined by `, `; deg per deg, deg per deg/s, or N for an applied force); `trim.txt` marks the follower `follows ...` |
| trim static with `aero_deck_trim`, half model | `summary.trim_card_not_solved`: the variables of the TRIM card that belong to the other symmetry and are not solved in this run |
| trim derivatives | `derivatives.txt` (kind `derivatives`; the reference values, `x_cg`, `units`, `derivatives` rows `{variable, coefficient, rigid, restrained, unrestrained, ratio_restrained, ratio_unrestrained}`, `inertial` rows `{mode, coefficient, value}` of the restrained case per m/s² or rad/s² of the rigid mode, `stability`, `q_divergence`, `intercepts`, and with `velocities` a `sweep` of rows `{velocity, q, variable, coefficient, rigid, restrained, unrestrained}`), with `velocities` also `curves_derivative_ratio_<coef>.txt` and `curves_neutral_point.txt`, `figures/derivatives.png` (flexible / rigid bars) |
| transient frequency | `modes.txt`, `aero_mesh.txt`, `gaf_table.*`, `freqresp.txt`, `curves_freqresp_amplitude.txt`, `curves_freqresp_phase.txt`, `figures/freqresp.png`, mode-shape figures |
| transient force / eject | `modes.txt`, `aero_mesh.txt` and `gaf_table.*` (not with `in_vacuo true`), `timehist_transient.txt`, `figures/timehist_transient.png`, `figures/transient_response.png` (applied loads, accelerations, displacements, dnz; dotted lines at the releases), `figures/transient_station_loads.png` (FSM vs MDM per station component, steady state dotted), mode-shape figures |
| whirl forward / upward, with `rpm_range` | `curves_whirl_rpm.txt` (x = \|rpm\|, one column per branch: decay rate Re(λ) [1/s], > 0 unstable), `curves_whirl_rpm_g.txt` (g = 2 Re(λ) / \|Im(λ)\|; it grows without bound where the frequency of a branch passes 0, NaN where the root is real), `curves_whirl_rpm_freq.txt` (fixed-system frequency Im(λ) / 2π [Hz]: the multiblade coordinates of the coupled model are the non-rotating ones, so these are the frequencies a fixed sensor sees); `meta` has `velocity` (the speed of the sweep, m/s), `rpm_sense` (+1 / -1, the sense of rotation of `rotor_rpm`), `in_vacuo`; the columns are named by the branches (`regressing lag`, `advancing flap`, `body pitch`, `body roll + flap`, `flap collective`, ... : the coupled model (flap / lag / rotor-speed DOF) names a branch, also in the `names` of `flutter_whirl.txt`, by the DOF group with the largest kinetic-energy share at the point of the sweep where the modes are least mixed: `body pitch` / `body roll` (a support DOF; `body roll + flap` when the blades carry >= 25 % of the energy; wing modes keep their names), `regressing` / `advancing` `flap` / `lag` (cyclic multiblade pair; regressing = the blade-deflection pattern moves backward relative to the blades, i.e. the fixed-frame frequency is below 1/rev for a pattern turning with the rotor), `flap collective`, `lag collective`, `rotor speed`; equal names are numbered `(1)`, `(2)`), `figures/flutter_whirl_rpm.png` (decay rate and frequency over \|rpm\|, onset marked), the `curves_*.png`; no `flutter_whirl.txt` (its V column is a speed in m/s). Branches are tracked over the rpm by eigenvalue distance and mode-shape correlation with unit DOF weights (a heavy body does not hide the blade angles), as in the speed sweep; where two roots veer the identity can exchange, so the name of the mode at the onset is `summary.whirl_rpm.name` |
| whirl forward / upward | `flutter_whirl.txt` (the `flutter` layout, method `whirl`; the `points` table has an extra `whirl` column: +1 forward, −1 backward whirl), `flutter_whirl/` (legacy files), `curves_whirl_trim.txt` (over the sweep: `collective [deg]`, `thrust [kN]`, `induced velocity [m/s]` (plotted) and `torque [N m]`, `through-flow V_n + v_i [m/s]` (axial flow through the disk, V + v_i for the forward rotor), `momentum residual [N]` (2ρA v_i \|V_rel − v_i e_s\| − T; ≈ 0 on a valid momentum state) (written, not plotted)), `curves_whirl_index.txt` (whirl direction index per branch), `figures/flutter_whirl.png`, `figures/anim_whirl.gif` |
| whirl airframe | `modes.txt`, `aero_mesh.txt`, `flutter_whirl_<coupling>.txt` (the `flutter` layout: V-g / V-f of the structural modes and the mount DOFs; `points` carry the per-rotor whirl index, +1 forward / −1 backward, and `point_modes`), `flutter_whirl_<coupling>/` (legacy files), `curves_whirl_trim.txt` (the columns of whirl forward / upward per rotor, prefixed with the rotor name when there are several; not with `whirl_coupling wing_aero_only`), `curves_whirl_rpm.txt` and `curves_whirl_rpm_freq.txt` (damping and frequency over the rotor speed at `velocity`; one curve per branch), `curves_whirl_map.txt` (critical speed over the mount stiffness scales), `figures/flutter_whirl_<coupling>.png`, `figures/whirl_map.png` |

Curve labels of the form `group:name` are plotted together in Studio, one axis per group.

## export/ (key `export`)

The common key `export` (any route; default none) lists post-processing and matrix formats:
`vtk, tecplot, unv, op4, mat, npz, nastran_aero`, or `all`. After the route has finished, the run writes them to
`<output_dir>/export/` (the folder is emptied first). Every file is also listed in `results.txt` → `artifacts`, and
`summary.export` = `{formats, files, bytes, elapsed_s}`. A run without `export` writes no `export/` folder and
leaves the outputs above unchanged. It also does not delete an `export/` folder left by an earlier run.
Only data the route actually computed is exported. Every item that cannot be written is logged in `log.txt` as
`export: skipped <what> - <why>`. Preflight rules: an unknown format is error `CFG-EXPORT-001`; a format that the
route cannot fill is warning `CFG-EXPORT-002`.

Conventions are those of the rest of FLAAP: SI units; x downstream, y right, z up; harmonic time dependence
e^{iωt}; k = ωb/U. ΔCp is the lower minus upper pressure coefficient, positive for lift along the box normal
(`normal` field). A complex quantity (ΔCp per mode and k, flutter eigenvector q) is written as `_re` / `_im` fields.
An animation frame θ_j = 2πj/24 (j = 0..23) holds the real displacement Re(q e^{iθ_j}) expanded with the mode
shapes. The frames are not normalised beyond the eigenvector scaling in `flutter_<method>.txt` (largest
component = 1).

### Visual files (`vtk`, `tecplot`, `unv`)

`vtk` writes legacy ASCII VTK 3.0 `UNSTRUCTURED_GRID` files (values `%.10g`). A set of steps is written as
`<stem>_NNNN.vtk` plus a `<stem>.vtk.series` index (ParaView file-series JSON 1.0; `time` = the step value).
Open the `.vtk.series` file in ParaView to get the animation. `tecplot` writes one ASCII `<stem>.dat` per stem
(`DATAPACKING=BLOCK`, values `%.9E`), with one FE zone per step (`ZONETYPE` FEQUADRILATERAL / FETRIANGLE /
FELINESEG, `STRANDID=1`, `SOLUTIONTIME` = the step value). Per-box fields are `CELLCENTERED`.

`unv` writes one I-DEAS universal file `<stem>.unv` per stem: units (164, SI), nodes (2411), elements (2412; the property
number is `surface_id` + 1) and one dataset 55 (data at nodes, single precision) per step and field. ID line 1 names the
field and the step. `displacement` and `rotation` are one 6-DOF vector. Values of a box stand on the four nodes of that
box; boxes do not share nodes, so nothing is averaged. Id fields are left out. Analysis type: normal mode (frequency,
generalized mass), transient (time histories in seconds, animation frames as a share of the cycle), frequency response
(steps over k; the frequency field holds the reduced frequency) or static. `modes_struct.unv` can be used again as
`structure_file`.

| stem | mesh | fields | steps (time) | written when |
|---|---|---|---|---|
| `aero_mesh` | aero boxes (quads) | `box_id`, `surface_id`, `area` [m²], `normal`, and with a jig shape `jig_slope_deg` (incidence + twist − dz_c/dx at the box control point, LE up along the normal) | – | the run has an aero mesh |
| `modes_struct` | structural nodes (beam lines / FE faces / points) | `node_id`, `displacement` [m per unit q], `rotation` [rad per unit q] | one per mode (mode number) | the run has a modal model |
| `modes_aero` | aero box corners | `h` (displacement along the box normal), `displacement` | one per mode | modal model and aero mesh |
| `cp`, `cp_2`, … | aero boxes | `dcp_re_<mode>`, `dcp_im_<mode>` (also `<gust>`), or `dcp_<column>` for a steady table | one per k (k) | the route wrote `cp.txt` (`cp` = the table in `cp.txt`) |
| `aero_bodies` | body panels (quads, normal outward) | `panel_id`, `body_id`, `area` [m²], `normal` | – | the run has `bodyN` panels (`aero_method zona6` / `zona7`, aero steady with bodies) |
| `modes_bodies` | body panel corners | `displacement` (value at the panel centroid plus its x derivative times the distance along x) | one per mode | bodies and mode shapes |
| `cp_bodies` | body panels | Cp, positive pressing on the surface: `cp_re_<mode>`, `cp_im_<mode>` (also `gust`), `cp_<column>` for a steady table, `cp_alpha` per rad (aero steady) | one per k (k) | body pressures of the last GAF table |
| `trim_bodies` | body panels | `cp_trim`, `force` = −q Cp A n [N]; `displacement` when the trimmed state holds elastic coordinates | – | trim static / loads with bodies |
| `flutter_mode_<method>_bodies`, `timehist_<name>_bodies` | body panel corners | `displacement` | as the `_aero` files | bodies and mode shapes |
| `flutter_mode_<method>_struct` / `_aero` | structural nodes / aero box corners | `displacement`, `rotation` / `h`, `displacement` | 24 frames over one cycle (θ/2π) | a flutter table with a critical point (flutter, else divergence); per method (`pk`, `k`, `p`, `g`, ASE `open` / `closed`) |
| `trim` | aero boxes | `displacement`, `h` of the trimmed / load / response state (elastic and control coordinates), the box ΔCp columns of `cp.txt` and `force` = q ΔCp A n [N] | – | trim static / loads / control |
| `timehist_<name>_struct` / `_aero` | structural nodes / aero box corners | displacement from the modal coordinates `eta:<mode>` | ≤ 120 frames (t [s]; every n-th step) | a time history with modal coordinates (gust, maneuver, freeplay, ase gla, transient) |
| `tsd_steady`, `tsd_unsteady` | TSD wing grid (z = 0) | `cp`, `cp_lower` / `cp_re_<mode>`, `cp_im_<mode>` | – / one per k | tsd steady / tsd runs that write `tsd_unsteady.npz` |
| `uvlm_wake` | wake panels at the last step | `surface_id` | – | uvlm impulsive / harmonic / gust |

Trim static: the route writes `cp.txt` itself, so the exported pressures are the 5-significant-digit values of
`cp.txt` (the zone title says so). uvlm steady writes its box ΔCp per incidence into `cp.txt` (see `cp.txt` above).

### Matrices (`op4`, `mat`, `npz`)

`matrices.op4` is in Nastran OUTPUT4 **formatted (ASCII), non-sparse** layout, double precision. A header gives
`NCOL NROW NF NTYPE` (4I8), the name (A8) and `1P,3E23.16`. A record `ICOL IROW NW` (3I8) precedes each non-null
column, followed by its values (complex values as re, im pairs). The closing record is `NCOL+1 1 1` with the
value 1.0. Form 1 is square, 2 rectangular, 6 symmetric. Type 2 is real double, 4 complex double. Matrices:
`MHH`, `KHH`, `BHH` (generalized mass, stiffness and viscous damping), `QHHnnn` (complex, k number nnn) and
`QHGnnn` (gust column). `matrices_op4_index.txt` (kind `export_index`) lists name, size, form, type and k per
matrix, plus Mach, bref, mode names and the convention
M q̈ + B q̇ + K q = q_dyn Q_HH(k) q + q_dyn Q_HG(k) w_g/V. `flaap.io.op4.read_op4` reads the file back. It also takes
the sparse and BIGMAT layouts; binary OUTPUT4 is read by `flaap.aero.gaf_io.read_op4_binary`. The export writes the dense text form only.

`matrices.npz` (numpy) and `matrices.mat` (MATLAB, scipy `savemat`; string lists become cell arrays) hold the
same arrays under these names:

| names | content |
|---|---|
| `MHH`, `KHH`, `BHH`, `mode_names` | generalized matrices |
| `k`, `QHH` (nk × nm × nm), `QHG` (nk × nm), `mach`, `bref`, `gaf_names` | GAF table (as `gaf_table.npz`) |
| `rfa_*` (`rfa_A`, `rfa_A0` …, `rfa_lag`, `rfa_beta`, …) | rational function approximation, when the route fitted one (flutter p / all, gust, maneuver, transient, ase, freeplay) |
| `modal_freq_hz`, `modal_gen_mass`, `modal_nodes`, `modal_node_ids`, `modal_shapes` (Nn × 6 × nm), `modal_labels` | modal model |
| `flutter_<method>_V`, `_freq_hz`, `_g`, `_k`, `_names`, `_density`, `_crit_velocity`, `_crit_freq_hz`, `_crit_kind`, `_crit_mode`, `_pt_*` | V-g-f tables |
| `ss_A`, `ss_B`, `ss_C`, `ss_D`, `ss_states`, `ss_inputs`, `ss_outputs`, `ss_velocity`, `ss_density`, `ss_q`, `ss_mach`, `ss_bref`, `ss_source` | state space ẋ = A x + B u, y = C x + D u |

The state space comes from the route's own model:
- flutter p: the p-method system at the velocity of the critical point (`ss_flutter_index` = its row);
  eig(A) are the p-method roots λ = gω/2 + iω.
- gust / maneuver: the gust or maneuver plant.
- ase: open loop `ss_*` and closed loop `ss_cl_*`.
- freeplay time: `ss_A_free`, `ss_bh`, `ss_c`, `ss_K_lin`.
- transient: one set per phase (`ss_*`, `ss_phase2_*`, …, `ss_t_start`). Its inputs are the applied loads /
  store releases, and it is the in-vacuo model with `in_vacuo true`.
- No state space for pk / k / g flutter, freeplay describing_function, modal, aero, trim, tsd, uvlm or whirl.

### `nastran_aero.bdf` (`nastran_aero`)

This is an MSC Nastran SOL 145 bulk-data fragment (free-field, SI) of the lifting surfaces: CAERO1 (+ AEFACT),
PAERO1, SPLINE1 / SPLINE2 + SET1 (FLAAP's structural node ids), AERO (REFC = 2 bref, symmetry flag), MKAERO1
(the k values of the run), FLUTTER / FLFACT (density, Mach, velocities) and EIGR. It is not a complete deck. You
must add the structural model, executive / case control and SPCs.

With a jig shape (`incidenceN` / `twistN` / `airfoilN`), the fragment also holds a `DMI W2GJ`. It is one real
column with one row per box in CAERO1 box-id order. Each row is the jig slope [rad] at 3/4 of the box chord (also
for a zona7 panel mesh), with the sign of a positive angle of attack (LE up along the box normal). SOL 144 reads
W2GJ by name. Its sign convention has not been checked against a Nastran run; check it for your Nastran version.
No DMI is written for a flat jig, or when the boxes are not the CAERO1 boxes of the surfaces.
