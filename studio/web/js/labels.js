// Human labels (label, unit) of every config key the forms show, and the one-line helper under each row.
// The raw key stays visible only with the "Config keys" toggle and in the row tooltip.
// tests/test_studio_browser.py checks that every key served by /api/models has an entry here.

export const LABELS = {
  // run / output
  model: ['Analysis route'], mode: ['Method'],
  title: ['Title'], plots: ['Make plots'], verbose: ['Verbose log'], output_dir: ['Output folder'], output_json: ['Write JSON'],
  export: ['Export files'], animation: ['Write animation (GIF)'],
  // structure
  structure: ['Model type'], structure_file: ['Model file'], nmodes: ['Number of modes'], damping: ['Structural damping ratio', 'ζ'],
  allow_negative_damping: ['Allow negative structural damping'],
  bulk_file: ['Bulk data file (GRID cards)'], subcase: ['SOL 103 subcase'],
  mode_files: ['Mode shape files'], frequency_file: ['Frequency / eigenvalue file'], radioss_units: ['Units of the run', 'mass, length, time'],
  rigid_body_axes: ['Rigid-body motions (free-free)'], rigid_modes: ['Keep rigid-body modes (Nastran)'],
  rigid_body_ref: ['Rigid-body reference point', 'x, y, z  m'], rigid_hz: ['Rigid-mode frequency limit', 'Hz'],
  rigid_body_shapes: ['Rigid-body mode shapes'],
  elastic_min_hz: ['Lowest elastic frequency', 'Hz'], modal_mass: ['Generalized masses'],
  mass_matrix_file: ['Mass matrix file'], mass_matrix_name: ['Matrix name in the file'],
  modal_matrices_file: ['Generalized matrices file'], mode_stress_file: ['Element stresses of the modes'],
  unv_cs_matrix: ['UNV coordinate-system matrix layout'], op2_backend: ['OP2 reader'],
  length_scale: ['Length scale'], mass_scale: ['Mass scale'], units: ['Unit system of the file'],
  struct_mirror: ['Mirror plane'], struct_rotate: ['Rotation', 'axis, deg, ...'], struct_translate: ['Translation', 'dx, dy, dz  m'],
  experimental_frequencies: ['Use measured frequencies'], nelem: ['Number of beam elements'], beam_sweep: ['Beam sweep angle', 'deg'],
  beam_span: ['Beam length', 'm'], beam_chord: ['Chord', 'm'], beam_ei: ['Bending stiffness EI', 'N·m²'],
  beam_gj: ['Torsional stiffness GJ', 'N·m²'], beam_mass: ['Mass per length', 'kg/m'],
  beam_inertia: ['Pitch inertia per length about the elastic axis', 'kg·m'], beam_ea: ['Elastic axis', 'x/c'],
  beam_cg: ['Centre of gravity', 'x/c'],
  plate_root_le: ['Root leading edge', 'x, y, z  m'], plate_root_chord: ['Root chord', 'm'],
  plate_tip_le: ['Tip leading edge', 'x, y, z  m'], plate_tip_chord: ['Tip chord', 'm'],
  plate_nchord: ['FE elements chord'], plate_nspan: ['FE elements span'],
  thickness: ['Thickness', 'm'], material: ['Material'],
  clamp_spring: ['Root fixture rotational stiffness', 'N m/rad per m'],
  young: ["Young's modulus", 'Pa'], poisson: ["Poisson's ratio"], material_density: ['Material density', 'kg/m³'],
  clamp: ['Clamp'], clamp_group: ['Clamp group'], fe_type: ['Element family'], mesh_size: ['Mesh size', 'm'],
  element: ['Solid element type'], mesh_order: ['Element order'], recombine: ['Quad elements (recombine)'],
  mesh_dim: ['Mesh dimension'], mesh_algorithm: ['Gmsh meshing algorithm'], group_thickness: ['Thickness per physical group', 'name, t (m), ...'],
  mesh_save: ['Save the FE mesh as'],
  // aerodynamics
  mach: ['Mach number'], bref: ['Reference semi-chord b (= MAC/2)', 'm'], symmetry: ['Symmetry'], kmax: ['Max reduced frequency'],
  nk: ['Reduced-frequency points'], k_list: ['Reduced frequencies'], spline: ['Structure to aero spline'], aero_method: ['Aero method'],
  control_hinge_axis: ['Control rotation axis'], align_controls: ['Align panel edges with the controls'], align_wakes: ['Align panel edges with the wake in front'],
  spline_scope: ['Spline scope'], spline_parts: ['Hinged parts of the structure'], spline_tol: ['Node distance to the panel', 'mean chords'], spline_nodes: ['Nodes per surface spline'],
  spline_bulk: ['Nastran spline bulk file'], mode_symmetry: ['Mode parity filter'],
  body_auto: ['Fuselage as a closed 3-D body'], body_n_axial: ['Body panel rows along the axis'], body_n_circ: ['Body panels around'],
  machbox_nx: ['Mach boxes along the root chord'], zona7_control: ['ZONA7 control point', 'chord fraction'],
  piston_order: ['Piston theory order'],
  nchord: ['Chordwise panels (auto surface)'], nspan: ['Spanwise panels (auto surface)'],
  // flight
  density: ['Air density', 'kg/m³'], altitude: ['Altitude', 'm'], velocities: ['Velocity sweep', 'm/s: from, to, count'],
  velocity: ['Velocity', 'm/s'], nlag: ['Lag terms'], methods: ['Flutter methods'],
  weak_crossing_g: ['Weak-crossing damping limit', 'g'],
  t_end: ['Simulation end time', 's'], dt: ['Time step', 's'], span_stations: ['Main-wing span cuts', 'cuts'],
  // flutter: flight path, modes, damping, margins
  sweep: ['Flight path'], altitudes: ['Altitude sweep', 'm: from, to, count'], isa_delta_temp: ['ISA temperature offset', 'K'], atmosphere_file: ['Atmosphere table file'],
  mach_list: ['Mach numbers'], mach_densities: ['Density per Mach', 'kg/m³'],
  sweep_pairs: ['Speed and density pairs'], pair_type: ['Second value of each pair'],
  modes_select: ['Modes used', 'mode #'], modes_omit: ['Modes left out', 'mode #'],
  mode_damping: ['Damping per mode'], damping_type: ['Damping type'], damping_table: ['Damping versus frequency', 'Hz, value, ...'],
  damping_levels: ['Damping levels for the read-off', 'g'],
  design_speed: ['Design dive speed V_D (EAS)', 'm/s'], margin_factor: ['Required flutter margin factor'],
  participation: ['Mode participation'], sensitivity: ['Flutter sensitivities'], sensitivity_fd: ['Sensitivity check'],
  // static aero (VLM)
  alpha: ['Angle of attack', 'deg'], alphas: ['Angle-of-attack sweep', 'start, stop, count  deg'],
  deflections: ['Control deflections', 'name deg, ...'], x_ref: ['Moment reference x', 'm'],
  airfoil: ['Airfoil camber line', 'flat or naca2412'], cd0: ['Profile drag coefficient c_d0 (added to CD)'],
  // trim
  nz: ['Load factor n_z', 'g'], ny: ['Lateral load factor n_y', 'g'], nx: ['Load factor along the flight path n_x', 'g'], trim_drag: ['Drag from the pressures'], trim_free: ['Trim variables (free)'], trim_fixed: ['Prescribed trim variables'],
  control: ['Control surface'], amplitude_deg: ['Control deflection', 'deg'], effectiveness_output: ['Effectiveness measured on'],
  lift_mass: ['Mass carried by the wing', 'kg'], flexible: ['Include the elastic deformation'], cload_file: ['Air-load card file (FE program)'],
  roll_accel: ['Roll acceleration', 'deg/s²'], pitch_accel: ['Pitch acceleration', 'deg/s²'], yaw_accel: ['Yaw acceleration', 'deg/s²'],
  // trim extensions, load survey, element stresses (trim_ext_spec.py), ground effect, matched filter, actuator limits
  ground_height: ['Height above the ground', 'm'], trim_constraints: ['Load limits of the trim'], trim_links: ['Controls that follow another variable'], initial_trim: ['Trimmed flight before the response'], trim_other_half: ['Other half of an asymmetric condition'],
  dynamic_derivatives: ['Unsteady (rate) derivatives'], dynamic_k: ['Reduced frequency of the rate derivatives'],
  elastica_ei: ['Bending stiffness EI', 'N·m²'], elastica_gj: ['Torsional stiffness GJ', 'N·m²'], elastica_ea: ['Elastic axis position', 'chord fraction'],
  elastica_polar: ['Section lift correction', 'attached CL, measured CL, …'], elastica_alpha_cl: ['Section lift curve', 'angle (deg), CL, …'],
  elastica_mass: ['Mass per length', 'kg/m'], elastica_inertia: ['Torsional inertia per length', 'kg·m'], elastica_duration: ['Time of the step response', 's'],
  elastica_steps: ['Output intervals'], elastica_damping: ['Mass-proportional damping', '1/s'], elastica_lag: ['Lag of the lift correction', 's'],
  survey_source: ['Flight cases from'], vn_mass: ['Aircraft mass', 'kg'], vn_wing_area: ['Wing area', 'm²'],
  vn_chord: ['Mean geometric chord', 'm'], vn_cl_max: ['Maximum normal-force coefficient'],
  vn_cl_min: ['Negative maximum normal-force coefficient'], vn_lift_slope: ['Lift-curve slope of the gust formula', '1/rad'],
  vn_nz_max: ['Positive limit load factor', 'g'], vn_nz_min: ['Negative limit load factor', 'g'],
  vn_vc: ['Design cruising speed V_C (EAS)', 'm/s'], vn_vd: ['Design diving speed V_D (EAS)', 'm/s'],
  vn_altitudes: ['Altitudes of the V-n diagram', 'm'], vn_gusts: ['Gust lines'],
  vn_gust_vc: ['Derived gust velocity at V_C', 'm/s'], vn_gust_vd: ['Derived gust velocity at V_D', 'm/s'],
  vn_pull_up_rate: ['Pitch rate of the steady pull-up'], survey_mach: ['Mach number of the cases'],
  survey_mach_step: ['Mach step of the aerodynamics'],
  element_stress: ['Element stresses'], stress_outputs: ['Element results over time'], stress_allowable: ['Allowable stress', 'Pa'],
  maneuver_method: ['Maneuver solution'], gust_method: ['Discrete gust solution'], matched_loads: ['Loads to maximise'],
  actuator_limit: ['Largest actuator deflection or force', 'deg, N or N m'], actuator_rate_limit: ['Largest actuator rate', 'deg/s, N/s or N m/s'],
  control_limits: ['Trim variable limits', 'name, min, max, ...'], trim_weights: ['Deflection weights of the objective'],
  trim_load_weights: ['Loads to keep small', 'load, scale, ...'], trim_objective: ['What the trim minimises'],
  // gust
  gust_gradients: ['Gust gradient H', 'm'], fg: ['Gust alleviation factor'], zmo: ['Maximum operating altitude', 'm'], gust_weights: ['Weights for F_g', 'MLW, MTOW, MZFW'], gust_refine: ['Gust gradient refinement', 'rounds'], gust_velocity: ['Gust velocity', 'm/s'],
  gust_length: ['Gust gradient H', 'm'], gust_shape: ['Gust shape'], turbulence_length: ['Turbulence scale length L', 'm'],
  turbulence_intensity: ['Turbulence intensity σ', 'm/s'], turbulence_duration: ['Turbulence record length', 's'],
  turbulence_seed: ['Random seed'], nlag_gust: ['Gust lag terms'],
  // maneuver
  nz_limit: ['Limit load factor', 'g'], command_table: ['Command time history'], actuator: ['Actuator model'],
  v_a: ['Maneuvering speed V_A', 'm/s'], checked_direction: ['Checked maneuver direction'],
  // flutter hinge DOF
  hinge_dof: ['Control hinge DOF'], hinge_frequency: ['Hinge rotation frequency', 'Hz'], hinge_stiffness: ['Hinge stiffness', 'N m/rad'],
  control_mass: ['Control surface mass', 'kg'], hinge_inertia: ['Hinge inertia', 'kg m²'],
  hinge_static_moment: ['Hinge static moment', 'kg m'], hinge_damping: ['Hinge damping ratio', 'ζ'],
  // typical section
  section_b: ['Semi-chord b', 'm'], section_a: ['Elastic axis a', 'semi-chords aft of mid-chord'],
  section_c: ['Hinge line c', 'semi-chords aft of mid-chord'], section_mass: ['Wing (pitching) mass', 'kg'],
  section_total_mass: ['Total plunging mass', 'kg'], section_span: ['Span', 'm'],
  section_x_alpha: ['Pitch static unbalance x_α'], section_x_beta: ['Flap static unbalance x_β'],
  section_r_alpha2: ['Pitch radius of gyration² r_α²'], section_r_beta2: ['Flap radius of gyration² r_β²'],
  section_f_h: ['Plunge frequency', 'Hz'], section_f_alpha: ['Pitch frequency', 'Hz'], section_f_beta: ['Flap frequency', 'Hz'],
  section_zeta: ['Section damping ratios (plunge, pitch, flap)', 'ζ'],
  // freeplay
  nonlinearity: ['Nonlinearity type'], freeplay_deg: ['Freeplay half-gap δ0', 'deg'],
  inner_stiffness_ratio: ['Stiffness ratio inside the gap'], preload_deg: ['Preload', 'deg'],
  alpha0: ['Steady angle of attack', 'deg'], tm_velocities: ['Time-marching check speeds', 'm/s'], lco_harmonics: ['Number of harmonics'], initial_deflection_deg: ['Initial deflection', 'deg'],
  // ASE
  actuator_frequency: ['Actuator bandwidth', 'Hz'], actuator_damping: ['Actuator damping ratio', 'ζ'],
  sensors: ['Sensors in the loop'], feedback_gains: ['Feedback gains'], gust_amplitude: ['Gust amplitude', 'm/s'],
  // TSD
  tsd_nx: ['TSD grid points x'], tsd_le_refine: ['TSD leading-edge refinement'], tsd_ny: ['TSD grid points y'], tsd_nz: ['TSD grid points normal to the wing'],
  tsd_n_up: ['TSD upstream grid points'], tsd_n_down: ['TSD downstream grid points'], tsd_n_out: ['TSD outboard grid points'],
  tsd_x_up: ['TSD upstream extent', 'root chords'], tsd_x_down: ['TSD downstream extent', 'root chords'],
  tsd_y_out: ['TSD outboard extent', 'root chords'], tsd_z_top: ['TSD normal extent', 'root chords'],
  tsd_tol: ['TSD residual tolerance'], tsd_maxiter: ['TSD Newton iteration limit'],
  tsd_ptc: ['TSD pseudo-transient recovery'], tsd_ptc_maxiter: ['TSD recovery iteration limit'], tsd_pml: ['TSD absorbing far-field layer'],
  tsd_pml_frac: ['Absorbing layer share'], tsd_pml_sigma: ['Absorbing layer strength'], tsd_gamma: ['Ratio of specific heats'],
  tsd_pitch_k: ['Reduced frequency', 'half root chord'], tsd_pitch_deg: ['Pitch amplitude', 'deg'], tsd_pitch_axis_x: ['Pitch axis position x', 'm'],
  tsd_pitch_order: ['Harmonics (0 = small amplitude)'], tsd_pitch_reuse_lu: ['Reuse the factorization'], speed_of_sound: ['Speed of sound (measured)', 'm/s'],
  tsd_reynolds: ['Reynolds number (boundary layer)'], tsd_reynolds_length: ['Length of the Reynolds number', 'm'], tsd_transition: ['Boundary layer turbulent from', 'x/c'], tsd_static_q: ['Dynamic pressure of the deformed wing', 'Pa'],
  tsd_thickness: ['Airfoil thickness profile'], tsd_camber: ['Camber line'], tsd_mean_file: ['Steady flow from a CFD file'], tsd_mean_grid: ['PLOT3D grid of the CFD file'], tsd_mean_axes: ['Axes of the CFD file'], tsd_mean_scale: ['Length unit of the CFD file', 'm'], tsd_mean_shift: ['Origin of the CFD file', 'm'], tsd_alpha: ['Mean angle of attack', 'deg'], tsd_beta: ['Mean sideslip angle', 'deg'],
  // UVLM
  pitch_amplitude_deg: ['Pitch amplitude', 'deg'], plunge_amplitude: ['Plunge amplitude', 'm'],
  reduced_frequency: ['Reduced frequency k'], phase_deg: ['Pitch–plunge phase', 'deg'], ncycles: ['Number of cycles'],
  free_wake: ['Free (force-free) wake'], wake_length: ['Wake truncation length', 'chords'], chord_steps: ['Time steps per TE panel passage'],
  wake_chords: ['Wake length', 'chords'],
  // whirl flutter
  rotor_radius: ['Rotor radius R', 'm'], rotor_rpm: ['Rotor speed (sign = sense of rotation)', 'rpm'],
  rotor_polar_inertia: ['Rotor polar inertia', 'kg m²'], rotor_thrust: ['Trim thrust', 'N'],
  rotor_blades: ['Number of blades'], rotor_chord: ['Blade chord', 'm'], rotor_twist_deg: ['Blade twist', 'deg'],
  collective_deg: ['Fixed collective at 0.75 R', 'deg'], rotor_mass: ['Rotor mass', 'kg'], rotor_inflow: ['Induced inflow model'],
  rotor_root_cutout: ['Blade root cutout', 'r/R'], rotor_lift_slope: ['Section lift slope', '1/rad'],
  rotor_cd0: ['Section profile drag c_d0'], rotor_cl_max: ['Section c_l limit (stall clip)'],
  rotor_n_radial: ['Radial integration points'], rotor_n_azimuth: ['Azimuth stations per revolution'],
  pivot_distance: ['Pivot to hub distance L', 'm'], pylon_pitch_stiffness: ['Pylon pitch stiffness', 'N m/rad'],
  pylon_yaw_stiffness: ['Pylon yaw stiffness', 'N m/rad'], pylon_roll_stiffness: ['Mast roll stiffness', 'N m/rad'],
  pylon_pitch_inertia: ['Pitch inertia about pivot', 'kg m²'], pylon_yaw_inertia: ['Yaw inertia about pivot', 'kg m²'],
  pylon_roll_inertia: ['Roll inertia about pivot', 'kg m²'], pylon_damping: ['Pylon damping ratio', 'ζ'],
  // transient loads / store release
  in_vacuo: ['In vacuo (no aerodynamics)'], load_file: ['Load table file'],
  response_nodes: ['Response nodes', 'node ids'], response_dofs: ['Response components'],
  store_node: ['Attachment node'], store_at: ['Attachment point', 'x, y, z  m'], store_mass: ['Store mass', 'kg'],
  store_cg: ['Store c.g. offset', 'dx, dy, dz  m'], store_inertia: ['Store inertia', 'kg m²'],
  release_time: ['Release time', 's'], store_in_model: ['Store included in the modes'],
  // keys that had only their key made readable ("Rfa max error"): plain names (gui7)
  unsupported_cards: ['Unsupported bulk cards'], nastran_corner_thickness: ['Shell corner thicknesses (T1-T4)'], piston_coefficients: ['Piston-theory coefficients'],
  thickness_section: ['Section thickness'], thickness_alpha: ['Mean incidence of the thickness term', 'deg'],
  thickness_sweep: ['Thickness relation along'], gaf_save: ['Save the GAF tables'], gaf_file: ['Stored GAF table file'],
  gaf_mach_interp: ['GAF Mach interpolation'], qhh_file: ['Nastran QHH matrix file'], qhh_k_list: ['QHH reduced frequencies'],
  gaf_replace_file: ['Own aerodynamic matrices'], gaf_replace_k: ['Reduced frequencies of the matrices'], gaf_replace_mach: ['Mach numbers of the matrices'],
  qhh_mach: ['QHH Mach number'], aero_cache: ['Aerodynamic cache'], aic_correction: ['AIC correction'],
  aic_correction_source: ['AIC correction target'], aic_correction_file: ['AIC correction target file'],
  aic_correction_level: ['AIC correction fit'], aic_correction_min: ['Smallest correction factor'],
  aic_correction_max: ['Largest correction factor'], aic_correction_thickness: ['Thickness of the TSD target'],
  aic_correction_tsd_grid: ['TSD target grid', 'x, y, z points'], aic_correction_unsteady: ['Frequency dependence of the correction'],
  aic_correction_k_list: ['Reduced frequencies of the TSD target'],
  aic_correction_motion: ['Motion of the target loading'], aic_correction_modes: ['Motions that are corrected'],
  matched_alt_range: ['Altitude range of the matched-point search', 'm'], rfa_lag_opt: ['Optimise the RFA lag roots'],
  fsi_omega_alpha: ['Reference pitch frequency ω_α', 'rad/s'], fsi_mass_density: ['Mass per reference volume', 'kg/m³'],
  fsi_b: ['Reference semichord b', 'm'],
  loads_hull_sets: ['Write nodal loads at bending and torsion hull vertices'],
  loads_all_sets: ['Write nodal loads at every component peak'], loads_all_gradients: ['Recover all gust lengths'],
  aero_derivative_area: ['Reference area of the given derivatives', 'm²'], aero_derivative_chord: ['Reference chord of the given derivatives', 'm'],
  aero_derivative_span: ['Reference span of the given derivatives', 'm'], aero_derivative_point: ['Moment point of the given derivatives', 'm'],
  loads_output: ['Write net structural loads'], loads_method: ['Load recovery method'], critical_load_sets: ['Write critical load sets'],
  gust_ncycles: ['Sine gust cycles'], gust_profile_file: ['Gust profile table file'], gust_psd: ['Turbulence spectrum'],
  gust_direction: ['Gust direction'], aero_deck: ['Aero deck (Nastran or ZAERO)'], aero_deck_trim: ['TRIM card id'], aero_deck_flutter: ['FLUTTER card id'],
  nonlinear_residual: ['Add residual (static) vectors'], nonlinear_check_tol: ['Modal-basis check tolerance'],
  nonlinear_scan: ['Stiffness ratio scan', 'start, stop, count'], scan_velocities: ['Speeds of the stiffness scan', 'm/s'],
  rfa: ['Rational function approximation'], rfa_max_error: ['RFA error limit (0 = warn only)'],
  margins_method: ['Margin calculation'], required_gm_db: ['Required gain margin', 'dB'], required_pm_deg: ['Required phase margin', 'deg'],
  loop_cut: ['Loop break points'], statespace_velocities: ['Speeds of the state-space export', 'm/s'],
  response_signal: ['Input added to signal'], response_input: ['Input shape'], response_amplitude: ['Step size'],
  response_table: ['Input table t, u'], ss_file: ['State-space file'],
  rotor_aero: ['Blade section aerodynamics'], rotor_lift_slope_correction: ['Finite-blade lift-slope correction'],
  rotor_compressibility: ['Blade compressibility'], rotor_sound_speed: ['Speed of sound (rotor)', 'm/s'],
  rotor_unsteady: ['Blade lift lag at 1/rev'], whirl_coupling: ['Airframe coupling'], rpm_range: ['Rotor speed sweep', 'rpm'],
  map_scales: ['Mount stiffness map scales'], map_modes: ['Modes scaled by the map'], rotor_mirror_sense: ['Mirrored rotor turns'],
  // flutter uncertainty (Monte Carlo)
  measured_frequencies: ['Measured frequencies'], fe_factors: ['Factors on deck properties'],
  test_modes_file: ['Test modes file'], test_modes_select: ['Test modes to use'], test_length_scale: ['Length unit of the test file', 'm'],
  test_rotate: ['Rotate the test geometry'], test_translate: ['Shift the test geometry', 'm'], test_max_distance: ['Largest distance to the model', 'm'],
  min_mac: ['Smallest MAC of a pair'], update_parameters: ['Parameters to fit'], update_max_change: ['Largest change of a parameter (fraction)'],
  update_mac_weight: ['Weight of the mode shapes'], update_regularization: ['Hold on to the start values'],
  uq_samples: ['Number of random samples'], uq_seed: ['Random seed'],
  uq_stiffness_cov: ['Stiffness scatter (fraction, whole structure)'], uq_frequency_cov: ['Frequency scatter (fraction, each mode)'],
  // ASE controller synthesis
  synthesis_method: ['Design method'], synthesis_q: ['Weight on the sensor signals'], synthesis_r: ['Weight on the control command'],
  synthesis_gamma: ['H-infinity level γ'], synthesis_process_noise: ['Actuator disturbance (LQG)'], synthesis_measurement_noise: ['Sensor noise (LQG)'],
};
// Choices of a str key come from /api/models (choices + choice_info, one source with the validators); this table
// stays empty unless a key has no choices there. Deprecated names map to their successor.
export const KEY_CHOICES = {};
export const KEY_ALIASES = { rotor_aero: { ribner: 'theodorsen_lag' }, spline: { tps: 'ips', rbf: 'ips' } };
/** Label of a key: the table entry, else the key made readable (never the raw key with underscores). */
const SPEC_LABELS = {};
/** The spec entry of a key (type, choices), for messages that write a value (hint_words.js). */
const SPEC_KEYS = {};
export const keySpec = (key) => SPEC_KEYS[key];
export const keyKnown = (key) => !!(LABELS[key] || SPEC_KEYS[key]);
/** Units read from the spec descriptions ("Pylon mass [kg]") for keys the table gives no unit. */
const SPEC_UNITS = {};
function specUnit(k) {
  const d = String(k.desc || '');
  if (!['float', 'int', 'list', 'floats'].includes(k.type) || k.columns || /\bpairs?\b|\btriples?\b/i.test(d)) return '';
  const u = [...new Set([...d.matchAll(/\[([^\]]*)\]/g)].map((m) => m[1].trim()))];
  if (u.length !== 1 || !/^(1\/)?(kg|N|m|mm|s|Hz|Pa|rad|deg|K|W|%)([ /*^][ \w/^²³-]*)?$/.test(u[0]) || u[0].length > 11) return '';
  return u[0].replace(/\^2/g, '²').replace(/\^3/g, '³');
}
/** Labels /api/models gives (spec): used for keys this table has no entry for. */
export function setSpecLabels(models) {
  for (const r of Object.values((models && models.routes) || {})) for (const g of r.groups || []) for (const k of g.keys || []) {
    if (k.label) SPEC_LABELS[k.key] = k.label;
    SPEC_KEYS[k.key] = k;
    const u = specUnit(k);
    if (u) SPEC_UNITS[k.key] = u;
  }
  // checker messages name fields by the spec label ("needs the Structure file"): where the forms call the field
  // otherwise ("Model file"), the message says the form's label (several-word labels, exact case only)
  const swap = {};
  for (const [key, lab] of Object.entries(SPEC_LABELS)) {
    const mine = LABELS[key] && LABELS[key][0];
    if (mine && mine !== lab && /\s/.test(lab) && !/[()]/.test(lab)) swap[lab] = mine;
  }
  const alts = Object.keys(swap).sort((a, b) => b.length - a.length).map((s) => s.replace(/[.*+?^${}|[\]\\]/g, '\\$&'));
  // a label already in quotes is one name: swapped as a whole or left, never quoted twice inside
  SPEC_SWAP = alts.length ? { re: new RegExp(`“[^“”]*”|\\b(${alts.join('|')})\\b`, 'g'), to: swap } : null;
  // "trim/control needs ..." names a method by its model/mode: the method's name on the Job step says it
  for (const t of (models && models.tasks) || []) for (const m of t.methods || []) {
    const n = METHOD_NAME[`${m.model}:${m.mode}`];
    if (n || m.label) METHOD_WORDS[`${m.model}/${m.mode}`] = n ? n[0] : m.specLabel || m.label;
  }
}
let SPEC_SWAP = null;
const METHOD_WORDS = {};
/** Structure codes in messages -> the Structure step's names (model_tab's STRUCT_TEXT, set once at load). */
const STRUCT_WORDS = {};
export function setStructWords(map) { Object.assign(STRUCT_WORDS, map || {}); }
export const structWord = (code) => (STRUCT_WORDS[code] ? String(STRUCT_WORDS[code]).replace(/\s*\(.*$/, '') : '');
export function keyLabel(key) {
  const e = LABELS[key];
  if (e) return e[0];
  if (SPEC_LABELS[key]) return SPEC_LABELS[key];
  // an indexed key ("control1") is the N-th row of its list: "Control surface 1", not "Control1"
  const ix = /^([a-z_]+?)(\d+)$/.exec(String(key));
  if (ix && IDX_WORDS[ix[1]]) { const w = `${IDX_WORDS[ix[1]]} ${ix[2]}`; return w[0].toUpperCase() + w.slice(1); }
  const s = String(key).replace(/_/g, ' ').trim();
  return s ? s[0].toUpperCase() + s.slice(1) : String(key);
}
export const keyUnit = (key) => (LABELS[key] || [])[1] || SPEC_UNITS[key] || '';

/** Indexed keys a message may name ("twist1", "control2"): what the N-th item is called in the forms. */
const IDX_WORDS = { surface: 'surface', control: 'control surface', station: 'load station', nonlinear: 'nonlinear element',
  incidence: 'incidence of surface', twist: 'twist of surface', twist_axis: 'twist axis of surface', airfoil: 'camber line of surface',
  sensor: 'sensor', actuator: 'actuator', command: 'control command', store: 'store', rotor: 'rotor', applied_force: 'applied force', effector: 'force effector', aero_derivative: 'given derivative',
  control_schedule: 'control schedule', flight_case: 'flight case', load: 'load', element: 'control-law element', schedule: 'gain schedule',
  asym_mass: 'store on one side', variation: 'variation', body: 'body' };
/** One-word keys that are not English words ("nchord"): replaced like the keys with an underscore. */
const KEY_ABBR = new Set(['bref', 'cd0', 'dt', 'fg', 'kmax', 'nchord', 'ncycles', 'nelem', 'nk', 'nlag', 'nmodes', 'nspan', 'zmo']);
/** A checker or solver message in the words of the forms: each config key it names ("lift_mass", "plate_tip_le",
 *  "twist1") becomes the field's label. Only keys with an underscore or an item number are replaced, so plain words
 *  ("symmetry", "model") stay; paths and dotted result names are left alone. `item(base, n)` may name the N-th item
 *  ("wing" for surface 1). The raw text stays in the tooltip / "Config keys" line of each caller. */
export function msgWords(text, item = null) {
  // "<key> <value> needs <key>" names two one-word keys ("sweep altitude needs altitudes ..."): both become labels
  const lab = (t) => !!(LABELS[t] || SPEC_LABELS[t]);
  text = String(text ?? '');
  if (SPEC_SWAP) text = text.replace(SPEC_SWAP.re, (m) => {
    if (m[0] !== '“') return `“${SPEC_SWAP.to[m]}”`;
    const to = SPEC_SWAP.to[m.slice(1, -1)];
    return to ? `“${to}”` : m;
  });
  text = text.replace(/(^|[^\w/.])([a-z]+\/[a-z_]+)(?![\w/])/g, (m, pre, rm) => (METHOD_WORDS[rm] ? `${pre}“${METHOD_WORDS[rm]}”` : m));
  // the control line's own fields ("name, surface, hinge, eta0, eta1") are the Control inspector's rows
  text = text.replace(/\bname, surface(?:_name)?, hinge, eta0, eta1\b/g, 'its name, surface, hinge line and span start / end');
  text = text.replace(/\beta0, eta1 = /g, 'span start / end = ');
  // the nonlinear element's location in config grammar: the row editor's words ("Control hinge", "Grid node" ...)
  text = text.replace(/\bcontrol=NAME, node=ID comp=N, or celas=EID(?: \(got ([a-z, ]+)\))?/g, (m, got) =>
    `a control hinge, a grid node with its DOF, or a CELAS element id${got ? ` (now ${got.replace(/celas/, 'CELAS id').replace(/, /g, ' and ')})` : ''}`);
  // a released store in config grammar: the Stores rows of the Loads and flight step
  text = text.replace(/\bstoreN node=ID mass=m \[cg=dx,dy,dz\] \[inertia=\.\.\.\] \[t_release=T\]/g,
    'a row under Stores (its node and mass; c.g. offset, inertia and release time optional)');
  // "The structure (goland_ctrl) is ...": the structure's name on the Structure step
  text = text.replace(/\b([Tt]he structure) \(([a-z][a-z0-9_]*)\)/g, (m, the, code) => {
    const w = STRUCT_WORDS[code] && String(STRUCT_WORDS[code]).replace(/\s*\(.*$/, '');   // "Beam", not "Beam (elastic axis and CG line)"
    return w ? `${the} (${w})` : m;
  });
  // "the “Model type” 'goland' has no rigid-body modes": the model as the Structure step names it
  text = text.replace(/(“Model type”) '([a-z][a-z0-9_]*)'/g, (m, l, code) => {
    const w = STRUCT_WORDS[code] && String(STRUCT_WORDS[code]).replace(/\s*\(.*$/, '');
    return w ? `${l} (${w})` : m;
  });
  // "The nastran structure model needs ...":the format code is not a word of the forms (the File format select says it)
  text = text.replace(/\bThe [a-z][a-z0-9_]* structure model needs\b/g, 'This structure model needs');
  // "mode harmonic needs ...": the method of the Job step, not its config value
  text = text.replace(/(^|[.;:]\s+)mode (?!selection\b)[a-z_]+ (needs|requires)\b/g, (m, pre, verb) => `${pre}This method ${verb}`);
  text = text.replace(/(^|[^\w/\.:'"-])([a-z]+) ([\w.+-]+) (needs|requires) ([a-z]+)\b/g,
    (m, pre, a, v, verb, b) => (lab(a) && lab(b) ? `${pre}${keyLabel(a)} “${v}” ${verb} “${keyLabel(b)}”` : m));
  return String(text).replace(/(^|[^\w/\.:'"-])([a-z][a-z0-9]*(?:_[a-z0-9]+)*)(?=$|[^\w/\.]|\.(?:\s|$))/g, (m, pre, tok) => {
    const ix = /^([a-z]+(?:_[a-z]+)*?)(\d+)$/.exec(tok);
    if (ix && IDX_WORDS[ix[1]]) {
      const nm = item && item(ix[1], Number(ix[2]));
      return `${pre}${IDX_WORDS[ix[1]]} ${nm ? `“${nm}”` : ix[2]}`;
    }
    if (!(tok.includes('_') || KEY_ABBR.has(tok)) || !(LABELS[tok] || SPEC_LABELS[tok])) return m;
    return `${pre}“${keyLabel(tok)}”`;
  });
}

/** The unit column of a form row holds a short physical unit only ("m/s", "deg", "kg/m³"); a format hint
 *  ("x, y, z  m", "name, t (m), ...") goes to the empty field's placeholder instead. → { unit, format } */
export function unitSplit(u) {
  const s = String(u || '').trim();
  if (!s) return { unit: '', format: '' };
  const two = s.split(/\s{2,}/);                                     // "x, y, z  m": format, then the unit
  if (two.length === 2 && two[1].length <= 7) return { unit: two[1], format: two[0] };
  const uf = /^([^\s,:|]{1,7}):\s+(.+)$/.exec(s);                     // "m/s: from, to, count": the unit, then the format
  if (uf) return { unit: uf[1], format: uf[2] };
  if (s.length <= 7 && !/[,|]/.test(s)) return { unit: s, format: '' };
  return { unit: '', format: s };
}

/** What an optional key without a fixed default does when it is left empty ("auto: ..." placeholder). Keys whose
 *  description says "(default ...)" are read from it; these have the effective value only in the physics text. */
export const AUTO_DEFAULT = {
  tsd_reynolds: 'no viscosity', tsd_reynolds_length: 'root chord', tsd_transition: '0.05', tsd_static_q: 'rigid shape', tsd_mean_file: 'computed by TSD', tsd_mean_grid: 'not PLOT3D', tsd_mean_axes: 'x y z', tsd_mean_scale: '1', tsd_mean_shift: '0, 0, 0',
  tsd_pitch_k: 'no oscillation', rpm_range: 'no rotor speed sweep', tsd_far_growth: 'point counts as given', response_amplitude: '0.01745 (1 deg)', speed_of_sound: 'from the altitude or density',
  elastica_ei: 'rigid wing', elastica_gj: 'bending only', elastica_duration: 'static shape only', elastica_steps: '100', elastica_damping: '0', elastica_lag: '0',
  vn_mass: 'mass of the structure model', vn_wing_area: 'modelled wing, both sides', vn_chord: 'wing area / span', vn_cl_min: '-0.6 × max',
  vn_lift_slope: 'flexible slope at V_C', vn_nz_max: '2.5 to 3.8 by weight', vn_nz_min: '-1', vn_vd: '1.25 × V_C', vn_altitudes: 'altitude, else 0',
  vn_gust_vc: '15.24 m/s, less above 6096 m', vn_gust_vd: '7.62 m/s, less above 6096 m', matched_loads: 'every station load',
  gust_velocity: 'the CS-25 design gust velocity of each gradient',
  qhh_mach: 'the Mach number of the case', fsi_b: 'the reference semi-chord (Aero panels)',
  x_ref: 'quarter of the mean chord', velocity: 'none (coefficients only)', density: 'from the altitude',
  altitude: 'sea level', atmosphere_file: 'standard atmosphere', alphas: 'no sweep', deflections: 'none', airfoil: 'flat plate', cd0: '0',
  weak_crossing_g: 'off', hinge_dof: 'none (rigid hinges)', sweep: 'speed', design_speed: 'no margin check',
  modes_select: 'all modes', modes_omit: 'none', zmo: 'the alleviation factor is used as given', gust_weights: 'the alleviation factor above is used',
  turbulence_intensity: 'CS-25 U_σ table', control: 'first control surface', trim_free: 'control',
  reduced_frequency: 'required for harmonic',
  synthesis_q: '1 for every sensor', synthesis_r: '1 for every actuator', synthesis_gamma: '1.05 × the best reachable level',
  synthesis_process_noise: '1', synthesis_measurement_noise: '1e-4',
  mass_matrix_name: 'MGG / MGH', measured_frequencies: 'computed frequencies', fe_factors: 'the deck as it is', test_modes_select: 'all modes of the file',
  test_length_scale: 'the unit written in the file, else metres', test_rotate: 'no rotation', test_translate: 'no shift', test_max_distance: 'no limit, only a warning',
  wake_length: 'whole run', loads_output: 'off', critical_load_sets: 'off', gust_profile_file: 'none',
  loads_method: 'force summation',                                        // loads_spec "(default fsm)"
  gust_x0: 'most upstream point of the model', gust_shape: '1-cos', gust_ncycles: '1 (sine only)',                    // gust_shapes.gust_profile defaults
  sensors: 'built-in model default', feedback_gains: 'open loop', actuator: 'none (ideal)', command_table: 'none',
  rigid_body_shapes: 'exact rigid-body motion',                           // builder.py v.get("rigid_body_shapes", "ideal")
  lco_harmonics: '1, or 7 with several elements, a preload or an angle of attack',      // nonlinear_spec.lco_harmonics
  scan_velocities: 'the velocity sweep, or 0.2 to 3 × the velocity', elastica_polar: 'no correction (attached flow)', elastica_alpha_cl: 'no correction (attached flow)',
  initial_deflection_deg: '3 × the freeplay half-gap δ0',                   // ext_routes: 3.0 * d0; specs "(default 3 delta0)"
  // builder.k_values: 0 plus nk-1 log-spaced up to kmax; specs mode_symmetry "auto (default)"; qhh_k_list only with qhh_file
  k_list: '0, then log-spaced up to Max reduced frequency (Reduced-frequency points in all)', mode_symmetry: 'matching parity', qhh_k_list: 'only with a QHH file', gaf_replace_mach: 'the Mach number of the run',
};

/** Yes/no keys whose default the payload does not carry (no RouteSpec default; the code's v.get(key, default)):
 *  shown as "(default: yes/no)" instead of "(not set)". To move to the spec defaults (reported, solver side). */
export const BOOL_DEFAULT = {
  output_json: 'false', flexible: 'true', body_auto: 'true', participation: 'true', experimental_frequencies: 'false',
  rfa_lag_opt: 'false', rigid_modes: 'false',
  // read as "is True" / v.get(key) in specs.py, builder.py, flutter_ext.py, runner.py: off unless set
  allow_negative_damping: 'false', align_controls: 'false', sensitivity: 'false', loads_output: 'false',
  recombine: 'false', grid_force_balance: 'false', loads_hull_sets: 'false', loads_all_sets: 'false', loads_all_gradients: 'false',
  tsd_panel_loads: 'false', tsd_interaction: 'false', tsd_edge_quadrature: 'false', tsd_conservative_thickness: 'false',
  tsd_pitch_reuse_lu: 'false', refine_matched_mach: 'false', section_flap: 'true',
  store_in_model: 'true',   // transient_spec.EJECT_DEFAULTS (applied by the route, not a RouteSpec default)
};

/** Tick-list entries in words (flaap.io.export FORMATS): [shown text, tooltip]; the code stays in the case. */
export const LIST_WORDS = {
  export: {
    vtk: ['ParaView / VisIt (.vtk)', 'Panels, mode shapes, pressures and animation frames as legacy VTK grids'],
    tecplot: ['Tecplot (.dat)', 'The same as ASCII Tecplot zones, one per mode / frequency / frame'],
    unv: ['Universal file (.unv)', 'The same as I-DEAS universal files for Femap, Patran, Simcenter and test systems'],
    op4: ['Nastran matrices (.op4)', 'Generalized mass, stiffness, damping and Q(k) as OUTPUT4 ASCII'],
    mat: ['MATLAB (.mat)', 'Matrices, modal data, V-g-f tables, RFA and state-space model where built'],
    npz: ['NumPy (.npz)', 'The same matrices as a NumPy archive'],
    nastran_aero: ['Nastran SOL 145 aero cards', 'CAERO1, PAERO1, SPLINE, AERO, MKAERO1, FLUTTER cards of this panel model'],
    all: ['All of these', 'Every format above that this analysis produces data for'],
  },
};
/** Select options in words (P12 / P16): key -> value -> shown text. The values and their one-line descriptions come
 *  from /api/models (choices / choice_info); this table only names them. A value missing here is shown capitalised. */
export const OPTION_WORDS = {
  aero_method: { auto: 'Automatic (from the model and Mach)', dlm: 'Doublet lattice (DLM), subsonic', zona6: 'Wing-body panels (ZONA6), subsonic',
    tsd: 'Transonic small disturbance (TSD)', uvlm: 'Unsteady vortex lattice (UVLM)', machbox: 'Mach box, supersonic',
    piston: 'Piston theory, high supersonic', sonic: 'Sonic panels, Mach 1 exactly', zona7: 'Supersonic panels (ZONA7)' },
  mode_symmetry: { auto: 'Match the symmetry', sym: 'Symmetric modes only', anti: 'Antisymmetric modes only', all: 'All modes' },
  damping_type: { g: 'Structural damping g', zeta: 'Viscous damping ratio ζ' },
  sweep: { speed: 'Speed', altitude: 'Altitude (fixed Mach)', mach: 'Mach (matched altitude)', pairs: 'Speed / density pairs' },
  spline: { auto: 'Automatic (from the structure)', ips: 'Infinite-plate spline', fps: 'Finite-plate spline', tps: 'Thin-plate spline', rbf: 'Radial basis functions',
    beam: 'Beam spline (stick model)', legacy: 'Four-corner (original program)', volume: '3-D volume spline' },
  spline_parts: { separate: 'Own spline per part', joined: 'One spline over the hinge' },
  spline_scope: { global: 'One spline for all surfaces', surface: 'One spline per surface' },
  gaf_mach_interp: { none: 'Stored Mach only', linear: 'Linear in Mach' },
  aic_correction: { none: 'None', pressure: 'Scale the pressures', downwash: 'Scale the downwash', additive: 'Add the steady increment' },
  aic_correction_level: { box: 'Per panel', strip: 'Per strip' },
  aic_correction_source: { file: 'From a file', tsd: 'From a TSD steady solution' },
  aic_correction_unsteady: { none: 'Steady factors', linear: 'Fitted to an unsteady target' },
  checked_direction: { nose_up: 'Nose up (pull-up)', nose_down: 'Nose down (push-over)', both: 'Both' },
  control_hinge_axis: { streamwise: 'Streamwise', hinge: 'About the hinge line' },
  effectiveness_output: { roll: 'Rolling moment', lift: 'Lift', pitch: 'Pitching moment' },
  element: { tet10: '10-node tetrahedra', tet4: '4-node tetrahedra' },
  gust_psd: { vonkarman: 'Von Kármán', dryden: 'Dryden', table: 'From a table', deck: 'From the Nastran aero deck' },
  gust_psd_interp: { linear: 'Straight lines', loglog: 'Straight lines, log–log' },
  margins_method: { rfa: 'State space (rational fit)', direct: 'Frequency response (tabulated forces)' },
  maneuver_method: { rfa: 'Time domain (rational fit)', direct: 'Frequency domain (tabulated forces)' },
  gust_method: { rfa: 'Time domain (rational fit)', direct: 'Frequency domain (tabulated forces)' },
  turbulence_method: { auto: 'Automatic', rfa: 'Rational fit', direct: 'Tabulated forces' },
  gaf_interp: { cubic: 'Cubic spline', linear: 'Linear' },
  tsd_coefficients: { classic: 'Classic', ames: 'NASA Ames', nlr: 'NLR' },
  tsd_flux_scheme: { murman: 'Murman–Cole', eo: 'Engquist–Osher' },
  nastran_laminate_shear: { energy: 'Shear energy (as Nastran)', parabolic: 'Parabolic shear stress', mean: 'Mean stiffness × 5/6' },
  align_wakes: { auto: 'Automatic', yes: 'Always', no: 'Keep my divisions' },
  body_caps: { auto: 'Automatic', yes: 'Close blunt ends', no: 'Leave ends open' },
  body_wake: { none: 'None', tube: 'Wake tube' },
  body_method: { zona6: 'Potential flow', slender: 'Slender-body theory' },
  body_thickness: { off: 'Off (linear theory)', shock_expansion: 'Shock-expansion method' },
  body_carry: { none: 'None', auto: 'Add inside the body' },
  pair_type: { density: 'Speed and density', altitude: 'Speed and altitude' },
  trim_objective: { deflection: 'Control angles', induced_drag: 'Induced drag', pressure_drag: 'Pressure drag' },
  trim_drag: { none: 'Given drag only', pressure: 'Add the pressure drag', induced: 'Add the induced drag' },
  survey_source: { vn: 'V-n diagram corners', cases: 'Flight case rows', both: 'Flight case rows and V-n diagram' },
  survey_mach: { flight: 'From each speed and altitude', fixed: 'Same for all cases' },
  freeplay_dof: { beta: 'Flap hinge', alpha: 'Pitch spring' },
  rotor_flap: { rigid: 'Rigid blades', hinged: 'Flap hinges', gimballed: 'Gimballed hub' },
  gust_shape: { '1-cos': '1 − cos', sharp: 'Sharp-edged', ramp: 'Ramp', sine: 'Sine', table: 'From a file' },
  loads_method: { fsm: 'Force summation', mdm: 'Mode displacement', mam: 'Mode acceleration', all: 'All three' },
  material: { aluminum: 'Aluminium', steel: 'Steel', titanium: 'Titanium', cfrp_quasi: 'CFRP, quasi-isotropic', custom: 'Custom (give E, ν, ρ)' },
  fe_type: { shell: 'Shells on the mid-surface', solid: 'Solid tetrahedra' },
  mesh_dim: { 2: 'Surface (shells)', 3: 'Volume (solids)' },
  mesh_order: { 1: 'Linear', 2: 'Quadratic' },
  nastran_corner_thickness: { mean: 'Mean of the corners', interp: 'Interpolated' },
  nastran_dampers: { include: 'Included', ignore: 'Left out' },
  nastran_reduction: { none: 'Full model', guyan: 'ASET / OMIT set (Guyan)' },
  nonlinear_residual: { auto: 'Automatic', true: 'Yes', false: 'No' },
  nonlinearity: { freeplay: 'Freeplay', bilinear: 'Bilinear stiffness', preloaded: 'Preloaded freeplay' },
  op2_backend: { auto: 'Automatic', native: 'Built-in reader', pynastran: 'pyNastran' },
  piston_coefficients: { piston: 'Classical piston theory', van_dyke: 'Van Dyke', van_dyke_sweep: 'Van Dyke with sweep' },
  response_input: { step: 'Step', table: 'From a table' },
  rfa: { roger: 'Roger', minstate: 'Minimum state' },
  rigid_body_shapes: { ideal: 'Exact rigid-body motion', modes: 'From the imported modes' },
  rotor_aero: { blade_element: 'Blade element', houbolt_reed: 'Houbolt–Reed', theodorsen_lag: 'Theodorsen lag' },
  rotor_compressibility: { none: 'Incompressible', prandtl_glauert: 'Prandtl–Glauert' },
  rotor_inflow: { momentum: 'Momentum theory', frozen: 'Frozen at trim', none: 'None' },
  rotor_mirror_sense: { opposite: 'Opposite sense', same: 'Same sense' },
  rotor_unsteady: { quasi_steady: 'Quasi-steady', theodorsen: 'Theodorsen', theodorsen_phase: 'Theodorsen phase only' },
  sensitivity_fd: { newton: 'Re-solved flutter point', sweep: 'Re-run of the sweep (slow)', none: 'No check' },
  struct_mirror: { none: 'None', x: 'About x', y: 'About y', z: 'About z' },
  thickness_sweep: { normal: 'Normal to the sweep line', streamwise: 'Streamwise' },
  units: { si: 'SI (m, kg, s)', mm_tonne_s: 'mm, t, s', mm_kg_s: 'mm, kg, s', cm_g_s: 'cm, g, s', in_lbf_s: 'in, lbf, s', ft_slug_s: 'ft, slug, s' },
  unsupported_cards: { error: 'Stop', ignore: 'Ignore and warn' },
  unv_cs_matrix: { rows: 'Rows are the axes', columns: 'Columns are the axes' },
  whirl_coupling: { full: 'Full coupling', rotor_aero_only: 'Rotor aerodynamics only', wing_aero_only: 'Wing aerodynamics only', compare: 'All three compared' },
  symmetry: { none: 'Full model', symmetric: 'Symmetric half model', antisymmetric: 'Antisymmetric half model' },
  gust_direction: { vertical: 'Vertical', lateral: 'Lateral' },
  synthesis_method: { lqr: 'LQR (state feedback)', lqg: 'LQG (LQR + state estimator)', hinf: 'H-infinity (worst-case disturbance)' },
};
/** The built-in plants' sensors (ext_routes._ase_model): [shown text, unit, tooltip]. */
export const SENSOR_WORDS = {
  pitch: ['Pitch', 'rad', 'Pitch angle at the elastic axis, nose up'],
  pitch_rate: ['Pitch rate', 'rad/s', 'Rate of the pitch angle, nose up'],
  plunge: ['Plunge', 'm', 'Plunge at the elastic axis, positive up'],
  plunge_rate: ['Plunge rate', 'm/s', 'Rate of the plunge, positive up'],
  root_bending: ['Root bending moment', 'N·m', 'Bending moment Mx at the wing root station (beam loads by the force summation)'],
  tip_accel: ['Tip acceleration', 'm/s²', 'Vertical acceleration at 95 % span on the elastic axis, positive up'],
};

/** The same, where the empty field means something else in one route (nonlinear_routes: freeplay on a builder
 *  structure; the built-in plants show their own defaults). */
export const ROUTE_AUTO = {
  freeplay: { t_end: '8 s', dt: '1/40 of the highest mode period' },
  uvlm: { dt: 'trailing-edge panel length / (velocity × steps per passage)' },
  // vlm_routes._unsteady: the run length when Simulation end time is empty
  'uvlm:harmonic': { t_end: 'Number of cycles × motion period' }, 'uvlm:impulsive': { t_end: '20 mean chords travelled' },
  // P26: the "none (coefficients only)" of the static aero load case read as if the map had no speed.
  // runner._trim_control: the deformed-wing case at the middle sweep speed, amplitude_deg 5;
  // whirl_routes: rotor numbers reported at the flutter speed found, else the last sweep speed
  'trim:control': { velocity: 'middle speed of the sweep (deformed-wing case)', amplitude_deg: '5 deg',
    velocities: '10 to 300 m/s, 146 points' },                            // builder.velocity_range default
  whirl: { velocity: 'the whirl-flutter speed found, else the last sweep speed (where rotor numbers are reported)' },
  // P31: transient_spec CFG-TRANS-001 refuses an empty speed unless the run is in vacuo
  // ase_routes.route: the middle speed of the sweep, for every mode that works at one speed
  ase: { velocity: 'the middle speed of the velocity sweep' },
  transient: { velocity: 'not set (needed unless the run is in vacuo, without aerodynamics)' },
};
/** ROUTE_AUTO for "route:mode", then "route". */
export const routeAuto = (model, mode, key) => {
  const m = String(model || '').toLowerCase();
  return (ROUTE_AUTO[`${m}:${String(mode || '').toLowerCase()}`] || {})[key] ?? (ROUTE_AUTO[m] || {})[key];
};

/** "(default ...)" read from a spec description: '1.15' for a number, otherwise a short text; '' when none. */
export function descDefault(desc) {
  const m = /\bdefault(?:s|ed)?\s*[:=]?\s*([^;)]*)/i.exec(String(desc || ''));
  if (!m) return '';
  // "min(a / 20, b / 50)" is a rule, not a word followed by a remark
  const mm = /\bdefault(?:s|ed)?\s*[:=]?\s*(min|max)\(([^()]+)\)/i.exec(String(desc));
  if (mm) return `the ${mm[1].toLowerCase() === 'min' ? 'smallest' : 'largest'} of ${mm[2].replace(/\s+/g, ' ').trim()}`;
  let t = m[1].replace(/\s+/g, ' ').trim().replace(/[,.:]$/, '');
  if (!t || /^(none|true|false)$/i.test(t)) return t;
  // the text stops at the first ")": a bracket opened inside it is left out whole (the form shows a long text in its
  // own line under the field, never cut in the middle)
  if ((t.match(/\(/g) || []).length > (t.match(/\)/g) || []).length) t = t.slice(0, t.lastIndexOf('(')).trim();
  return t;
}

// words that carry no information when comparing a helper with its label
const FILLER = new Set(['the', 'a', 'an', 'of', 'in', 'at', 'on', 'for', 'and', 'or', 'to', 'from', 'by', 'with', 'is', 'are', 'be',
  'this', 'that', 'its', 'start', 'stop', 'count', 'points', 'value', 'values', 'per', 'each', 'one', 'used', 'analysis', 'number']);
const words = (s) => String(s).toLowerCase().replace(/[‐-―-]/g, '').replace(/[^a-z0-9α-ωσδζ²]+/g, ' ').split(' ')
  .filter((w) => w && !FILLER.has(w));

/** First sentence / clause of a description, never cut after an abbreviation or inside brackets. */
export function firstClause(d) {
  const t = String(d || '').replace(/\s+/g, ' ').trim();
  const parts = t.split(/(?<=[.;])\s/);
  let first = parts.shift() || '';
  const open = (s) => (s.match(/[([]/g) || []).length > (s.match(/[)\]]/g) || []).length;
  while (parts.length && (open(first) || /\b(incl|e\.g|i\.e|approx|vs|cf|resp|min|max|no)\.$/i.test(first))) first += ' ' + parts.shift();
  return first.replace(/[;.]$/, '');
}

export const HELP_MAX = 44;      // longest helper shown under a field = one line of the side panel; a longer text goes behind its "?"

/** One-line helper of a form row from its spec description, or '' when it adds nothing to the label and unit.
 *  Drops a leading "<mode or group>: " prefix ("section: ", "eject: ", "trim static: ", "gmsh: ") and, when the
 *  row shows a unit, the "[unit]" brackets. Defaults, conventions and "what happens when empty" stay.
 *  A helper is a complete short clause or nothing: when the first clause is longer than HELP_MAX the bracketed
 *  asides are dropped, and if it is still too long no helper is shown (the row tooltip has the full text).
 *
 *  Result { line, more }: that one-line helper and, when the description says more than the line can (a clause
 *  longer than HELP_MAX), the full description for the field's "?" disclosure. Redundant helpers give neither. */
export function helpSplit(desc, key, label = keyLabel(key), unit = keyUnit(key)) {
  let t = firstClause(desc);
  const m = t.match(/^([^:[(]{1,60}):\s+(\S.*)$/);
  if (m && !/\d$/.test(m[1])) t = m[2];
  if (unit) t = t.replace(/\s*\[[^\]]*\]/g, '');
  const tidy = (x) => x.replace(/\s+/g, ' ').replace(/\s+([,;)])/g, '$1').replace(/\(\s*\)/g, '').replace(/[,;:]$/, '').trim();
  t = tidy(t);
  const full0 = String(desc || '').replace(/\s+/g, ' ').trim();
  const longer = full0.replace(/[.;]\s*$/, '').length > t.length + 2;     // text beyond the first clause
  // the "?" text in field words: no leading "<key or mode>: " context, config keys named by their labels
  const full = (() => {
    const p = full0.match(/^([^:[(]{1,60}):\s+(\S.*)$/);
    const s = p && !/\d$/.test(p[1]) ? p[2] : full0;
    const w = msgWords(s);                      // keys to labels first: a capitalised key ("Rigid_body_axes") is no key
    return w[0] ? w[0].toUpperCase() + w.slice(1) : w;
  })();
  if (t.length > HELP_MAX) {
    let prev;
    do { prev = t; t = tidy(t.replace(/\s*\([^()]*\)/g, '').replace(/\s*\[[^\][]*\]/g, '')); } while (t !== prev);
    if (t.length > HELP_MAX) return { line: '', more: full };
  }
  if (!t) return { line: '', more: '' };
  if (!/default|=|\d/i.test(t)) {
    const have = new Set([...words(label), ...words(unit), ...words(String(key).replace(/_/g, ' '))]);
    const extra = words(t).filter((w) => !have.has(w) && !have.has(w.replace(/s$/, '')) && !have.has(w + 's'));
    if (extra.length <= 1) return { line: '', more: longer && full.length > 90 ? full : '' };
  }
  const tw = msgWords(t);                       // the line in field words too (a key it opens with becomes its label)
  return { line: tw[0].toUpperCase() + tw.slice(1), more: longer && full.length > 90 ? full : '' };
}

// ---------------------------------------------------------------- Job page wording (cards and method rows)
// One-line card text per task and one-line purpose per method ("model:mode"). The long texts of specs.TASKS and
// specs.ROUTES stay in the tooltips; a task or method added to the specs without an entry here falls back to them.
export const TASK_CARD = {
  modal: ['Modal', 'Frequencies, mode shapes, deck static loads'],
  flutter: ['Flutter', 'Flutter speed, V-g, LCO, scatter'],
  aero: ['Static aero', 'Steady loads, derivatives'],
  heating: ['Aerodynamic heating', 'Heat flux, wall temperature'],
  gust: ['Gust', 'Discrete, turbulence, worst gust'],
  trim: ['Trim', 'Trim, load survey, divergence, reversal'],
  maneuver: ['Maneuver', 'Pitch and control response'],
  ase: ['ASE', 'Flutter suppression, controller design'],
  whirl: ['Whirl flutter', 'Propeller / rotor on a pylon'],
  transient: ['Transient loads', 'Applied forces, store ejection'],
  unsteady: ['Unsteady aero', 'GAF table, indicial response'],
};
// Method names shown everywhere in Studio (Job rows, case list, run list, analysis head, run titles): plain words,
// same pattern for every task. The spec label (specs.TASKS) stays in the row tooltip as `specLabel`.
// [name, short name inside its group on the Job page (optional)]
export const METHOD_NAME = {
  'modal:analysis': ['Modal analysis'],
  'modal:correlation': ['Comparison with a vibration test (GVT)', 'Compare with the test'],
  'modal:update': ['Model fit to a vibration test (GVT)', 'Fit the model to the test'],
  'modal:static': ['Static solution of the deck loads', 'Static solution of the deck loads'],
  'flutter:pk': ['PK method'],
  'flutter:k': ['K method (V-g)'],
  'flutter:p': ['p method (state space)'],
  'flutter:g': ['g method'],
  'flutter:all': ['PK, K and p compared'],
  'flutter:uq': ['Uncertainty (Monte Carlo)', 'Uncertainty (Monte Carlo)'],
  'tsd:flutter': ['TSD transonic + PK', 'TSD + PK'],
  'uvlm:flutter': ['UVLM + PK', 'UVLM + PK'],
  'freeplay:describing_function': ['Freeplay LCO, amplitude over the speed', 'Describing function / harmonic balance'],
  'freeplay:time': ['Freeplay LCO, time marching', 'Time marching'],
  'freeplay:bifurcation': ['Freeplay LCO, bifurcation sweep', 'Bifurcation sweep'],
  'aero:steady': ['VLM load case'],
  'aero:heating': ['Aerodynamic heating'],
  'uvlm:steady': ['VLM incidence sweep'],
  'tsd:steady': ['TSD transonic flow'],
  'gust:discrete': ['Discrete gust'],
  'gust:continuous': ['Continuous turbulence'],
  'gust:matched_filter': ['Worst gust of each load (matched filter)', 'Worst gust of each load'],
  'uvlm:gust': ['UVLM gust, rigid wing'],
  'trim:static': ['Free-aircraft trim'],
  'trim:survey': ['Load survey (V-n diagram, critical cases)', 'Load survey'],
  'trim:derivatives': ['Stability and control derivatives', 'Derivatives'],
  'trim:divergence': ['Divergence'],
  'trim:control': ['Control effectiveness'],
  'trim:loads': ['Nodal loads of a load case', 'Nodal loads'],
  'maneuver:checked': ['Checked pitch maneuver'],
  'maneuver:abrupt': ['Abrupt control step'],
  'maneuver:command': ['Commanded control history'],
  'ase:flutter_suppression': ['Flutter suppression (p method)', 'Flutter suppression'],
  'ase:flutter_freq': ['Closed-loop PK flutter (no RFA)', 'Closed-loop PK (no RFA)'],
  'ase:margins': ['Gain and phase margins'],
  'ase:mimo_margins': ['Multivariable margins'],
  'ase:gla': ['Gust load alleviation'],
  'ase:turbulence': ['Closed-loop turbulence'],
  'ase:matched_filter': ['Worst gust of each load, with the control law', 'Worst gust of each load'],
  'ase:force': ['Applied forces and store ejection, with the control law', 'Applied forces, store ejection'],
  'ase:response': ['Closed-loop command response', 'Command response'],
  'ase:statespace': ['State-space export'],
  'ase:synthesis': ['Controller synthesis (LQR / LQG / H-infinity)', 'Controller synthesis'],
  'whirl:forward': ['Rotor axis forward'],
  'whirl:upward': ['Rotor axis upward'],
  'whirl:airframe': ['Rotors on the elastic airframe'],
  'transient:force': ['Applied force histories'],
  'transient:eject': ['Store ejection'],
  'transient:frequency': ['Frequency response'],
  'flutter:gaf': ['GAF table (DLM)'],
  'tsd:gaf': ['GAF table (TSD transonic)'],
  'uvlm:impulsive': ['UVLM impulsive start'],
  'uvlm:harmonic': ['UVLM harmonic motion'],
};
// Job page groups for tasks with many methods: [title, [model:mode ...]]. Methods not listed go to a last group.
export const METHOD_GROUPS = {
  modal: [['Computed modes', ['modal:analysis']],
    ['Ground vibration test (GVT)', ['modal:correlation', 'modal:update']],
    ['Static solution (structure only)', ['modal:static']]],
  flutter: [['Linear aerodynamics', ['flutter:pk', 'flutter:k', 'flutter:p', 'flutter:g', 'flutter:all']],
    ['Transonic aerodynamics', ['tsd:flutter']],
    ['Vortex-lattice aerodynamics', ['uvlm:flutter']],
    ['Uncertainty / statistics', ['flutter:uq']],
    ['Nonlinear: freeplay LCO', ['freeplay:describing_function', 'freeplay:time', 'freeplay:bifurcation']]],
  trim: [['Free aircraft', ['trim:static', 'trim:survey', 'trim:derivatives']],
    ['Restrained wing', ['trim:divergence', 'trim:control', 'trim:loads']]],
  ase: [['Stability', ['ase:flutter_suppression', 'ase:flutter_freq', 'ase:margins', 'ase:mimo_margins']],
    ['Response', ['ase:gla', 'ase:turbulence', 'ase:matched_filter', 'ase:force', 'ase:response']],
    ['Controller design', ['ase:synthesis']],
    ['Export', ['ase:statespace']]],
};
// The method a first-time user should start with, per task (marked "Recommended" on the Job page).
export const METHOD_RECOMMENDED = new Set(['flutter:pk', 'aero:steady', 'gust:discrete', 'trim:static',
  'maneuver:checked', 'ase:flutter_suppression', 'flutter:gaf', 'modal:analysis']);

/** Renames the methods of /api/models `tasks` in place (spec label kept as `specLabel`). */
export function relabelTasks(models) {
  setSpecLabels(models);
  for (const t of (models && models.tasks) || []) for (const m of t.methods || []) {
    const n = METHOD_NAME[`${m.model}:${m.mode}`];
    if (!n || m.specLabel) continue;
    m.specLabel = m.label;
    m.label = n[0];
    m.short = n[1] || n[0];
  }
  return models;
}

export const METHOD_NOTE = {
  'modal:analysis': 'Frequencies, generalized masses, mode shapes',
  'modal:correlation': 'Pairs measured with computed modes: frequency errors and shape agreement (MAC)',
  'modal:update': 'Changes stiffness, mass or thickness until the computed frequencies match the measured ones',
  'modal:static': 'Displacements and element stresses of a Nastran deck under its own FORCE / MOMENT / GRAV loads (the SUBCASE\'s LOAD and SPC); no modes, no aerodynamics',
  'flutter:pk': 'The standard flutter solution',
  'flutter:k': 'Classic V-g diagram with artificial damping',
  'flutter:p': 'Eigenvalues of a state-space model (rational aero fit)',
  'flutter:g': 'Damping perturbation; also finds divergence roots',
  'flutter:all': 'Runs PK, K and p and compares them',
  'flutter:uq': 'Spread of the flutter speed when stiffness and frequencies vary at random (many PK runs)',
  'tsd:flutter': 'Transonic flutter with shock effects from the TSD flow',
  'uvlm:flutter': 'Flutter from the unsteady vortex-lattice aerodynamics',
  'freeplay:describing_function': 'LCO amplitude and frequency versus speed',
  'freeplay:time': 'Time history at one speed: LCO and phase plane',
  'freeplay:bifurcation': 'Speed sweep up and down: shows hysteresis',
  'aero:steady': 'One load case: CL, Cm, roll, span load, derivatives',
  'aero:heating': 'Supersonic wings, fins and bodies: heat flux and wall temperature',
  'uvlm:steady': 'Incidence sweep: CL, induced drag, aerodynamic centre',
  'tsd:steady': 'Transonic steady flow with shock positions',
  'gust:discrete': 'CS-25 1-cos gust over several gradient lengths',
  'gust:continuous': 'von Karman turbulence: design loads',
  'gust:matched_filter': 'The gust history that gives each load its largest peak, with the loads at the same instant',
  'uvlm:gust': 'Time-domain gust response of a rigid wing',
  'trim:static': 'Incidence and controls for 1-g or a general load factor',
  'trim:survey': 'Trims every corner of the V-n diagram or your flight cases; gives the critical case of each load',
  'trim:derivatives': 'Stability and control derivatives, rigid and flexible',
  'trim:divergence': 'Divergence dynamic pressure',
  'trim:control': 'Effect of each control versus speed, reversal speed; restrained wing',
  'trim:loads': 'Load-factor (n_z) case turned into nodal loads',
  'maneuver:checked': 'Nose-up then nose-down, scaled to the limit load factor (CS-25.331(c))',
  'maneuver:abrupt': 'Response to a sudden control deflection; free aircraft or restrained wing',
  'maneuver:command': 'Your command history, optionally through an actuator',
  'ase:flutter_suppression': 'Flutter speed, open versus closed loop',
  'ase:margins': 'Bode / Nyquist of each loop cut, at one speed and versus speed',
  'ase:gla': 'Gust load alleviation with the control loop',
  'ase:mimo_margins': 'Multivariable margins, all loops broken',
  'ase:turbulence': 'RMS loads and deflections in von Karman turbulence, open versus closed loop',
  'ase:response': 'Closed-loop step or table response',
  'ase:matched_filter': 'The gust history that gives each load its largest peak with the control law, next to fixed controls',
  'ase:force': 'Loads from applied forces or a store ejection with the control law, next to fixed controls',
  'ase:statespace': 'Exports the A, B, C, D matrices',
  'ase:synthesis': 'Designs the controller for you (LQR, LQG or H-infinity); flutter speed with and without it',
  'ase:flutter_freq': 'Closed-loop p-k flutter on the tabulated aero',
  'whirl:forward': 'Pylon pitch and yaw (Houbolt-Reed problem)',
  'whirl:upward': 'Mast pitch and roll in edgewise flight',
  'whirl:airframe': 'Rotor gyroscopics coupled with the wing modes and their aerodynamics (PK)',
  'transient:force': 'Response to force / moment time histories',
  'transient:eject': 'Ejector pulse plus sudden store release',
  'transient:frequency': 'Amplitude and phase over frequency to a harmonic force, control rotation or prescribed motion',
  'flutter:gaf': 'Unsteady aero table Q(k) for the modes',
  'tsd:gaf': 'Unsteady aero table Q(k) linearised about the TSD transonic flow',
  'uvlm:impulsive': 'CL(t) after an impulsive start (Wagner)',
  'uvlm:harmonic': 'Lift and thrust of harmonic pitch / plunge',
};

// ---------------------------------------------------------------- Mach of the aerodynamics vs the flight Mach
/** The "Mach M kept on purpose" choice is stored with the case as the inline comment of the mach key. */
export const MACH_KEPT_RX = /M = (-?[\d.]+) kept on purpose/i;
export const machKeptComment = (m) => `# M = ${Number(m) || 0} kept on purpose`;
/** Flight Mach `f` against aerodynamic Mach `a` (flaap.atmosphere.mach_gap): {matched, diff}; diff = relative
 *  difference of sqrt|1 - M²|, null next to Mach 1, where that factor goes to zero and measures nothing. */
export function machGap(f, a) {
  if (Math.min(Math.abs(1 - f), Math.abs(1 - a)) < 0.02) return { matched: Math.abs(f - a) <= 0.005, diff: null };
  const diff = Math.abs(Math.sqrt(Math.abs(1 - f * f)) / Math.sqrt(Math.abs(1 - a * a)) - 1);
  return { matched: (f >= 1) === (a >= 1) && diff <= 0.05, diff };
}
/** One statement for the Run page and Results: aerodynamics at `aero`, flight Mach `lo`..`hi` (lo = hi: one point,
 *  `crit`: the flutter point of a run; `flutter`: the case computes a flutter speed). The size is the factor of linear theory on the
 *  air loads, 1 / sqrt|1 - M²|: it grows with M below Mach 1 and falls above it.
 *  Returns {text, judge, pct, small, level: 'ok' | 'warn', use}. */
export function machStatement({ aero, lo, hi, crit = false, kept = false, flutter = crit }) {
  const r2 = (x) => String(Math.round(x * 100) / 100);
  const beta = (x) => Math.sqrt(Math.abs(1 - x * x));
  const a = Number.isFinite(aero) ? aero : 0;
  const pctAt = (x) => Math.round(Math.abs(beta(a) / Math.max(beta(x), 1e-6) - 1) * 100);
  const near = (x) => machGap(x, a).diff === null;      // next to Mach 1: no size to give
  const cross = (x) => !near(x) && (x >= 1) !== (a >= 1);
  const one = !(hi > lo);
  const apart = (x) => cross(x) || (near(x) && !machGap(x, a).matched);      // no percentage describes these
  const worst = apart(hi) ? hi : apart(lo) ? lo : near(hi) !== near(lo) ? (near(hi) ? lo : hi) : pctAt(hi) >= pctAt(lo) ? hi : lo;
  const pct = near(worst) ? null : pctAt(worst);
  const small = near(worst) ? machGap(worst, a).matched : !cross(worst) && pct < 5;
  const aTxt = `${r2(a)}${a === 0 ? ' (incompressible)' : ''}`;
  const text = one ? `Aerodynamics at M = ${aTxt}, ${crit ? 'flutter point' : 'this speed'} at flight M = ${r2(lo)} (at this air density)`
    : `Aerodynamics at M = ${aTxt}, flight M = ${r2(lo)} to ${r2(hi)} over the speed sweep`;
  const use = Math.round((one ? lo : (lo + hi) / 2) * 100) / 100;
  let judge;
  if (near(worst)) judge = small ? 'The two agree: no need to match.' : `Close to Mach 1 the air loads change quickly with the Mach number, so the ${flutter ? 'flutter speed' : 'result'} at the flight Mach needs its own run.`;
  else if (cross(worst)) judge = `M = ${r2(worst)} is on the other side of M = 1: the aerodynamics change in kind, not only in size.`;
  else if (small) judge = `Compressibility changes the air loads by ${pct} % at most: no need to match.`;
  else if (one) judge = `A run at M = ${r2(lo)} would ${beta(lo) < beta(a) ? 'raise' : 'lower'} the air loads by about ${pct} % (linear theory)${flutter && beta(lo) < beta(a) ? ' and usually lower the flutter speed' : ''}.`;
  else {
    const at = (x) => (near(x) || pctAt(x) < 1 ? `the same at M = ${r2(x)}` : `${pctAt(x)} % ${beta(x) < beta(a) ? 'higher' : 'lower'} at M = ${r2(x)}`);
    judge = `At the flight Mach the air loads would be ${at(lo)} and ${at(hi)} (linear theory)${flutter ? '; after the run Studio names the Mach of the flutter point' : ''}.`;
  }
  if (kept && !small) judge = `Kept on purpose. ${judge}`;
  return { text, judge, pct, small, level: small || kept ? 'ok' : 'warn', use };
}

// ---------------------------------------------------------------- modes of a free-free model
/** Index of the first elastic mode in (freq_hz, labels) of modes.txt: a free-free model lists its rigid-body modes
 *  (label rigid..., or below 0.05 Hz, the limit of flaap.launcher.response.rigid_mask) first; 0 when every mode is
 *  rigid. Modes 3D opens on it; the rigid modes stay in the picker. */
export function firstElasticMode(freqs, labels = []) {
  const i = (freqs || []).findIndex((f, j) => Number(f) >= 0.05 && !/^rigid/i.test(String(labels[j] ?? '')));
  return i < 0 ? 0 : i;
}

/** Whirl sweep curves (curves_whirl_damping): "zeta <mode>" and "freq/rev <mode>" of every mode -> the two charts
 *  {groupOf, labelOf, titleOf}: damping and frequency per rev, one series per mode named by the mode (the same
 *  order in both, so a mode keeps its colour); null for other curve names. */
export function whirlCurveGroups(names) {
  if (!(names.length > 1 && names.every((n) => /^(zeta|freq\/rev) /.test(n)))) return null;
  return {
    groupOf: (n) => (n.startsWith('zeta ') ? 'zeta' : 'freq'),
    labelOf: (n) => n.replace(/^(zeta|freq\/rev) /, ''),
    titleOf: (g) => (g === 'zeta' ? 'Damping ratio of each mode' : 'Frequency of each mode per rotor revolution'),
  };
}
