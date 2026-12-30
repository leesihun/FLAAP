"""Words and metadata of the config keys for a person filling in a form (Studio) rather than writing a config file.

The key catalogues of ``specs.py`` / ``*_spec.py`` stay the single source of keys, types and defaults.  This module
adds, without touching a default, a validation rule or an accepted value:

* **choices** - the fixed set of values of a key, with a short plain description per value (``CHOICE_DESC``).  The
  values come from ONE place: the solver constant when the key has one (``VALUE_SOURCES``), else the order of
  ``CHOICE_DESC``.  The validators read them back through :func:`values`, so a validator and a select never differ;
  ``tests/test_words_spec.py`` pins that every value has a description.
* **references** - keys whose value is a NAME defined elsewhere in the case (``REFERS_TO``: controls, surfaces,
  stations, sensors, ...), and the row fields that are names (``ROW_REFS``).
* **help texts** (``KEY_HELP``): what the quantity is, its unit, what the default means - plain sentences, no value
  lists, no key names; ``KEY_SYNTAX`` keeps the config-file grammar apart; ``DEFAULT_NOTE`` is the neutral text of a
  computed default ("auto").
* **diagnostic words**: ``label`` (plain name of a key), ``unit_of``, ``KEY_EXAMPLE`` and the helpers that the
  validators of ``specs.py`` use so that a message speaks of the field, and the config line goes to the hint.

``apply_words`` rewrites the descriptions of the catalogue dicts in place (called at the end of ``specs.py``).
"""
from __future__ import annotations

import re

# ----------------------------------------------------------------------------- choices
# value -> short description.  Keys without a VALUE_SOURCES entry take their values from this order.
CHOICE_DESC: dict[str, dict[str, str]] = {
    "tsd_coefficients": {"classic": "Classic small-disturbance equation.",
                         "ames": "Modified equation with the swept-flow terms, NASA Ames coefficients.",
                         "nlr": "Modified equation with the swept-flow terms, NLR coefficients. For swept wings with shocks."},
    "tsd_flux_scheme": {"murman": "Murman-Cole type switching.",
                        "eo": "Engquist-Osher splitting (smooth switching at the sonic line)."},
    "margins_method": {"rfa": "State space with the rational fit of the aerodynamic forces.",
                       "direct": "Tabulated aerodynamic forces at every frequency, no rational fit."},
    "maneuver_method": {"rfa": "Time integration of the state space with the rational fit.",
                        "direct": "Fourier transform on the tabulated aerodynamic forces, no rational fit."},
    "gust_method": {"rfa": "Time integration of the Roger state space.",
                    "direct": "Tabulated GAFs in the frequency domain with a Fourier transform (no rational fit)."},
    "survey_source": {"vn": "Corner points of the maneuver and gust V-n diagram.",
                      "cases": "Only the flight case rows.", "both": "The V-n diagram and the flight case rows."},
    "trim_objective": {
        "deflection": "Smallest control angles (weighted sum of squares).",
        "pressure_drag": "Drag of the panel pressures without leading-edge suction (sharp or stalled leading edges, supersonic).",
        "induced_drag": "Induced drag from the wake, leading-edge suction included (attached subsonic flow)."},
    "trim_drag": {
        "none": "Only the drag values given with the derivatives.",
        "pressure": "Drag of the panel pressures without leading-edge suction (sharp or stalled leading edges, supersonic).",
        "induced": "Induced drag from the wake, leading-edge suction included (attached subsonic flow)."},
    "survey_mach": {"flight": "From the speed and altitude of each case, rounded to the Mach step.",
                    "fixed": "The Mach number of the flight condition for every case."},
    "symmetry": {
        "none": "Full model: the whole wing or aircraft is modelled.",
        "symmetric": "Half model, mirrored about the y = 0 plane: pitch, plunge, symmetric gusts and flap motions.",
        "antisymmetric": "Half model with the opposite mirror: roll, aileron and lateral motions.",
    },
    "struct_mirror": {
        "none": "Keep the structure as given.",
        "x": "Mirror about the plane normal to x (front to back).",
        "y": "Mirror about the plane normal to y (left to right).",
        "z": "Mirror about the plane normal to z (up to down).",
    },
    "spline": {
        "auto": "Chosen from the structure model.",
        "ips": "Infinite-plate spline of the structural nodes over the aerodynamic boxes.",
        "fps": "Finite-plate spline: like the infinite plate, with free edges, so the wing curls less beyond the "
               "outer structural nodes (tip, leading and trailing edge).",
        "tps": "The same function as ips (thin plate); the name of METH TPS in a Nastran deck.",
        "rbf": "The same function as ips (radial basis functions with the thin-plate kernel).",
        "beam": "Beam spline along the elastic axis of a stick model.",
        "legacy": "Inverse-distance four-corner interpolation of the original Fortran program.",
        "volume": "Three-dimensional spline: one interpolation for wings, fins, winglets and T-tails together.",
    },
    "spline_scope": {
        "global": "One spline over all lifting surfaces.",
        "surface": "One spline per lifting surface, on the structural nodes lying on that panel "
                   "(multi-panel, canted or vertical surfaces).",
    },
    "spline_parts": {
        "separate": "A flap or aileron that hangs on the wing by springs or hinge links gets its own spline.",
        "joined": "One spline over the wing and the flap; the slope jump at the hinge is smeared.",
    },
    "align_wakes": {
        "auto": "Box edges follow the wake of the surface in front where a trailing vortex would pass close to the middle of a box.",
        "yes": "Box edges always follow the wake of the surface in front.",
        "no": "Keep the span divisions as given; a warning names the surfaces whose load is not reliable.",
    },
    "body_caps": {
        "auto": "Built-in body shapes and radius profiles closed at a blunt end; section tables open (ZAERO SEGMESH).",
        "yes": "Close every blunt body end with flat panels.",
        "no": "Leave every body end open.",
    },
    "body_method": {
        "zona6": "Potential flow: closed body of source panels below Mach 1 (no net lift on a closed body), line "
                 "doublets on the body axis from Mach 1 up.",
        "slender": "Slender-body theory: lift where the section area grows (a pointed nose, none on a cylinder), "
                   "no Mach correction; below Mach 1 no wing-body interaction.",
    },
    "body_thickness": {
        "off": "Linear theory: the better choice below Mach 3. Above, too little lift on a long cylinder behind a nose.",
        "shock_expansion": "Second-order shock-expansion method: lift of the thick body behind its bow shock (round bodies, from Mach 3).",
    },
    "body_wake": {
        "none": "No wake: the flow closes behind the body, so a blunt base loses most of the lift of the nose.",
        "tube": "The flow separates at the base edge and leaves it as a tube (ZAERO PBODY7 wake).",
    },
    "body_carry": {
        "none": "Lifting surfaces as given.",
        "auto": "Add the carry-through surface inside the body for a wing whose root sits at the body side.",
    },
    "mode_symmetry": {
        "auto": "Keep only the modes whose parity about y = 0 matches the symmetry condition.",
        "sym": "Keep only the symmetric modes.",
        "anti": "Keep only the antisymmetric modes.",
        "all": "Keep every mode.",
    },
    "aero_method": {
        "auto": "Chosen from the model and the Mach number: wing-body panels with a fuselage below Mach 1, "
                "flat-surface DLM otherwise, sonic panels at Mach 1 exactly, supersonic panels above Mach 1 "
                "(both with the bodies).",
        "dlm": "Doublet-lattice method on flat lifting surfaces, Mach below 1.",
        "zona6": "Wing-body panel method: DLM wings and three-dimensional body panels, Mach below 1.",
        "tsd": "Transonic small-disturbance aerodynamics (shocks and thickness), Mach below 1.",
        "uvlm": "Linearised unsteady vortex-lattice method, Mach 0.",
        "machbox": "Mach-box method, supersonic.",
        "piston": "Piston theory, high supersonic Mach numbers.",
        "zona7": "Supersonic constant-pressure panels for interfering, non-coplanar surfaces and bodies, Mach above 1.",
        "sonic": "The same panels with the linear theory of Mach 1 exactly, for thin wings (no shocks, no thickness).",
        "strip": "Strip theory: two-dimensional Theodorsen forces on each spanwise strip of boxes, Mach below 1. "
                 "No tip loss, no downwash of one surface on another, no sweep effect.",
    },
    "synthesis_method": {
        "lqr": "State feedback that balances sensor response against actuator effort (full state is used).",
        "lqg": "The lqr gain plus a Kalman estimator that works from the sensors alone (a dynamic controller).",
        "hinf": "State feedback designed to limit the effect of a disturbance at the actuator command.",
    },
    "thickness_sweep": {
        "normal": "Two-dimensional thickness relation in the plane normal to the box sweep line.",
        "streamwise": "Free-stream Mach number and streamwise slope.",
    },
    "strip_theodorsen": {
        "exact": "Theodorsen's function computed exactly.",
        "jones": "W. P. Jones' two-term approximation of Theodorsen's function (as MSC Nastran example HA145D).",
    },
    "piston_coefficients": {
        "piston": "Classical piston-theory pressure coefficients, independent of sweep (Nastran CAERO5 NTHRY 0).",
        "van_dyke": "Van Dyke second-order coefficients without sweep correction (NTHRY 1).",
        "van_dyke_sweep": "Van Dyke second-order coefficients with the sweep correction of each box (NTHRY 2).",
    },
    "gust_shape": {
        "1-cos": "One-minus-cosine gust over the gust gradient.",
        "sharp": "Sharp-edged step gust.",
        "ramp": "Linear rise over the gust gradient, then constant.",
        "sine": "Sine gust of a chosen number of full cycles.",
        "table": "Gust velocity profile read from a file.",
    },
    "gust_psd": {
        "vonkarman": "Von Karman turbulence spectrum.",
        "dryden": "Dryden turbulence spectrum.",
        "table": "Tabulated gust-velocity PSD against frequency (as a Nastran TABRND1).",
        "deck": "The RANDPS / TABRND1 spectrum of the Nastran aero deck.",
    },
    "gust_psd_interp": {
        "linear": "Straight lines between the table points.",
        "loglog": "Straight lines in log frequency - log PSD.",
    },
    "turbulence_method": {
        "auto": "Rational fit, or the tabulated aerodynamic forces when that fit of the gust column is poor (> 5 %).",
        "rfa": "Frequency response of the rational-function (Roger) state space.",
        "direct": "Frequency response on the tabulated aerodynamic forces, no rational fit.",
    },
    "gaf_interp": {
        "cubic": "Cubic spline through the tabulated reduced frequencies.",
        "linear": "Straight lines between the tabulated reduced frequencies.",
    },
    "gust_direction": {
        "vertical": "Gust blowing up and down (+z): the usual wing gust.",
        "lateral": "Side gust (+y): loads the fin and vertical tail.",
    },
    "material": {
        "aluminum": "Aluminium alloy.", "steel": "Steel.", "titanium": "Titanium alloy.",
        "cfrp_quasi": "Quasi-isotropic carbon-fibre laminate.", "custom": "Give modulus, Poisson ratio and density.",
    },
    "fe_type": {"shell": "Shell elements on the mid-surface.", "solid": "Solid tetrahedra."},
    "element": {"tet10": "Ten-node tetrahedra (quadratic).", "tet4": "Four-node tetrahedra (linear, stiff in bending)."},
    "mesh_order": {"1": "Linear elements.", "2": "Quadratic elements."},
    "mesh_dim": {"2": "Surface mesh (shells).", "3": "Volume mesh (solids)."},
    "freeplay_dof": {
        "beta": "Freeplay on the flap hinge (the flap rotation relative to the wing).",
        "alpha": "Freeplay on the pitch spring of the section.",
    },
    "nonlinearity": {
        "freeplay": "Zero stiffness inside the gap, the normal stiffness outside.",
        "bilinear": "A reduced stiffness inside the gap, the normal stiffness outside.",
        "preloaded": "Freeplay whose gap is centred away from zero (preload).",
    },
    "units": {
        "si": "metre, kilogram, second", "mm_tonne_s": "millimetre, tonne, second",
        "mm_kg_s": "millimetre, kilogram, second", "cm_g_s": "centimetre, gram, second",
        "in_lbf_s": "inch, pound-force, second (mass in lbf s^2/in)", "ft_slug_s": "foot, slug, second",
    },
    "unsupported_cards": {
        "error": "Stop and name the cards the finite-element model does not handle.",
        "ignore": "Solve without them and warn (the result is then not the deck's model).",
    },
    "nastran_laminate_shear": {
        "mean": "Thickness-weighted shear stiffness times 5/6 (much too stiff for sandwich laminates).",
        "energy": "Integrate complementary shear energy under independent unit bending gradients (MSC Nastran Reference Guide ch. 4 formula; default).",
        "parabolic": "Integrate shear energy with a parabolic stress profile through the stack.",
    },
    "nastran_corner_thickness": {
        "mean": "Constant element thickness equal to the mean of the corner thicknesses (stiffness; the mass of a quad follows the corner thicknesses).",
        "interp": "Interpolate the corner thicknesses to the integration points.",
    },
    "nastran_dampers": {
        "include": "Use the deck's viscous dampers (CDAMP1, CDAMP2, CVISC, PBUSH B) as a modal damping matrix.",
        "ignore": "Leave the deck's dampers out (only the modal damping ratio applies).",
    },
    "nastran_reduction": {
        "none": "Modes of the full model, without the reduction cards.",
        "guyan": "Reduce the modes to the analysis set of the ASET / OMIT cards (static condensation), as Nastran does.",
    },
    "rigid_body_shapes": {
        "ideal": "Exact rigid-body motion.", "modes": "Combination of the imported rigid-body modes.",
    },
    "control_hinge_axis": {
        "streamwise": "The streamwise slope change equals the deflection angle.",
        "hinge": "Rotation about the swept hinge line.",
    },
    "effectiveness_output": {
        "roll": "Rolling moment (aileron effectiveness on a full model).",
        "lift": "Lift (control effectiveness on a half model).",
        "pitch": "Pitching moment.",
    },
    "checked_direction": {
        "nose_up": "Pull up to the limit load factor.", "nose_down": "Push over to zero g.",
        "both": "Both directions.",
    },
    "sweep": {
        "speed": "Sweep the flight speed at a fixed density.",
        "altitude": "Sweep the altitude at a fixed Mach number (speed matched to the altitude).",
        "mach": "Sweep the Mach number, finding the matching altitude of each.",
        "pairs": "Use speed and density (or altitude) pairs.",
    },
    "pair_type": {"density": "The second value of each pair is a density.",
                  "altitude": "The second value of each pair is an altitude."},
    "damping_type": {
        "g": "Structural damping g (stiffness proportional, K (1 + i g)).",
        "zeta": "Viscous damping ratio (fraction of critical).",
    },
    "sensitivity_fd": {
        "newton": "Central differences of the re-solved flutter point.",
        "sweep": "Re-run of the speed sweep per step (slow).",
        "none": "No finite-difference check.",
    },
    "gaf_mach_interp": {
        "none": "Error when the stored tables do not hold the Mach number.",
        "linear": "Interpolate linearly in Mach between the two bracketing stored Mach numbers.",
    },
    "aic_correction": {
        "none": "No correction.",
        "pressure": "Scale the pressure coefficients to the target loading.",
        "downwash": "Scale the downwash to the target loading.",
        "additive": "Carry the steady increment unchanged to every frequency.",
    },
    "aic_correction_source": {
        "file": "Target loading read from a file.",
        "tsd": "Target loading from the transonic steady solution of the planform.",
    },
    "aic_correction_level": {
        "strip": "Fit the sectional lift slope and centre of pressure of each strip.",
        "box": "Every box matches its target pressure exactly.",
    },
    "aic_correction_unsteady": {
        "none": "Real factors from the steady target, the same at every frequency.",
        "linear": "Complex factors fitted to an unsteady target, linear in frequency.",
    },
    "op2_backend": {
        "auto": "Native reader, the pyNastran package for variants it does not read.",
        "native": "Native reader only.", "pynastran": "pyNastran package.",
    },
    "unv_cs_matrix": {
        "rows": "Rows are the local x, y, z axes in global coordinates.", "columns": "The transpose.",
    },
    "rfa": {
        "roger": "Roger approximation: the chosen number of lag terms per mode.",
        "minstate": "Minimum-state approximation: that number of lag states in total.",
    },
    "response_input": {"step": "Step input.", "table": "Tabulated time history."},
    "rotor_inflow": {
        "momentum": "Momentum theory, re-solved in every perturbed state.",
        "frozen": "Induced inflow frozen at the trimmed value.", "none": "No induced inflow (strip theory).",
    },
    "rotor_flap": {
        "rigid": "Rigid blades (no flapping).",
        "hinged": "Flap hinges at an offset: collective and two cyclic flap coordinates coupled to the pylon.",
        "gimballed": "The disc tilts as a whole on a gimbal: two cyclic flap coordinates.",
    },
    "rotor_aero": {
        "blade_element": "Linear lift, incompressible, quasi-steady.",
        "houbolt_reed": "Finite-blade lift-slope correction of Houbolt and Reed.",
        "theodorsen_lag": "Theodorsen lift lag at the once-per-revolution harmonics.",
    },
    "rotor_compressibility": {"none": "Incompressible sections.",
                              "prandtl_glauert": "Prandtl-Glauert correction of the section lift slope."},
    "rotor_unsteady": {
        "quasi_steady": "No lift lag.", "theodorsen": "Theodorsen function: lag and magnitude.",
        "theodorsen_phase": "Phase of the Theodorsen function only.",
    },
    "rotor_lag": {
        "none": "No blade lag motion.",
        "hinged": "Lag hinges outboard of the flap hinges: collective and two cyclic lag coordinates.",
    },
    "rotor_lag_damping_basis": {
        "rotating": "Fraction of critical at the rotating lag frequency: the damper follows the rotor speed.",
        "nonrotating": "Fraction of critical at the lag frequency at rest: a damper of constant strength.",
    },
    "rotor_speed_dof": {
        "fixed": "Constant rotor speed.",
        "free": "Free-wheeling (windmilling) hub: the rotor speed may change, no torque reaches the support.",
        "drivetrain": "Drive-train spring and damper between the hub and a governed shaft.",
    },
    "support": {
        "pylon": "Pitch and yaw springs about a pivot behind the hub.",
        "wing_modes": "A few modes of the wing carry a rigid pylon and the hub.",
    },
    "whirl_coupling": {
        "full": "Wing aerodynamics, rotor aerodynamics and gyroscopic terms.",
        "rotor_aero_only": "Without the wing aerodynamics.", "wing_aero_only": "Without the rotor aerodynamics.",
        "compare": "Run all three.",
    },
    "rotor_mirror_sense": {
        "opposite": "The mirrored rotor turns the opposite way (exact mirror image).",
        "same": "The mirrored rotor turns the same way (average over both senses).",
    },
    "nonlinear_residual": {
        "auto": "On when the finite-element matrices are available.", "true": "Always add the residual vectors.",
        "false": "Never.",
    },
    "loads_method": {
        "fsm": "Force summation: box forces plus nodal inertia.", "mdm": "Mode displacement method.",
        "mam": "Mode acceleration method.", "all": "All three and their comparison.",
    },
}
# keys whose accepted values come from a solver / spec constant: "module:NAME" (module under flaap.)
VALUE_SOURCES: dict[str, str] = {
    "trim_objective": "trim_objective:OBJECTIVES", "trim_drag": "trim_objective:PATH_DRAGS",
    "survey_source": "launcher.trim_ext_spec:SURVEY_SOURCES", "survey_mach": "launcher.trim_ext_spec:SURVEY_MACH",
    "gust_shape": "gust_shapes:GUST_SHAPES", "gust_psd": "gust_shapes:GUST_PSDS",
    "units": "launcher.specs:UNIT_SYSTEMS", "sweep": "launcher.flutter_spec:SWEEPS",
    "rotor_inflow": "launcher.whirl_spec:INFLOW_CHOICES", "rotor_aero": "launcher.whirl_spec:AERO_CHOICES",
    "rotor_flap": "launcher.whirl_spec:FLAP_CHOICES", "rotor_lag": "launcher.whirl_spec:LAG_CHOICES",
    "rotor_speed_dof": "launcher.whirl_spec:SPEED_CHOICES", "support": "launcher.whirl_spec:SUPPORT_CHOICES",
    "rotor_lag_damping_basis": "launcher.whirl_spec:LAG_DAMPING_BASIS_CHOICES",
    "rotor_compressibility": "launcher.whirl_spec:COMPRESSIBILITY_CHOICES",
    "rotor_unsteady": "launcher.whirl_spec:UNSTEADY_CHOICES",
    "whirl_coupling": "launcher.whirl_spec:COUPLING_CHOICES", "rotor_mirror_sense": "launcher.whirl_spec:MIRROR_CHOICES",
    "loads_method": "launcher.loads_spec:LOADS_METHODS",
    "aic_correction": "launcher.aero_db_spec:CORRECTION_METHODS",
    "aic_correction_source": "launcher.aero_db_spec:CORRECTION_SOURCES",
    "aic_correction_level": "launcher.aero_db_spec:CORRECTION_LEVELS",
    "synthesis_method": "launcher.synthesis_spec:METHODS",
}
# row-choice sets that come from a constant: (row kind, field) -> "module:NAME"
ROW_SOURCES = {("sensor", "kind"): "launcher.ase_spec:SENSOR_KINDS", ("element", "type"): "launcher.ase_spec:ELEMENT_TYPES",
               ("nonlinear", "type"): "launcher.nonlinear_spec:NL_TYPES"}
# keys that also take something else: the choices are suggestions (a select with a free entry)
OPEN_CHOICES = {
    "gust_direction": "or three numbers gx, gy, gz (direction of the gust velocity)",
    "airfoil": "or the name of a file with the mean line",
    "tsd_thickness": "or a NACA section name, a bi-convex section or a section file",
    "tsd_camber": "or a NACA mean line or a section file",
    "aic_correction_thickness": "or a NACA section name or a bi-convex section",
    "rotor_lift_slope_correction": "or a number",
    "zona7_control": "or a chord fraction in (0, 1]",
    "nlag_gust": "or a number of lag terms",
}
OPEN_VALUES = {
    "airfoil": ("flat",), "tsd_thickness": ("flat", "naca65a004"), "tsd_camber": ("flat",),
    "aic_correction_thickness": ("flat", "naca65a004"), "rotor_lift_slope_correction": ("none", "aspect_ratio"),
    "zona7_control": ("auto",), "nlag_gust": ("auto",),
}
OPEN_DESC = {
    ("airfoil", "flat"): "Flat plate (no camber).",
    ("tsd_thickness", "flat"): "Flat plate.", ("tsd_thickness", "naca65a004"): "NACA 65A004 section.",
    ("tsd_camber", "flat"): "No camber.",
    ("aic_correction_thickness", "flat"): "Flat plate.", ("aic_correction_thickness", "naca65a004"): "NACA 65A004 section.",
    ("rotor_lift_slope_correction", "none"): "No correction.",
    ("rotor_lift_slope_correction", "aspect_ratio"): "Finite-blade factor A / (A + 2).",
    ("zona7_control", "auto"): "Chosen per strip from the leading-edge Mach number.",
    ("nlag_gust", "auto"): "Chosen so that the gust fit error is small.",
}
# row-level choices (an indexed row such as sensor1 has a kind field)
ROW_CHOICES: dict[str, dict[str, dict[str, str]]] = {
    "sensor": {"kind": {
        "disp": "Displacement of a point along a direction.", "rate": "Velocity of a point along a direction.",
        "acc": "Acceleration of a point along a direction.", "rot": "Rotation of the surface at a point [rad].",
        "rot_rate": "Rotation rate at a point [rad/s].", "rot_acc": "Rotation acceleration at a point [rad/s^2].",
        "load": "Load at a named station.", "modal": "Coordinate of one mode.",
        "modal_rate": "Rate of one modal coordinate.", "modal_acc": "Acceleration of one modal coordinate.",
        "control": "Deflection of a control surface [rad].", "control_rate": "Deflection rate of a control surface.",
        "control_acc": "Deflection acceleration of a control surface.", "signal": "Any output of the plant."}},
    "element": {"type": {
        "tf": "Transfer function (numerator and denominator).", "gain": "Static gain (matrix).",
        "pid": "PID controller.", "leadlag": "Lead-lag compensator.", "lowpass": "Low-pass filter.",
        "notch": "Notch filter.", "washout": "Washout (high-pass) filter.", "sum": "Signal summation.",
        "delay": "Time delay (Pade approximation).", "ss": "State-space model read from a file.",
        "limit": "Largest value and rate of a signal (time simulations).",
        "deadband": "No output for small inputs (time simulations).",
        "table": "Output as a curve of the input (time simulations).",
        "scale": "Gain that follows a second signal (time simulations).",
        "product": "Product of two signals (time simulations)."}},
    "nonlinear": {"type": {
        "freeplay": "Zero stiffness inside the gap, the outer stiffness outside.",
        "bilinear": "Reduced stiffness inside the gap, the outer stiffness outside.",
        "preloaded": "Gap with a preload.", "cubic": "Cubic hardening spring.",
        "table": "Force versus deflection table joined by straight lines.",
        "damper": "Viscous or hydraulic damper; its spring stays linear."}},
    "body": {"shape": {"ellipsoid": "Ellipsoidal body.", "ogive": "Ogive nose.", "cylinder": "Cylinder."}},
    "twist_axis": {"mode": {"streamwise": "Twist angle measured in streamwise sections.",
                            "normal": "Twist angle measured normal to the twist axis."}},
}

# ----------------------------------------------------------------------------- names defined elsewhere
# key -> (kind of name, form of the value).  Form: single | list | pairs (name, value, ...) | triples.
REFERS_TO: dict[str, tuple[str, str]] = {
    "control": ("controls", "single"),
    "hinge_dof": ("controls", "list"),
    "deflections": ("controls", "pairs"),
    "control_limits": ("controls", "triples"),
    "trim_constraints": ("station_loads", "triples"),
    "trim_load_weights": ("station_loads", "pairs"),
    "trim_links": ("controls", "triples"),
    "trim_free": ("trim_variables", "list"),
    "trim_fixed": ("trim_variables", "pairs"),
    "matched_loads": ("station_loads", "list"),
    "control_mass": ("controls", "values_per"),
    "hinge_frequency": ("controls", "values_per"),
    "hinge_stiffness": ("controls", "values_per"),
    "hinge_inertia": ("controls", "values_per"),
    "hinge_static_moment": ("controls", "values_per"),
    "hinge_damping": ("controls", "values_per"),
    "sensors": ("sensors", "list"),
    "feedback_gains": ("sensors", "values_per"),
}
# row kind -> fields (1-based position after the name) that hold a defined name
ROW_REFS: dict[str, list[dict]] = {
    "control": [{"field": "surface", "position": 2, "refers_to": "surfaces"}],
    "control_link": [{"field": "control", "position": 2, "refers_to": "controls", "repeats": True}],
    "station": [{"field": "surface", "position": 8, "refers_to": "surfaces", "optional": True, "repeats": True}],
    "incidence": [{"field": "surface", "position": 1, "refers_to": "surfaces"}],
    "twist": [{"field": "surface", "position": 1, "refers_to": "surfaces"}],
    "airfoil": [{"field": "surface", "position": 1, "refers_to": "surfaces"}],
    "twist_axis": [{"field": "surface", "position": 1, "refers_to": "surfaces"}],
    "thickness_section": [{"field": "surface", "position": 1, "refers_to": "surfaces"}],
    "chord_spacing": [{"field": "surface", "position": 1, "refers_to": "surfaces"}],
    "span_spacing": [{"field": "surface", "position": 1, "refers_to": "surfaces"}],
    "spline_axis": [{"field": "surface", "position": 1, "refers_to": "surfaces"}],
    "attach": [{"field": "surface", "position": 2, "refers_to": "surfaces", "repeats": True}],
    "nonlinear": [{"field": "control", "named": True, "refers_to": "controls"}],
    "actuator": [{"field": "control", "position": 1, "refers_to": "controls"}],
    "control_schedule": [{"field": "control", "position": 1, "refers_to": "controls"}],
    "command": [{"field": "control", "named": True, "refers_to": "controls"}],
    "aero_derivative": [{"field": "variable", "named": True, "refers_to": "controls", "optional": True}],
}

# ----------------------------------------------------------------------------- plain names for messages
FIELD_LABELS = {
    "model": "Analysis route", "mode": "Method", "title": "Title", "output_dir": "Output folder",
    "plots": "Make plots", "verbose": "Verbose log", "output_json": "Write JSON", "export": "Export formats",
    "structure": "Structure model", "structure_file": "Model file", "bulk_file": "Bulk data file (GRID cards)",
    "subcase": "Nastran subcase", "mode_files": "Mode shape files", "frequency_file": "Frequency / eigenvalue file",
    "radioss_units": "Units of the run", "nmodes": "Number of modes",
    "rigid_modes": "Keep rigid-body modes (Nastran)", "unsupported_cards": "Unsupported bulk cards",
    "nastran_laminate_shear": "Laminate transverse shear",
    "nastran_corner_thickness": "Shell corner thicknesses (T1-T4)",
    "nastran_dampers": "Damper elements of the deck",
    "nastran_reduction": "Model reduction (ASET / OMIT)", "spc_set": "Constraint set (SPC) of the deck",
    "rigid_body_axes": "Rigid-body motions (free-free)", "rigid_body_ref": "Rigid-body reference point",
    "rigid_hz": "Rigid-mode frequency limit", "rigid_body_shapes": "Rigid-body mode shapes",
    "damping": "Structural damping ratio", "allow_negative_damping": "Allow negative structural damping",
    "units": "Unit system of the file", "length_scale": "Length scale", "mass_scale": "Mass scale",
    "struct_mirror": "Structure mirror", "struct_rotate": "Structure rotation",
    "struct_translate": "Structure translation", "experimental_frequencies": "Use measured frequencies",
    "nelem": "Number of beam elements", "beam_sweep": "Beam sweep angle",
    "beam_span": "Beam length", "beam_chord": "Chord", "beam_ei": "Beam bending stiffness",
    "beam_gj": "Beam torsional stiffness", "beam_mass": "Mass per length",
    "beam_inertia": "Beam pitch inertia per length", "beam_ea": "Elastic axis position",
    "beam_cg": "Centre-of-gravity position", "plate_root_le": "Root leading edge",
    "plate_root_chord": "Plate root chord", "plate_tip_le": "Tip leading edge", "plate_tip_chord": "Plate tip chord",
    "plate_nchord": "Chordwise plate elements", "plate_nspan": "Spanwise plate elements",
    "thickness": "Plate thickness", "material": "Material", "young": "Young's modulus", "poisson": "Poisson's ratio",
    "material_density": "Material density", "clamp": "Clamp", "clamp_range": "Clamped part of the root line",
    "clamp_spring": "Root fixture rotational stiffness", "plate_supports": "Edge supports of the plate",
    "fe_type": "Element family", "mesh_size": "Mesh size",
    "element": "Solid element type", "clamp_group": "Clamp group", "mesh_order": "Element order",
    "recombine": "Quad elements (recombine)", "mesh_dim": "Mesh dimension",
    "mesh_algorithm": "Gmsh meshing algorithm", "group_thickness": "Thickness per physical group",
    "mesh_save": "Save the FE mesh as", "modal_mass": "Generalized masses",
    "mass_matrix_file": "Mass matrix file", "mass_matrix_name": "Matrix name in the file",
    "modal_matrices_file": "Generalized matrices file", "mode_stress_file": "Element stresses of the modes",
    "elastic_min_hz": "Lowest elastic frequency", "unv_cs_matrix": "UNV coordinate-system matrix layout",
    "op2_backend": "OP2 reader", "mach": "Mach number", "ground_height": "Height above the ground", "bref": "Reference semi-chord", "symmetry": "Symmetry",
    "control_hinge_axis": "Control rotation axis", "kmax": "Max reduced frequency", "nk": "Reduced-frequency points",
    "k_list": "Reduced frequencies", "spline": "Structure to aero spline", "spline_scope": "Spline scope",
    "spline_parts": "Hinged parts of the structure",
    "spline_tol": "Node distance to the panel", "spline_nodes": "Nodes per surface spline",
    "align_controls": "Align box edges with the controls", "align_wakes": "Align box edges with the wake in front", "spline_bulk": "Nastran spline bulk file",
    "aero_method": "Aerodynamic method", "mode_symmetry": "Mode parity filter",
    "body_auto": "Fuselage as a closed 3-D body", "body_n_axial": "Axial body panels",
    "body_wake": "Wake behind a blunt base", "body_caps": "Body end caps", "body_carry": "Wing carry-through inside the body",
    "body_method": "Body aerodynamics", "body_thickness": "Thickness of the bodies", "body_carry_load": "Carry-through load on the body",
    "body_n_circ": "Circumferential body panels", "machbox_nx": "Mach boxes along the root chord",
    "zona7_control": "ZONA7 control point", "piston_order": "Piston theory order",
    "piston_coefficients": "Piston-theory coefficients", "thickness_section": "Section thickness",
    "thickness_alpha": "Mean incidence of the thickness term", "thickness_sweep": "Thickness sweep direction",
    "wake_chords": "Wake length", "strip_theodorsen": "Strip circulation function", "tsd_thickness": "Airfoil thickness profile", "tsd_camber": "Airfoil camber line",
    "tsd_sections": "Wing sections along the span", "tsd_mean_file": "Steady flow from a CFD file",
    "tsd_mean_grid": "PLOT3D grid of the CFD file", "tsd_mean_axes": "Axes of the CFD file",
    "tsd_mean_scale": "Length unit of the CFD file", "tsd_mean_shift": "Origin of the CFD file",
    "tsd_reynolds": "Reynolds number (boundary layer)", "tsd_reynolds_length": "Length of the Reynolds number",
    "tsd_transition": "Boundary layer turbulent from",
    "tsd_static_q": "Dynamic pressure of the deformed wing",
    "tsd_alpha": "Mean angle of attack", "nchord": "Chordwise box count", "nspan": "Spanwise box count",
    "tsd_nx": "TSD grid points x", "tsd_le_refine": "TSD leading-edge refinement", "tsd_ny": "TSD grid points y", "tsd_nz": "TSD grid points normal to the wing",
    "tsd_n_up": "TSD upstream grid points", "tsd_n_down": "TSD downstream grid points",
    "tsd_n_out": "TSD outboard grid points", "tsd_x_up": "TSD upstream extent", "tsd_x_down": "TSD downstream extent",
    "tsd_y_out": "TSD outboard extent", "tsd_z_top": "TSD normal extent", "tsd_tol": "TSD residual tolerance",
    "tsd_maxiter": "TSD Newton iteration limit", "tsd_ptc": "TSD pseudo-transient recovery",
    "tsd_ptc_maxiter": "TSD recovery iteration limit", "tsd_pml": "TSD absorbing far-field layer",
    "tsd_far_growth": "TSD largest far-field cell growth", "tsd_far_cell": "TSD largest far-field cell", "tsd_section2d": "True 2-D TSD section (symmetry walls)",
    "gaf_save": "Save the GAF tables", "gaf_file": "Stored GAF table file",
    "gaf_mach_interp": "GAF Mach interpolation", "qhh_file": "Nastran QHH matrix file",
    "gaf_replace_file": "Own aerodynamic matrices", "gaf_replace_k": "Reduced frequencies of the matrices",
    "gaf_replace_mach": "Mach numbers of the matrices",
    "qhh_k_list": "QHH reduced frequencies", "qhh_mach": "QHH Mach number", "aero_cache": "Aerodynamic cache",
    "aic_correction": "AIC correction", "aic_correction_source": "AIC correction target",
    "aic_correction_file": "AIC correction target file", "aic_correction_level": "AIC correction fit",
    "aic_correction_min": "Smallest correction factor", "aic_correction_max": "Largest correction factor",
    "aic_correction_thickness": "Thickness of the TSD target", "aic_correction_tsd_grid": "TSD target grid",
    "aic_correction_unsteady": "Frequency dependence of the correction",
    "aic_correction_motion": "Motion of the target loading", "aic_correction_modes": "Motions that are corrected",
    "aic_correction_k_list": "Reduced frequencies of the TSD target", "alpha": "Angle of attack",
    "alphas": "Angle-of-attack sweep", "deflections": "Control deflections", "airfoil": "Airfoil camber line",
    "cd0": "Profile drag coefficient", "velocity": "Flight speed", "density": "Air density", "altitude": "Altitude",
    "x_ref": "Moment reference x", "velocities": "Speed sweep", "nlag": "Number of lag terms",
    "methods": "Flutter methods", "weak_crossing_g": "Weak-crossing damping limit", "hinge_dof": "Control hinge DOF",
    "hinge_frequency": "Hinge rotation frequency", "hinge_stiffness": "Hinge stiffness",
    "control_mass": "Control surface mass", "hinge_inertia": "Hinge inertia",
    "hinge_static_moment": "Hinge static moment", "hinge_damping": "Hinge damping ratio",
    "animation": "Write animation (GIF)", "sweep": "Flight path", "altitudes": "Altitude sweep",
    "mach_list": "Mach numbers", "mach_densities": "Density per Mach",
    "matched_alt_range": "Matched-point altitude range", "sweep_pairs": "Speed and density pairs",
    "pair_type": "Second value of each pair", "isa_delta_temp": "ISA temperature offset",
    "atmosphere_file": "Atmosphere table file",
    "design_speed": "Design dive speed", "margin_factor": "Required flutter margin factor",
    "damping_levels": "Damping levels", "mode_damping": "Damping per mode",
    "damping_table": "Damping versus frequency", "damping_type": "Damping type", "modes_select": "Modes used",
    "modes_omit": "Modes left out", "participation": "Mode participation", "sensitivity": "Flutter sensitivities",
    "sensitivity_fd": "Sensitivity check", "rfa_lag_opt": "Optimise the RFA lag roots",
    "fsi_omega_alpha": "Reference pitch frequency", "fsi_mass_density": "Mass per reference volume",
    "fsi_b": "Reference semichord b", "gust_gradients": "Gust gradient sweep", "fg": "Gust alleviation factor",
    "zmo": "Maximum operating altitude", "gust_weights": "Weights for the alleviation factor",
    "gust_refine": "Gust gradient refinement", "gust_velocity": "Gust velocity",
    "turbulence_length": "Turbulence scale length", "turbulence_intensity": "Turbulence intensity",
    "turbulence_duration": "Turbulence duration", "turbulence_seed": "Turbulence seed", "nlag_gust": "Gust lag terms",
    "span_stations": "Main-wing span cuts", "loads_output": "Write net structural loads",
    "loads_hull_sets": "Write bending and torsion hull load sets",
    "aero_derivative_area": "Reference area of the given derivatives",
    "aero_derivative_chord": "Reference chord of the given derivatives",
    "aero_derivative_span": "Reference span of the given derivatives",
    "aero_derivative_point": "Moment point of the given derivatives",
    "loads_method": "Load recovery method", "critical_load_sets": "Write critical load sets",
    "gust_shape": "Gust shape", "gust_ncycles": "Sine gust cycles", "gust_profile_file": "Gust profile table file",
    "gust_psd": "Turbulence spectrum", "gust_direction": "Gust direction", "gust_x0": "Gust reference point x",
    "maneuver_method": "Maneuver solution", "gust_method": "Discrete gust solution", "matched_loads": "Loads to maximise",
    "gust_psd_table": "Gust PSD table", "gust_psd_file": "Gust PSD table file",
    "gust_psd_interp": "Gust PSD interpolation", "turbulence_frequencies": "Turbulence frequency lines",
    "turbulence_method": "Turbulence frequency-response method", "gaf_interp": "GAF interpolation in k",
    "structural_damping_g": "Structural damping g", "reaction_dofs": "Constraint forces",
    "frequency_range": "Frequencies (first, last, step)", "frequency_list": "Frequency list",
    "nz": "Load factor nz",
    "trim_free": "Trim variables (free)", "control": "Control surface", "amplitude_deg": "Control deflection",
    "effectiveness_output": "Effectiveness measured on", "lift_mass": "Mass carried by the wing",
    "flexible": "Include the elastic deformation", "cload_file": "Air-load card file (FE program)",
    "trim_fixed": "Prescribed trim variables", "ny": "Lateral load factor ny", "roll_accel": "Roll acceleration",
    "pitch_accel": "Pitch acceleration", "yaw_accel": "Yaw acceleration", "control_limits": "Trim variable limits",
    "trim_weights": "Deflection weights of the objective", "trim_load_weights": "Loads to keep small",
    "trim_objective": "What the trim minimises", "nx": "Load factor along the flight path nx",
    "trim_drag": "Drag from the pressures",
    "element_stress": "Element stresses", "stress_allowable": "Allowable stress", "stress_outputs": "Element results over time",
    "actuator_limit": "Largest actuator deflection or force", "actuator_rate_limit": "Largest actuator rate",
    "trim_other_half": "Other half of an asymmetric condition",
    "initial_trim": "Trimmed flight before the response",
    "asym_other_half": "Half model of the other symmetry",
    "trim_constraints": "Load limits of the trim", "trim_links": "Controls that follow another variable",
    "dynamic_derivatives": "Unsteady (rate) derivatives",
    "dynamic_k": "Reduced frequency of the rate derivatives", "survey_source": "Flight cases from",
    "tsd_panel_loads": "Carry TSD pressure onto the panels", "tsd_increment": "Surfaces with a TSD correction",
    "tsd_beta": "Mean sideslip angle",
    "tsd_interaction": "Couple the corrected surfaces with the others", "tsd_interaction_rank": "Coupling rank limit",
    "tsd_edge_quadrature": "Integrate up to the leading and trailing edge", "tsd_coefficients": "TSD equation coefficients",
    "tsd_flux_scheme": "TSD streamwise flux", "tsd_conservative_thickness": "Conservative thickness flux",
    "tsd_gamma": "Ratio of specific heats", "tsd_pml_frac": "Absorbing layer share", "tsd_pml_sigma": "Absorbing layer strength",
    "tsd_pitch_k": "Forced pitch: reduced frequency", "tsd_pitch_deg": "Forced pitch: amplitude",
    "tsd_pitch_axis_x": "Forced pitch: axis position x", "tsd_pitch_order": "Forced pitch: harmonics",
    "tsd_pitch_reuse_lu": "Forced pitch: reuse the factorization",
    "piston_sides": "Faces exposed to the flow", "speed_of_sound": "Speed of sound (measured)",
    "grid_force_balance": "Grid point force balance", "monitor_points": "Nastran monitor points",
    "zona7_fixed_cylinder": "Fixed cylinder beside the wing (ZONA7)",
    "refine_matched_mach": "Refine the matched Mach number",
    # static aero of a flexible wing (runner.route_aero -> structures.elastica / structures.flexible)
    "elastica_ei": "Bending stiffness EI", "elastica_gj": "Torsional stiffness GJ",
    "elastica_ea": "Elastic axis position", "elastica_polar": "Section lift correction (CL pairs)",
    "elastica_alpha_cl": "Section lift curve (angle, CL)", "elastica_mass": "Mass per length",
    "elastica_inertia": "Torsional inertia per length", "elastica_duration": "Time of the step response",
    "elastica_steps": "Output intervals", "elastica_damping": "Mass-proportional damping",
    "elastica_lag": "Lag of the lift correction",
    "vn_mass": "Aircraft mass", "vn_wing_area": "Wing area", "vn_chord": "Mean geometric chord",
    "vn_cl_max": "Maximum normal-force coefficient", "vn_cl_min": "Negative maximum normal-force coefficient",
    "vn_lift_slope": "Lift-curve slope of the gust formula", "vn_nz_max": "Positive limit load factor",
    "vn_nz_min": "Negative limit load factor", "vn_vc": "Design cruising speed V_C (EAS)",
    "vn_vd": "Design diving speed V_D (EAS)", "vn_altitudes": "Altitudes of the V-n diagram",
    "vn_gusts": "Gust lines", "vn_gust_vc": "Derived gust velocity at V_C", "vn_gust_vd": "Derived gust velocity at V_D",
    "vn_pull_up_rate": "Pitch rate of the steady pull-up", "survey_mach": "Mach number of the cases",
    "survey_mach_step": "Mach step",
    "aero_deck": "Aero deck (Nastran or ZAERO)", "aero_deck_trim": "TRIM card id", "aero_deck_flutter": "FLUTTER card id", "aero_deck_ase": "ASE card id", "aero_deck_gloads": "GLOADS card id", "nz_limit": "Limit load factor",
    "command_table": "Command time history", "actuator": "Actuator model", "t_end": "Simulation end time",
    "dt": "Time step", "v_a": "Maneuvering speed", "checked_direction": "Checked maneuver direction",
    "pitch_amplitude_deg": "Pitch amplitude", "plunge_amplitude": "Plunge amplitude",
    "reduced_frequency": "Reduced frequency", "phase_deg": "Pitch-plunge phase", "ncycles": "Number of cycles",
    "gust_length": "Gust gradient", "free_wake": "Free (force-free) wake", "wake_length": "Wake truncation length",
    "chord_steps": "Time steps per panel passage", "section_b": "Semi-chord b", "section_a": "Elastic axis a",
    "section_c": "Hinge line c", "section_mass": "Wing (pitching) mass", "section_total_mass": "Total plunging mass",
    "section_span": "Effective span", "section_x_alpha": "Pitch static unbalance",
    "section_x_beta": "Flap static unbalance", "section_r_alpha2": "Pitch radius of gyration squared",
    "section_r_beta2": "Flap radius of gyration squared", "section_f_h": "Plunge frequency",
    "section_f_alpha": "Pitch frequency", "section_f_beta": "Flap frequency",
    "section_zeta": "Section damping ratios", "nonlinearity": "Nonlinearity type",
    "freeplay_deg": "Freeplay half-gap", "inner_stiffness_ratio": "Stiffness ratio inside the gap",
    "freeplay_dof": "Freeplay coordinate", "section_flap": "Section with flap",
    "preload_deg": "Preload", "tm_velocities": "Time-marching check speeds",
    "lco_harmonics": "Number of harmonics",
    "initial_deflection_deg": "Initial deflection", "nonlinear_residual": "Add residual (static) vectors",
    "nonlinear_check_tol": "Modal-basis check tolerance", "nonlinear_scan": "Stiffness ratio scan",
    "alpha0": "Steady angle of attack", "probe_node": "Probe grid", "probe_comp": "Probe component",
    "scan_velocities": "Speeds of the stiffness scan", "actuator_frequency": "Actuator bandwidth",
    "actuator_damping": "Actuator damping ratio", "sensors": "Sensors in the loop",
    "feedback_gains": "Feedback gains", "gust_amplitude": "Gust amplitude", "rfa": "Rational function approximation",
    "rfa_max_error": "RFA error limit", "required_gm_db": "Required gain margin", "margins_method": "Margin calculation",
    "required_pm_deg": "Required phase margin", "loop_cut": "Loop break points",
    "statespace_velocities": "Speeds of the state-space export", "response_signal": "Input added to signal",
    "response_input": "Input shape", "response_amplitude": "Step size", "response_table": "Input table t, u",
    "ss_file": "State-space file", "rotor_blades": "Number of blades", "rotor_radius": "Rotor radius",
    "rotor_chord": "Blade chord", "rotor_root_cutout": "Blade root cutout", "rotor_lift_slope": "Section lift slope",
    "rotor_cd0": "Section profile drag coefficient", "rotor_cl_max": "Section lift coefficient limit",
    "rotor_twist_deg": "Blade twist", "rotor_rpm": "Rotor speed", "rotor_polar_inertia": "Rotor polar inertia",
    "rotor_mass": "Rotor mass", "rotor_thrust": "Trim thrust", "rotor_torque": "Trim shaft torque",
    "collective_deg": "Fixed collective at 0.75 R",
    "rotor_inflow": "Induced inflow model", "rotor_aero": "Blade section aerodynamics",
    "rotor_lift_slope_correction": "Finite-blade lift-slope correction",
    "rotor_compressibility": "Rotor compressibility correction", "rotor_sound_speed": "Speed of sound (rotor)",
    "rotor_unsteady": "Rotor unsteady lift", "rotor_n_radial": "Radial integration points",
    "rotor_n_azimuth": "Azimuth stations per revolution", "pivot_distance": "Pivot to hub distance",
    "rotor_tip_end": "Lifting blade tip end", "rotor_flap": "Blade flapping",
    "rotor_flap_offset": "Flap hinge offset (e / R)", "rotor_blade_mass": "Blade mass",
    "rotor_blade_static_moment": "Blade static moment about the hinge",
    "rotor_blade_inertia": "Blade inertia about the hinge", "rotor_flap_spring": "Flap spring",
    "rotor_flap_damping": "Flap damping ratio", "rotor_delta3_deg": "Pitch-flap coupling angle delta 3",
    "pivot_distance_yaw": "Yaw axis to hub distance", "pivot_distance_roll": "Roll axis to hub distance",
    "pylon_yaw_damping": "Yaw damping ratio", "pylon_roll_damping": "Roll damping ratio",
    "pylon_pitch_stiffness": "Pylon pitch stiffness", "pylon_yaw_stiffness": "Pylon yaw stiffness",
    "pylon_roll_stiffness": "Mast roll stiffness", "pylon_pitch_inertia": "Pitch inertia about pivot",
    "pylon_yaw_inertia": "Yaw inertia about pivot", "pylon_roll_inertia": "Roll inertia about pivot",
    "pylon_damping": "Pylon damping ratio", "rotor_twist_table": "Blade twist table",
    "rotor_lag": "Blade lag", "rotor_lag_offset": "Lag hinge offset (e / R)",
    "rotor_lag_static_moment": "Blade static moment about the lag hinge",
    "rotor_lag_inertia": "Blade inertia about the lag hinge", "rotor_lag_spring": "Lag spring",
    "rotor_lag_frequency": "Rotating lag frequency", "rotor_lag_frequency_table": "Lag frequency table",
    "rotor_lag_damping": "Lag damping ratio", "rotor_lag_damping_basis": "Lag damping reference",
    "rotor_speed_dof": "Rotor speed freedom",
    "rotor_drive_stiffness": "Drive-train stiffness", "rotor_drive_damping": "Drive-train damping",
    "support": "Hub support", "wing_pylon_mass": "Pylon mass", "wing_pylon_cg": "Pylon centre of gravity",
    "wing_pylon_inertia": "Pylon inertias", "wing_span": "Wing semi-span", "wing_chord": "Wing chord",
    "wing_lift_slope": "Wing lift slope", "wing_cl0": "Wing trim lift coefficient",
    "wing_cd0": "Wing drag coefficient", "wing_ac_offset": "Wing aerodynamic centre offset",
    "wing_bending_exponent": "Wing bending shape exponent", "wing_torsion_exponent": "Wing torsion shape exponent",
    "whirl_coupling": "Airframe coupling", "rpm_range": "Rotor speed sweep",
    "map_scales": "Mount stiffness map scales", "map_modes": "Modes scaled by the map",
    "rotor_mirror_sense": "Rotation sense of the mirrored rotor", "in_vacuo": "In vacuo (no aerodynamics)",
    "load_file": "Load table file", "response_nodes": "Response nodes", "response_dofs": "Response components",
    "store_node": "Attachment node", "store_at": "Attachment point", "store_mass": "Store mass",
    "store_cg": "Store c.g. offset", "store_inertia": "Store inertia", "release_time": "Release time",
    "store_in_model": "Store included in the modes",
}
# example values of a three-number range, in the order from, to, number of points
KEY_EXAMPLE = {"velocities": "10, 300, 146", "gust_gradients": "9, 107, 10", "alphas": "-2, 10, 7"}
# what an EMPTY three-number range field means, in numbers (from, to, points) and in words; the gradients that a
# run really used are in the result (gust_gradients_run)
KEY_EMPTY_MEANS = {
    "gust_gradients": {"from": 9.144, "to": 106.68, "points": 8, "spacing": "geometric", "unit": "m",
                       "text": "8 gradients spaced geometrically from 9.144 m to 106.68 m (30 to 350 ft); "
                               "3 more rounds of bisection around the worst gradient are added by the gradient "
                               "refinement"},
}

TYPE_WORDS = {"int": "whole number", "float": "number", "bool": "yes / no value",
              "vec": "list of two or three numbers", "path": "file path", "str": "text", "list": "list"}


# the row families of the indexed keys (surface1, sensor2, ...): one name for the family, the number is added
INDEXED_LABELS = {
    "surface": "Surface", "control": "Control", "control_link": "Control link", "station": "Station", "body": "Body",
    "incidence": "Incidence", "twist": "Twist", "airfoil": "Airfoil", "twist_axis": "Twist axis",
    "thickness_section": "Section thickness", "variation": "Variation", "asym_mass": "Store on one side", "nonlinear": "Nonlinear element",
    "chord_spacing": "Chordwise box division", "span_spacing": "Spanwise box division", "attach": "Attached surfaces",
    "spline_axis": "Spline beam axis", "body_sections": "Body section table", "body_grids": "Body spline grids",
    "body_flow": "Body inlet and base",
    "actuator": "Actuator", "sensor": "Sensor", "element": "Element", "schedule": "Gain schedule", "rotor": "Rotor",
    "wing_mode": "Wing mode",
    "load": "Load", "command": "Control command", "store": "Store", "applied_force": "Applied force", "effector": "Force effector", "control_schedule": "Control schedule",
    "flight_case": "Flight case", "aero_derivative": "Given derivative",
}


def has_label(key: str) -> bool:
    """True when the key (or the family of an indexed key) has its own plain name, not one derived from the key."""
    if key in FIELD_LABELS:
        return True
    m = re.match(r"^([a-z_]+?)(\d+)$", key)
    return bool(m and m.group(1) in INDEXED_LABELS)


def label(key: str) -> str:
    """Plain name of a config key for a message ('velocity' -> 'Flight speed')."""
    if key in FIELD_LABELS:
        return FIELD_LABELS[key]
    m = re.match(r"^([a-z_]+?)(\d+)$", key)
    if m:                                       # sensor1 -> Sensor 1
        fam = INDEXED_LABELS.get(m.group(1)) or m.group(1).replace("_", " ").capitalize()
        return f"{fam} {m.group(2)}"
    return key.replace("_", " ").capitalize()


def unit_of(desc: str) -> str:
    """The first '[unit]' of a help text ('' when none); '[, Ixy, Ixz]' is an optional part, not a unit."""
    m = re.search(r"\[(?!\s*,)([^\]]+)\]", desc or "")
    return m.group(1) if m else ""


def _source(spec: str):
    import importlib
    mod, name = spec.split(":")
    return getattr(importlib.import_module("flaap." + mod), name)


def values(key: str) -> tuple[str, ...]:
    """The accepted values of a choice key (the single source the validators and the forms read)."""
    src = VALUE_SOURCES.get(key)
    if src:
        v = _source(src)
        return tuple(str(x) for x in (v.keys() if isinstance(v, dict) else v))
    return tuple(CHOICE_DESC.get(key, {}))


#: values of a key that are second names of another value: valid in a config, not offered twice in Studio
SAME_CHOICE = {"spline": {"tps": "ips", "rbf": "ips"}}


def choice_info(key: str) -> list[dict]:
    """[{value, desc}] of a choice key, in the order of values()."""
    d = CHOICE_DESC.get(key, {})
    out = [{"value": v, "desc": d.get(v, "")} for v in values(key)]
    for v in OPEN_VALUES.get(key, ()):
        out.append({"value": v, "desc": OPEN_DESC.get((key, v), "")})
    return out


def row_values(kind: str, field: str) -> tuple[str, ...]:
    src = ROW_SOURCES.get((kind, field))
    if src:
        return tuple(_source(src))
    return tuple(ROW_CHOICES.get(kind, {}).get(field, {}))


def choice_message(key: str, got, choices=None) -> str:
    """Plain 'not an available choice' message of a choice key (same words everywhere)."""
    ch = tuple(choices) if choices is not None else values(key)
    return f"{label(key)} {got!r} is not an available choice. Choose one of: {', '.join(ch)}."


def range_example(key: str) -> str:
    """Hint of a from, to, count range: a sensible example of that quantity and the config line."""
    ex = KEY_EXAMPLE.get(key, "")
    if not ex:
        return f"{key} <from>, <to>, <number of points>"
    return f"e.g. {ex}   (config line: {key} {ex})"


def required_message(key: str, desc: str = "") -> str:
    """'Flight speed is required (m/s).' - the plain name of the field and its unit."""
    u = unit_of(desc)
    return f"{label(key)} is required" + (f" ({u})." if u else ".")


def type_hint(key: str, typ: str) -> str:
    ex = {"int": "3", "float": "1.5", "bool": "true", "vec": "0.0, 0.0, 1.0", "path": "path/to/file"}.get(typ, "<value>")
    return syntax_hint(f"{key} {ex}")


# route -> key -> "module:NAME": a route that accepts fewer values than the key's full set
ROUTE_VALUE_SOURCES = {("uvlm", "gust_shape"): "gust_shapes:UVLM_SHAPES"}
# columns of a pairs / triples value (the form draws a small table)
COLUMNS = {
    "trim_constraints": [{"name": "Load", "refers_to": "station_loads"}, {"name": "Minimum", "unit": "N, N m, Pa"}, {"name": "Maximum", "unit": "N, N m, Pa"}],
    "trim_load_weights": [{"name": "Load", "refers_to": "station_loads"}, {"name": "Scale", "unit": "N, N m, Pa"}],
    "trim_links": [{"name": "Control", "refers_to": "controls"}, {"name": "Follows", "refers_to": "trim_variables"},
                   {"name": "Ratio"}],
    "deflections": [{"name": "Control", "refers_to": "controls"}, {"name": "Deflection", "unit": "deg"}],
    "control_limits": [{"name": "Variable", "refers_to": "trim_variables"}, {"name": "Minimum", "unit": "deg"},
                       {"name": "Maximum", "unit": "deg"}],
    "trim_fixed": [{"name": "Variable", "refers_to": "trim_variables"}, {"name": "Value", "unit": "deg, deg/s"}],
}


def route_values(key: str, route: str | None = None) -> tuple[str, ...]:
    src = ROUTE_VALUE_SOURCES.get((route, key))
    if src:
        return tuple(str(x) for x in _source(src))
    return values(key)


# ----------------------------------------------------------------------------------------------------------
# fields that matter only for one choice of another field (Studio hides the field otherwise)
# ----------------------------------------------------------------------------------------------------------
# key -> {other_key: [values]}: the key is read only when every other_key has one of its values (several other
# keys: all must hold).  Every row below is the rule the validators or the route code apply (the warnings
# "... is only read with ..." / "... is ignored" and the branches of the route functions); nothing here is a
# new rule.  Keys that depend on the aero method (specs.AERO_METHOD_KEYS) are added from that table.  Rules on
# the mode of a route (RouteSpec.mode_keys) and on the structure type (specs.KEY_STRUCTURES) are not repeated.
_CORRECTING = ["pressure", "downwash", "additive"]
_SYMMETRIC = ["symmetric", "antisymmetric"]
SHOWN_WHEN: dict[str, dict[str, list]] = {
    # gust
    "gust_ncycles": {"gust_shape": ["sine"]},
    "gust_profile_file": {"gust_shape": ["table"]},
    "gust_psd_table": {"gust_psd": ["table"]}, "gust_psd_file": {"gust_psd": ["table"]},
    "gust_psd_interp": {"gust_psd": ["table", "deck"]},
    # flutter sweep path (flutter_spec.flutter_param_rules)
    "altitudes": {"sweep": ["altitude"]},
    "sweep_pairs": {"sweep": ["pairs"]},
    "aero_deck": {"structure": ["nastran"]}, "aero_deck_trim": {"structure": ["nastran"]}, "aero_deck_flutter": {"structure": ["nastran"]},      # an error elsewhere
    "aero_deck_ase": {"structure": ["nastran"]}, "aero_deck_gloads": {"structure": ["nastran"]},
    "refine_matched_mach": {"sweep": ["mach"]},
    "pair_type": {"sweep": ["pairs"]},
    "velocities": {"sweep": ["speed", "mach"]},
    "density": {"sweep": ["speed", "mach", "pairs"]}, "altitude": {"sweep": ["speed", "mach", "pairs"]},
    "sensitivity_fd": {"sensitivity": [True]},
    # controller synthesis (synthesis_spec.synthesis_rules: CFG-KEY-003 warnings)
    "synthesis_gamma": {"synthesis_method": ["hinf"]},
    "synthesis_process_noise": {"synthesis_method": ["lqg"]},
    "synthesis_measurement_noise": {"synthesis_method": ["lqg"]},
    # net loads (loads_spec CFG-LOADS-002)
    "loads_method": {"loads_output": [True]},
    "loads_hull_sets": {"loads_output": [True], "critical_load_sets": [True]},
    "loads_all_sets": {"loads_output": [True], "critical_load_sets": [True]},
    "loads_all_gradients": {"loads_output": [True]},
    "critical_load_sets": {"loads_output": [True]},
    "stress_allowable": {"element_stress": [True]}, "stress_outputs": {"element_stress": [True]},
    # AIC correction (aero_db_spec CFG-AERODB-010 and the source / unsteady branches of aero_db)
    **{k: {"aic_correction": _CORRECTING} for k in (
        "aic_correction_source", "aic_correction_level", "aic_correction_min", "aic_correction_max",
        "aic_correction_unsteady", "aic_correction_modes")},
    "aic_correction_file": {"aic_correction": _CORRECTING, "aic_correction_source": ["file"]},
    "aic_correction_motion": {"aic_correction": _CORRECTING, "aic_correction_source": ["file"]},
    "aic_correction_thickness": {"aic_correction": _CORRECTING, "aic_correction_source": ["tsd"]},
    "aic_correction_tsd_grid": {"aic_correction": _CORRECTING, "aic_correction_source": ["tsd"]},
    "aic_correction_k_list": {"aic_correction": _CORRECTING, "aic_correction_source": ["tsd"],
                              "aic_correction_unsteady": ["linear"]},
    # aero method details
    "piston_coefficients": {"piston_order": [3]},
    "tsd_ptc_maxiter": {"tsd_ptc": [True]},
    "tsd_pml_frac": {"tsd_pml": [True]}, "tsd_pml_sigma": {"tsd_pml": [True]},
    "tsd_interaction_rank": {"tsd_interaction": [True]},
    # hinge nonlinearity (ext_routes._nonlinearity: bilinear reads the inner stiffness, preloaded the preload)
    "inner_stiffness_ratio": {"nonlinearity": ["bilinear"]},
    "preload_deg": {"nonlinearity": ["preloaded"]},
    # aeroservoelastic response input (ase_routes)
    "response_table": {"response_input": ["table"]},
    "response_amplitude": {"response_input": ["step"]},
    # structure
    "element": {"fe_type": ["solid"]},
    "mode_symmetry": {"symmetry": _SYMMETRIC},
    "spline_bulk": {"structure": ["nastran"]},
    # whirl flutter
    # load survey
    **{k: {"survey_source": ["vn", "both"]} for k in (
        "vn_mass", "vn_wing_area", "vn_cl_max", "vn_cl_min", "vn_nz_max", "vn_nz_min", "vn_vc", "vn_vd",
        "vn_altitudes", "vn_gusts", "vn_pull_up_rate")},
    **{k: {"survey_source": ["vn", "both"], "vn_gusts": [True]} for k in (
        "vn_chord", "vn_lift_slope", "vn_gust_vc", "vn_gust_vd")},
    "survey_mach_step": {"survey_mach": ["flight"]},
    "dynamic_k": {"dynamic_derivatives": [True]},
    "rotor_sound_speed": {"rotor_compressibility": ["prandtl_glauert"]},
    "rotor_flap_offset": {"rotor_flap": ["hinged"]},
    **{k: {"rotor_flap": ["hinged", "gimballed"]} for k in (
        "rotor_blade_mass", "rotor_blade_static_moment", "rotor_blade_inertia", "rotor_flap_spring",
        "rotor_flap_damping", "rotor_delta3_deg")},
    "rotor_mirror_sense": {"symmetry": _SYMMETRIC},
    **{k: {"rotor_lag": ["hinged"]} for k in (
        "rotor_lag_offset", "rotor_lag_static_moment", "rotor_lag_inertia", "rotor_lag_spring", "rotor_lag_frequency",
        "rotor_lag_frequency_table", "rotor_lag_damping", "rotor_lag_damping_basis")},
    "rotor_lag": {"rotor_flap": ["hinged", "gimballed"]},
    **{k: {"rotor_speed_dof": ["drivetrain"]} for k in ("rotor_drive_stiffness", "rotor_drive_damping")},
    **{k: {"support": ["wing_modes"]} for k in (
        "wing_pylon_mass", "wing_pylon_cg", "wing_pylon_inertia", "wing_span", "wing_chord", "wing_lift_slope",
        "wing_cl0", "wing_cd0", "wing_ac_offset", "wing_bending_exponent", "wing_torsion_exponent")},
    # switches
    "animation": {"plots": [True]},
}
# route -> key -> the same map (a key that means something else in another route)
_FE_STRUCTURES = ["goland", "goland_ctrl", "agard445", "demo_aircraft", "plate", "nastran", "ansys", "openradioss",
                  "openradioss_eig", "calculix", "geometry", "stl", "gmsh", "legacy", "unv", "nastran_pch",
                  "nastran_op2", "abaqus", "modal_txt", "zaero_fre", "beam"]
ROUTE_SHOWN_WHEN: dict[str, dict[str, dict[str, list]]] = {
    "transient": {k: {"in_vacuo": [False]} for k in ("velocity", "mach", "altitude", "density")},
    # freeplay: the modal-basis keys are read only on a builder structure (ext_routes.route_freeplay ->
    # nonlinear_routes.route_freeplay_general); the built-in plants section / goland_flap do not read them
    "freeplay": {**{k: {"structure": ["section"]} for k in ("freeplay_dof", "section_flap")},
                 **{k: {"structure": _FE_STRUCTURES}
                 for k in ("nonlinear_residual", "nonlinear_check_tol", "nonlinear_scan", "scan_velocities",
                           "alpha0", "probe_node", "probe_comp", "mach", "altitude", "ground_height",
                           "speed_of_sound", "nlag")}},
    # the same plants in ase: incompressible aerodynamics of their own and a density of their own; the altitude only
    # sets the turbulence intensity of goland_flap (ase_routes._m_turbulence)
    "ase": {**{k: {"structure": _FE_STRUCTURES} for k in (
                "mach", "ground_height", "speed_of_sound", "control_mass", "hinge_inertia", "hinge_static_moment",
                "hinge_dof", "hinge_frequency", "hinge_stiffness", "hinge_damping", "nonlinear_residual",
                "nonlinear_check_tol", "margins_method", "rfa", "rfa_max_error", "nlag")},
            "altitude": {"structure": _FE_STRUCTURES + ["goland_flap"]}},
    # whirl: the pylon springs carry the hub only with support pylon; with support wing_modes the wing modes do
    # (whirl_spec CFG-WHIRL-048 "not read with support wing_modes")
    "whirl": {**{k: {"support": ["pylon"]} for k in (
        "pylon_pitch_stiffness", "pylon_yaw_stiffness", "pylon_roll_stiffness", "pylon_pitch_inertia",
        "pylon_yaw_inertia", "pylon_roll_inertia", "pylon_damping", "pylon_yaw_damping", "pylon_roll_damping",
        "pivot_distance_yaw")},
        # in_vacuo true: the air loads are left out, so the keys that only the blade / wing-strip aerodynamics and
        # the thrust trim read are not used
        **{k: {"in_vacuo": [False]} for k in (
            "density", "altitude", "rotor_root_cutout", "rotor_lift_slope", "rotor_cd0", "rotor_cl_max",
            "rotor_twist_deg", "rotor_twist_table", "rotor_inflow", "rotor_aero", "rotor_lift_slope_correction",
            "rotor_compressibility", "rotor_unsteady", "rotor_n_radial", "rotor_n_azimuth", "rotor_tip_end",
            "rotor_thrust", "rotor_torque", "collective_deg", "wing_lift_slope", "wing_cl0", "wing_cd0",
            "wing_ac_offset", "wing_bending_exponent", "wing_torsion_exponent")}},
}
# value of a condition key that is not set and has no default in the route (what the code takes then)
SHOWN_UNSET: dict[str, object] = {
    "survey_source": "vn", "gust_shape": "1-cos", "sweep": "speed", "sensitivity": False, "loads_output": False, "aic_correction": "none",
    "aic_correction_source": "file", "aic_correction_unsteady": "none", "piston_order": 2, "tsd_ptc": True, "tsd_pml": True, "tsd_interaction": False,
    "nonlinearity": "freeplay", "response_input": "step", "fe_type": "shell", "symmetry": "none",
    "structure": "goland", "rotor_compressibility": "none", "rotor_flap": "rigid", "rotor_lag": "none",
    "rotor_speed_dof": "fixed", "support": "pylon", "in_vacuo": False, "plots": True, "aero_method": "auto",
}

# key -> the keys that must all have a value for it to be read (a stored-table file names what its companions describe):
# the Mach and reduced frequencies of a Nastran QHH file mean nothing without the file
SHOWN_WHEN_SET: dict[str, list[str]] = {
    "qhh_k_list": ["qhh_file"], "qhh_mach": ["qhh_file"],
    "gaf_replace_k": ["gaf_replace_file"], "gaf_replace_mach": ["gaf_replace_file"],
    "mach_densities": ["mach_list"], "matched_alt_range": ["mach_list"],
    "tsd_beta": ["tsd_increment"], "tsd_interaction": ["tsd_increment"], "tsd_interaction_rank": ["tsd_increment"],
    **{k: ["tsd_mean_file"] for k in ("tsd_mean_grid", "tsd_mean_axes", "tsd_mean_scale", "tsd_mean_shift")},
    "tsd_reynolds_length": ["tsd_reynolds"], "tsd_transition": ["tsd_reynolds"],
    **{k: ["tsd_pitch_k"] for k in ("tsd_pitch_deg", "tsd_pitch_axis_x", "tsd_pitch_order", "tsd_pitch_reuse_lu")},
    # flexible wing of the static aero (specs._elastica_options)
    **{k: ["elastica_ei"] for k in ("elastica_gj", "elastica_ea")},
    **{k: ["elastica_ei", "elastica_gj"] for k in (
        "elastica_polar", "elastica_alpha_cl", "elastica_mass", "elastica_inertia", "elastica_duration")},
    **{k: ["elastica_ei", "elastica_duration"] for k in ("elastica_steps", "elastica_damping")},
    "elastica_lag": ["elastica_ei", "elastica_polar", "elastica_duration"],
    "nx": ["rigid_body_axes"], "trim_drag": ["rigid_body_axes"],         # read with surge in that list only
    "mass_matrix_name": ["mass_matrix_file"],
    **{k: ["hinge_dof"] for k in ("hinge_frequency", "hinge_stiffness", "hinge_damping")},
}
# route -> mode -> key -> the keys that must have a value for that mode to read it (the other modes always do):
# the steady TSD flow needs mode shapes only for the wing deformed by its own lift
_HINGE_MASS = {k: ["hinge_dof"] for k in ("control_mass", "hinge_inertia", "hinge_static_moment")}
MODE_SHOWN_WHEN_SET: dict[str, dict[str, dict[str, list[str]]]] = {
    # the mass of a control enters through its hinge DOF (a commanded control loads the structure with it in ase and
    # transient; without either: specs._lacking)
    "flutter": {m: _HINGE_MASS for m in ("pk", "k", "p", "g", "all", "gaf", "uq")},
    "gust": {m: _HINGE_MASS for m in ("discrete", "continuous", "matched_filter")},
    "tsd": {"steady": {k: ["tsd_static_q"] for k in (
        "nmodes", "spline", "spline_scope", "spline_parts", "spline_tol", "spline_nodes", "spline_bulk", "mode_symmetry")}},
}
# key -> the keys whose value replaces it (builder.k_values: an explicit k_list ignores kmax and nk)
HIDDEN_WHEN_SET: dict[str, list[str]] = {"kmax": ["k_list"], "nk": ["k_list"],
                                         # sections along the span give thickness and camber themselves
                                         "tsd_thickness": ["tsd_sections", "tsd_mean_file"],
                                         "tsd_camber": ["tsd_sections", "tsd_mean_file"],
                                         # the steady flow of a CFD file replaces the steady TSD solution
                                         **{k: ["tsd_mean_file"] for k in (
                                             "tsd_sections", "alpha", "alphas", "tsd_alpha", "tsd_beta", "tsd_reynolds", "tsd_static_q", "tsd_tol",
                                             "tsd_maxiter", "tsd_ptc", "tsd_ptc_maxiter", "tsd_section2d",
                                             "tsd_pitch_k")},
                                         # whirl: rpm_range sweeps the rotor speed at the one `velocity`
                                         "velocities": ["rpm_range"]}
# ... but not in these modes (whirl / airframe runs the speed sweep and the rotor speed sweep)
HIDDEN_NOT_IN_MODE: dict[str, list[str]] = {"velocities": ["airframe"]}

# key -> condition key of shown_when -> keys that make the condition hold too when they have a value: the trimmed
# flight of initial_trim writes net loads without loads_output (:func:`shown_or_set` adds the tsd_ keys)
ALSO_MET: dict[str, dict[str, list[str]]] = {"loads_method": {"loads_output": ["initial_trim"]}}

# key -> the panel Studio should list it under (a catalogue dict has no name of its own; the key entry of
# /api/models carries this as "group", None when the key has no entry here)
KEY_GROUP: dict[str, str] = {
    **{k: "V-n diagram and load survey" for k in (
        "survey_source", "survey_mach", "survey_mach_step", "vn_mass", "vn_wing_area", "vn_chord", "vn_cl_max",
        "vn_cl_min", "vn_lift_slope", "vn_nz_max", "vn_nz_min", "vn_vc", "vn_vd", "vn_altitudes", "vn_gusts",
        "vn_gust_vc", "vn_gust_vd", "vn_pull_up_rate")},
    **{k: "Flexible wing (bending and twist)" for k in (
        "elastica_ei", "elastica_gj", "elastica_ea", "elastica_polar", "elastica_alpha_cl", "elastica_mass",
        "elastica_inertia", "elastica_duration", "elastica_steps", "elastica_damping", "elastica_lag")},
    **{k: "Forced pitch oscillation (TSD)" for k in ("tsd_pitch_k", "tsd_pitch_deg", "tsd_pitch_axis_x",
                                                     "tsd_pitch_order", "tsd_pitch_reuse_lu")},
    **{k: "Element stresses" for k in ("element_stress", "stress_allowable", "stress_outputs")},
    **{k: "Files next to the modes" for k in ("mass_matrix_file", "mass_matrix_name", "mode_stress_file",
                                              "modal_matrices_file")},
    **{k: "Uncertainty (Monte-Carlo)" for k in ("uq_samples", "uq_seed", "uq_stiffness_cov", "uq_frequency_cov")},
    **{k: "Controller synthesis" for k in ("synthesis_method", "synthesis_q", "synthesis_r", "synthesis_gamma",
                                          "synthesis_process_noise", "synthesis_measurement_noise")},
}

_ROUTE_INFO: dict = {}


def _route_info(route: str):
    """(known keys, defaults, aero_method is read by some mode) of a route, read once (specs imports this module, so the import is lazy)."""
    if route not in _ROUTE_INFO:
        from . import specs
        sp = specs.ROUTES.get(route)
        _ROUTE_INFO[route] = ((frozenset(sp.known_keys), dict(sp.defaults), sp.mode_keys.get("aero_method") != ())
                              if sp is not None else (None, {}, True))
    return _ROUTE_INFO[route]


def shown_when(key: str, route: str | None = None) -> dict | None:
    """{other_key: [values]} under which ``key`` is read, or None (always relevant).  With a ``route`` the
    conditions on keys that route does not have are dropped (the key is then judged by the others)."""
    rules: dict[str, list] = {}
    rules.update({c: list(v) for c, v in SHOWN_WHEN.get(key, {}).items()})
    rules.update({c: list(v) for c, v in ROUTE_SHOWN_WHEN.get(route, {}).get(key, {}).items()})
    from . import specs
    need = specs.AERO_METHOD_KEYS.get(key)
    if need:
        # auto above M = 1 is zona7 (the same reading as the CFG-KEY-003 check)
        rules["aero_method"] = list(need) + (["auto"] if "zona7" in need and "auto" not in need else [])
    if route in ("ase", "freeplay") and "structure" not in rules:
        from .nonlinear_spec import builder_only
        if key in builder_only():
            rules["structure"] = list(_FE_STRUCTURES)
        elif key in ("nmodes", "damping"):                # the section has its three DOF and Conner's damping
            rules["structure"] = _FE_STRUCTURES + ["goland_flap"]
    if route is not None:
        known, _, am_read = _route_info(route)
        if known is not None:
            rules = {c: v for c, v in rules.items() if c in known and (c != "aero_method" or am_read)}
    return rules or None


def shown_when_unset(key: str, route: str | None = None) -> dict | None:
    """{condition key: value} to take for a condition key of ``shown_when(key, route)`` that is not set in the
    config and has no default in the route (the default of the route comes first)."""
    sw = shown_when(key, route)
    if not sw:
        return None
    defaults = _route_info(route)[1] if route is not None else {}
    out = {c: SHOWN_UNSET[c] for c in sw if c not in defaults and c in SHOWN_UNSET}
    return out or None


def shown_when_set_by_mode(key: str, route: str | None = None) -> dict | None:
    """{mode: [other_key, ...]}: like :func:`shown_when_set`, for one mode of the route only; None = no such rule."""
    return {m: list(rows[key]) for m, rows in MODE_SHOWN_WHEN_SET.get(route, {}).items() if key in rows} or None


def shown_when_set(key: str, route: str | None = None) -> list | None:
    """[other_key, ...] that must all have a value (be set in the config) for ``key`` to be read, or None.  With a
    ``route`` the keys that route does not have are dropped; a key whose companions are all dropped is always shown."""
    need = SHOWN_WHEN_SET.get(key)
    if not need:
        return None
    if route is not None:
        known = _route_info(route)[0]
        if known is not None:
            need = [c for c in need if c in known]
    return list(need) or None


def shown_or_set(key: str, route: str | None = None) -> dict | None:
    """{condition key of :func:`shown_when`: [other_key, ...]}: the condition holds too when one of the others has a
    value.  The TSD keys are read by ``aero_method tsd`` and by the TSD regions of ``tsd_increment``."""
    sw = shown_when(key, route) or {}
    out = {c: list(v) for c, v in ALSO_MET.get(key, {}).items()}
    from . import specs
    if key.startswith("tsd_") and key != "tsd_panel_loads" and specs.AERO_METHOD_KEYS.get(key) == ("tsd",):
        out["aero_method"] = ["tsd_increment"]
    known = _route_info(route)[0] if route is not None else None
    out = {c: [k for k in v if known is None or k in known] for c, v in out.items() if c in sw}
    return {c: v for c, v in out.items() if v} or None


def _has_value(x) -> bool:
    return x not in (None, "", []) and str(x).strip().lower() != "none"


def why_unused(key: str, vals: dict, route: str) -> tuple | None:
    """Why a run with the values ``vals`` (defaults included) does not read ``key``, by the conditions of this module:
    ``("needs", other)`` = other has no value, ``("replaced", other)`` = other takes its place, ``("choice", other,
    allowed, value)`` = other has a value for which the key is not read; None = the key is read.  Studio applies the
    same conditions (``choiceOff`` in method_keys.js)."""
    mode = str(vals.get("mode"))
    by_mode = (shown_when_set_by_mode(key, route) or {}).get(mode, [])
    for k in [*(shown_when_set(key, route) or ()), *by_mode]:
        if not _has_value(vals.get(k)):
            return ("needs", k)
    if mode not in HIDDEN_NOT_IN_MODE.get(key, ()):
        for k in HIDDEN_WHEN_SET.get(key, ()):
            if _has_value(vals.get(k)):
                return ("replaced", k)
    unset = shown_when_unset(key, route) or {}
    if "survey_source" in unset:                          # flight case rows or the V-n diagram: what the run takes
        from .trim_ext_spec import survey_source
        unset = dict(unset, survey_source=survey_source(vals))
    also = shown_or_set(key, route) or {}

    def norm(x):
        return str(x).strip().lower()

    for k, allowed in (shown_when(key, route) or {}).items():
        v = unset.get(k) if vals.get(k) is None else vals[k]
        if norm(v) not in map(norm, allowed) and not any(_has_value(vals.get(o)) for o in also.get(k, ())):
            return ("choice", k, list(allowed), v)
    return None


# The value a run uses for a choice that is not set, where no RouteSpec default says so (the code reads the key with
# ``get(key, value)``; tests/test_studio_key_conditions.py compares).  Studio shows "(default: ...)" instead of "(not set)".
UNSET_CHOICE: dict[str, str] = {
    "unsupported_cards": "error", "nastran_laminate_shear": "energy", "nastran_corner_thickness": "mean",
    "nastran_dampers": "include", "nastran_reduction": "none", "spline_parts": "separate", "rigid_body_shapes": "ideal", "struct_mirror": "none", "element": "tet10", "op2_backend": "auto",
    "control_hinge_axis": "streamwise", "piston_coefficients": "piston", "thickness_sweep": "normal",
    "strip_theodorsen": "exact",
    "tsd_coefficients": "classic", "tsd_flux_scheme": "murman", "gaf_mach_interp": "none",
    "aic_correction": "none", "aic_correction_source": "file", "aic_correction_level": "strip",
    "aic_correction_unsteady": "none", "align_wakes": "auto", "body_caps": "auto", "body_wake": "none", "body_carry": "none", "body_method": "zona6",
    "body_thickness": "off",
    "sweep": "speed", "pair_type": "density", "sensitivity_fd": "newton", "loads_method": "fsm",
    "gust_shape": "1-cos", "gust_psd": "vonkarman", "gust_method": "rfa", "margins_method": "rfa", "maneuver_method": "rfa",
    "turbulence_method": "auto", "gaf_interp": "cubic", "checked_direction": "both", "freeplay_dof": "beta",
    "rfa": "roger", "response_input": "step", "rotor_compressibility": "none", "rotor_unsteady": "quasi_steady",
    "whirl_coupling": "full", "rotor_mirror_sense": "opposite", "fe_type": "shell",
}

# Studio's "?" text of the keys whose catalogue description is a reference text (file cards, formulas, key names).  The
# catalogue text stays as it is in docs/CONFIGURATION.md; Studio shows the tip instead of it.  Plain sentences: what the
# value is, and what happens when the field is left empty.
KEY_TIP = {
    # files and structure
    "export": "Extra files for other programs: VTK and Tecplot for plots, OP4, MAT and NPZ for matrices, or a Nastran aerodynamic deck.",
    "bulk_file": "The input deck of the same finite-element model. Needed when the result file does not hold the node coordinates. Empty: a deck with the same name next to the result file.",
    "subcase": "Which modes subcase to read when the Nastran file holds several; for the static solution, the subcase "
               "whose loads and supports are solved. Empty: the first one.",
    "plate_supports": "How each edge of the plate is held: root, tip, leading edge (le) or trailing edge (te), or all, "
                      "each free, clamped, or simply supported (simple: no deflection, free to rotate). Replaces the "
                      "clamp. Example: all simple for a panel held on its four edges.",
    "load_set": "The load set of the deck to apply (its FORCE, MOMENT and GRAV cards, or a LOAD card that combines "
                "them). Empty: the LOAD of the subcase.",
    "mode_files": "Folder with the mode shape files (.vtk) when the model file is only the listing.",
    "frequency_file": "File with the natural frequencies or the generalized masses when the model file does not hold them. Empty: the file with the same name next to the model file.",
    "rigid_body_ref": "Point x, y, z the rigid-body motions refer to. Empty: the centre of gravity found from the model.",
    "beam_sweep": "Sweep of the elastic axis, positive aft. The planform is sheared with the beam: chords stay streamwise and the span becomes shorter by cos(sweep). An aft-swept wing washes out as it bends, a forward-swept wing washes in. Empty: no sweep.",
    "spline_bulk": "Nastran or ZAERO deck whose spline cards say which structural nodes move each surface. A surface named after a panel id of the deck (for example wing_1001) uses exactly the nodes of that panel. Empty: the nodes are chosen automatically.",
    "aero_deck": "Aeroelastic deck of Nastran (CAERO1 to CAERO5) or ZAERO (CAERO7, BODY7 ...). Its panels, bodies, control surfaces and splines define the aerodynamic model, so no surfaces have to be entered here. The structure still comes from the structure model file.",
    "aero_deck_ase": "Number of a ZAERO ASE card in the aero deck, or auto for the one of the case control. The flight points of its FLUTTER card and its control system (ASECONT: actuators, sensors, transfer functions, gains, connections) come from the deck; a value or a control-law row entered here replaces the deck's.",
    "aero_deck_gloads": "Number of a ZAERO GLOADS card in the aero deck, or auto for the one of the case control. The flight point of its FLUTTER card and its CGUST Dryden turbulence come from the deck; a value entered here replaces the deck's.",
    "aero_deck_flutter": "Number of a FLUTTER card in the deck, or auto for the one of the case control. Mach number, density or altitude, speeds, reduced frequencies, damping and number of modes come from the deck; a value entered here replaces the deck's.",
    "aero_deck_trim": "Number of a TRIM card in the deck. Its free and fixed variables become the trim case; do not enter them a second time. Velocity, density and Mach number still come from this case. A half model solves only the variables of its own symmetry.",
    "load_file": "Text file with force or moment histories for the loads whose shape is a table: time in the first column, one load per further column. Lines between rows are straight; it is zero before the first row and keeps the last value after the last.",
    "reaction_dofs": "Constraint forces to output, as pairs of a node and a component, for example 11, rz. Needs a structure from a Nastran bulk deck.",
    "monitor_points": "Loads at the monitor points (MONPNT1) defined in the Nastran deck. Automatic computes all of them; off skips them.",
    # transonic solver
    "tsd_le_refine": "How many times finer the chordwise grid is at the leading edge than on average; the number of points stays the same. 4 resolves the suction peak of a round nose at incidence. Empty: 1, equal cells.",
    "tsd_far_cell": "Largest cell at the outer edge of the grid, in root chords. Smaller is more accurate for slender wings and slower. Empty: 1.5; 0 sets no limit.",
    "tsd_section2d": "Solves a wing section instead of a wing: the flow does not change along the span. Needs a rectangular wing without sweep.",
    "tsd_n_up": "Grid points ahead of the wing. Empty: 12.",
    "tsd_n_down": "Grid points behind the wing. Empty: 14.",
    "tsd_n_out": "Grid points outboard of the tip. Empty: 10.",
    "tsd_y_out": "How far the grid reaches beyond the tip, in root chords. Empty: at least 3, more for slender wings.",
    "tsd_ptc": "Goes on with small pseudo-time steps when the normal iteration does not converge. On unless switched off.",
    "tsd_ptc_maxiter": "Most steps the recovery may take. Empty: 150.",
    "tsd_pml": "Absorbs outgoing waves at the edge of the grid so they are not reflected back to the wing. On unless switched off.",
    # aerodynamic tables
    "qhh_file": "Generalized aerodynamic force matrices written by Nastran (OUTPUT4), one per reduced frequency and in the mode order of this case. They replace FLAAP's own aerodynamics.",
    "qhh_k_list": "Reduced frequencies of the matrices, in the order they stand in the file.",
    "gaf_replace_file": "Your own generalized aerodynamic matrices (modes, control surfaces, gust) or single entries of them. They "
                        "replace the computed ones; what the file does not hold stays computed. OUTPUT4 or DMI with the names "
                        "of ZAERO (QHHS0101) or Nastran (QHH001), or a text table.",
    "gaf_replace_k": "Reduced frequency of matrix number 1, 2, 3 ... in the matrix names. The run must compute the same values. "
                     "Not needed for a text table.",
    "gaf_replace_mach": "Mach number of matrix number 1, 2 ... in ZAERO names (QHHS0201 is Mach number 2). Leave empty when the "
                        "file has one Mach number, that of this run.",
    "aero_cache": "Folder that keeps aerodynamic matrices between runs. A changed geometry, Mach number or setting is computed anew. Empty: nothing is kept.",
    "aic_correction_file": "Target file with measured or CFD values: pressure slopes per panel box, or lift slope and centre of pressure per strip. It may hold several Mach numbers. With bodies: the loading of the wing next to the body.",
    "aic_correction_motion": "What moves in the measurement or CFD the target file comes from: pitch (angle of attack), sideslip, a mode number (order of the mode table) or the name of a control surface. The values are per radian of the angle, or per unit of the mode. Empty: pitch.",
    "aic_correction_modes": "Which motions use the correction; the others keep the computed aerodynamics. all, or a list of: elastic, rigid, controls, gust, mode numbers, names of controls. Example: 1, 2 corrects only the first two modes. Empty: all.",
    "aic_correction_min": "Smallest correction factor allowed. Factors that reach a limit are reported. Empty: 0.2.",
    "aic_correction_tsd_grid": "Grid points of the transonic solution that gives the target: along the chord, along the span, normal to the wing. Empty: 24, 10, 22.",
    "aic_correction_k_list": "Reduced frequencies at which the transonic solver computes the target, in increasing order. Needed when the correction varies with frequency.",
    "gaf_interp": "How the aerodynamic forces are interpolated between the tabulated reduced frequencies. Empty: cubic. With only a few frequencies in the table, add more instead of relying on this choice.",
    # flutter speed index
    "fsi_omega_alpha": "Torsion frequency used to make the flutter speed dimensionless. With it the run also gives the flutter speed index for each Mach number. Empty: no speed index.",
    "fsi_mass_density": "Wing mass divided by the reference volume; gives the mass ratio of the flutter speed index.",
    "fsi_b": "Half chord used in the flutter speed index. Empty: the reference semi-chord of the case.",
    # loads
    "loads_output": "Writes the net loads (air loads plus inertia) at the load stations, with their peaks and the loads that occur at the same time.",
    "critical_load_sets": "Writes the nodal loads at each peak as a load file for the finite-element program. Needs a structure with nodal masses.",
    "cload_file": "Name of the file with the aerodynamic nodal loads for the finite-element program. Empty: cload.inp for CalculiX, force.bdf for Nastran.",
    "trim_load_weights": "Loads the trim should keep small, with more free variables than equations. For each one give the load name "
                         "and its scale; a smaller scale counts more. An element stress is typed as text: element110.sa1, 5e7 [Pa].",
    "trim_objective": "Used when there are more free variables than equations: the trim then picks the state with the smallest "
                      "control angles or with the smallest drag.",
    "trim_drag": "Drag of the lifting surfaces in the balance: thrust minus drag = weight times the load factor along the flight path. It is added to the drag values of the given "
                 "derivatives. Used with surge in the rigid-body motions.",
    "lift_mass": "Mass the modelled surfaces must carry: half the aircraft on a half model. The angle of attack is found for this lift. A clamped wing needs this value or an angle of attack.",
    # gust
    "gust_x0": "Streamwise position of the gust front at time zero. Empty: the foremost point of the panels.",
    "gust_psd_table": "Pairs of frequency and power spectral density of the gust velocity, frequencies increasing. The gust has no energy outside the table.",
    "gust_psd_file": "Text file with two columns: frequency and power spectral density of the gust velocity.",
    "gust_psd_interp": "How the table is read between its points: straight lines, or straight lines on logarithmic axes. Empty: straight lines.",
    "turbulence_frequencies": "First frequency, last frequency and number of lines of the response spectrum. Empty: chosen from the highest mode and the turbulence scale.",
    "turbulence_method": "Direct uses the aerodynamic tables at every frequency. State space uses a rational fit and is also needed for a time history. Automatic takes the fit unless its error is above 5 %.",
    "structural_damping_g": "Structural damping of all modes, added to the damping entered above. 0.02 is the same as 1 % of critical damping. Empty: none.",
    "frequency_range": "First frequency, last frequency and step in Hz of the frequency response. Frequency 0 is a static line: a free-flying model has no solution there.",
    "frequency_list": "The frequencies in Hz of the frequency response, increasing. Use this instead of the range for an uneven spacing.",
    "response_nodes": "Structural nodes whose motion is written to the results. Transient loads and frequency response "
                      "also write the nodes where the forces act.",
    "response_dofs": "Directions of the node motion: displacements ux, uy, uz and rotations rx, ry, rz. Empty: uz.",
    # sections, freeplay, control
    "section_total_mass": "Mass that moves in plunge, supports included. Empty: the wing mass.",
    "section_r_alpha2": "Pitch inertia divided by mass and semi-chord squared.",
    "section_r_beta2": "Flap inertia divided by mass and semi-chord squared.",
    "nonlinear_check_tol": "Warns when the retained modes give the nonlinear hinge a flexibility that is off by more than this fraction. Empty: 0.05.",
    "nonlinear_scan": "Stiffness of the nonlinear element for the stability scan, as a fraction of its nominal value: start, stop, number of points. Empty: 0 to 1.2 in 13 points; none leaves the scan out.",
    "scan_velocities": "Speeds searched for flutter at each stiffness: start, stop, number of points. Empty: the speed list, or 0.2 to 3 times the velocity.",
    "required_gm_db": "Smallest gain margin that passes. Empty: 6 dB.",
    "required_pm_deg": "Smallest phase margin that passes. Empty: 45°.",
    "actuator": "Coefficients a0, a1, a2 of the third-order actuator a0 / (s³ + a2 s² + a1 s + a0). Empty: the control follows the command at once.",
    "ss_file": "File with the A, B, C, D matrices of a control block that names no file of its own.",
    # vortex lattice in time
    "reduced_frequency": "Frequency of the motion made dimensionless with the semi-chord and the speed: k = ω b / V.",
    "chord_steps": "Time steps the wake needs to pass one trailing-edge panel. Empty: 1.",
    "dt": "Time between two steps. Empty: chosen automatically.",
    "t_end": "End of the simulation. Empty: chosen automatically, for a harmonic motion from the number of cycles.",
    "in_vacuo": "Leaves out the air: only the structure moves (a rotor keeps its gyroscopic and spring terms). Speed, Mach number, density and the aerodynamic panels or blade data are not used.",
    # whirl
    "rotor_cl_max": "Largest lift coefficient of a blade section; a simple stand-in for stall.",
    "rotor_polar_inertia": "Moment of inertia of the whole rotor about its shaft.",
    "rotor_thrust": "The blade pitch is set at each speed to give this thrust. A propeller at zero thrust still takes shaft power; for windmilling set the shaft torque to 0 instead.",
    "rotor_torque": "The blade pitch is set at each speed to give this shaft torque. 0 is windmilling; negative means the rotor takes power. Use this or the thrust, not both.",
    "rotor_blade_inertia": "Moment of inertia of one blade about its flap hinge.",
    "pivot_distance_yaw": "Only when the yaw axis is not at the pitch axis: its distance from the hub. Empty: same as the pitch axis.",
    "pivot_distance_roll": "Only when the roll axis is not at the pitch axis: its distance from the hub. Empty: same as the pitch axis.",
    "map_scales": "Factors on the mount stiffness for the stability map: start, stop, number of points, on a logarithmic scale.",
    "map_modes": "The two structural modes whose stiffness the map changes when no rotor has a mount, for example nacelle pitch and yaw.",
    # store release
    "store_at": "Attachment point x, y, z instead of a node number. The nearest structural node is used.",
    "store_mass": "Mass of the released store.",
    "store_inertia": "Moments of inertia of the store about its own centre of gravity: Ixx, Iyy, Izz, then Ixy, Ixz, Iyz if needed. Empty: a point mass.",
    "release_time": "Moment the store leaves the wing. Empty: 0.",
    "store_in_model": "On: the structural model already contains the store and loses its mass at the release. Off: the model is the clean wing and carries the store until then.",
    "velocity": "",
    # control synthesis and others whose text repeated its own label
    "synthesis_method": "LQR feeds back all states and balances sensor motion against actuator effort. LQG adds an estimator that works from the sensors alone. H-infinity is robust against a disturbance at the actuator.",
    "synthesis_q": "How strongly motion seen by each sensor is penalised. Larger gives tighter control; typically 1 to 1000. One value for all sensors, or one per sensor in the order above.",
    "synthesis_measurement_noise": "Noise assumed on each sensor when the estimator is designed; typically 1e-6 to 1e-2. Smaller values make the estimator trust the sensors more.",
    "synthesis_process_noise": "Disturbance assumed at the actuators when the estimator is designed; typically 1. Larger values make the estimator trust the sensors more and bring LQG close to LQR.",
    "design_speed": "Design dive speed as equivalent airspeed. The flutter speed is compared with it and the margin is reported. Empty: no margin check.",
    "cd0": "Drag coefficient of the wing sections without lift; it is added to the induced drag. Empty: 0.",
}


#: Studio's "?" text of a key in one mode of its routes, where the key reads differently there (KEY_TIP otherwise).
KEY_TIP_BY_MODE = {
    # trim: the switch writes the load set for the FE program (its main product there), not load histories
    "loads_output": {
        "static": "Writes the load set for the finite-element program: the net load at every grid (air load moved onto "
                  "the grids by the spline, plus the inertia of the trimmed accelerations) as FORCE / MOMENT cards for a "
                  "Nastran deck or *CLOAD for CalculiX, in the deck's ids, axes and units, without a GRAV card "
                  "(loads_set_net_static). Also the net loads at the stations and the check of the balance (loads_trim.txt). "
                  "The Summary links both.",
        "survey": "Writes the load set for the finite-element program for every flight case (cases/<case>/loads_set_net_static): "
                  "the net load at every grid, air load and inertia, without a GRAV card, and the net loads at the "
                  "stations of each case. The Summary opens each case and its load set.",
        "loads": "Writes the net loads of the held wing: the air load on the grids plus the n_z g weight of the structure "
                 "(loads_set_net_static, loads_trim.txt). The support reaction is minus their sum. The air load alone is "
                 "in the load file named below.",
    },
    "loads_method": {m: "How the station loads are recovered. fsm (the default) adds up the loads on the grids beyond "
                        "the cut: the values of the load set and of the stresses. mdm and mam (mode displacement, mode "
                        "acceleration) are mainly for gust and maneuver histories; in a static trim they only check fsm."
                     for m in ("static", "survey", "loads")},
    "critical_load_sets": {m: "Writes the load set file loads_set_net_static (on by default in a trim)."
                           for m in ("static", "survey", "loads")},
    "aero_deck_trim": {
        "derivatives": "Number of a TRIM card in the deck. The derivatives take only two things from it: the "
                       "stability derivatives written on its TRIMVAR cards (ZAERO), which replace the computed ones, "
                       "and the AELINK set of the card (controls that follow other controls). Its free and fixed "
                       "variables, load factors, Mach number and dynamic pressure are not used.",
    },
}

#: The field name of a key in one route, where it does something else there than its general name says.
LABEL_BY_ROUTE = {"loads_output": {"trim": "Write the FE load set (net loads)"}}

#: What each mode computes, as Studio's "About this method" says it. The RouteSpec texts name config keys and
#: result files for the command line and docs/CONFIGURATION.md; these do not.
MODE_TIP = {
    "modal": {
        "analysis": "Natural frequencies, generalized masses and mode shapes.",
        "correlation": "Pairs the measured modes with the computed ones and shows how well frequencies and shapes agree.",
        "update": "Changes chosen stiffness, mass or thickness values until the computed frequencies match the measured ones.",
        "static": "Deflections and element stresses of the structure under the forces, moments and gravity written in its Nastran deck.",
    },
    "aero": {"steady": "Lift, drag, moments, span loading and stability derivatives of the rigid wing at a given incidence and control deflection, or over a range of incidences."},
    "flutter": {
        "pk": "Follows every mode over the speed range and gives its frequency and damping. The usual choice.",
        "k": "Classic V-g curves with artificial structural damping. Only the crossing itself is physical, not the damping away from it.",
        "p": "Eigenvalues of a state-space model with a rational fit of the aerodynamics. Its damping is that of the decaying motion.",
        "g": "Like the PK method with a first-order correction of the damping. It also finds aerodynamic lag roots, so divergence appears by itself.",
        "all": "Runs the ticked methods on the same model and overlays them.",
        "gaf": "Only the generalized aerodynamic forces over reduced frequency, the gust column and the pressures of each mode. No flutter solution.",
        "uq": "Repeats the PK solution for many random structures and gives the spread of the flutter speed and frequency.",
    },
    "gust": {
        "discrete": "Response to a single gust for each gust length, with the largest loads along the span over all lengths.",
        "continuous": "Response to random turbulence: load per unit gust intensity, zero-crossing rate and design loads along the span.",
        "matched_filter": "Finds, for each load, the gust history of design intensity that makes it largest, and the other loads at that moment.",
    },
    "trim": {
        "static": "Incidence and control deflections that balance a free-flying aircraft at a load factor, turn or roll. With more controls than needed the smallest deflections are used.",
        "derivatives": "Stability and control derivatives of the rigid and the flexible aircraft, neutral point, static margin and divergence.",
        "divergence": "Dynamic pressure at which the wing twists off statically.",
        "control": "How much of a control surface's effect is left as the clamped wing deforms, and the reversal and divergence speeds.",
        "loads": "Air loads of the clamped, deformed wing at a load factor or incidence, moved to the structural nodes for a stress analysis.",
        "survey": "Trims many flight cases, such as the corners of the V-n diagram, and collects the largest loads with the case that causes each.",
    },
    "maneuver": {
        "checked": "Pull-up or push-over with a checked control motion, scaled to reach the limit load factor. For a free-flying aircraft.",
        "abrupt": "A sudden control step, for a free-flying aircraft or a clamped wing.",
        "command": "A control motion you give as a time table, if wanted through an actuator model.",
    },
    "tsd": {
        "steady": "Transonic pressures, lift and shock positions at one or several incidences.",
        "gaf": "Unsteady aerodynamic forces about the transonic steady flow, over reduced frequency. No flutter solution.",
        "flutter": "Flutter by the PK method with unsteady aerodynamics about the transonic steady flow.",
    },
    "uvlm": {
        "steady": "Lift, induced drag, moment and span loading over a range of incidences.",
        "impulsive": "Build-up of lift, drag and moment after a sudden start at a fixed incidence.",
        "harmonic": "Lift, drag or thrust, and moment of a wing that pitches or plunges harmonically.",
        "gust": "Lift history of a rigid wing that flies into a sharp-edged or 1 − cos gust.",
        "flutter": "Flutter with the vortex-lattice wake, by the PK method and by the eigenvalues of the time-stepping equations.",
    },
    "freeplay": {
        "describing_function": "Amplitude and frequency of the limit cycle over speed, from one harmonic (describing function) or several (harmonic balance), checked by time integration.",
        "time": "Time integration at one speed: history, phase plane and whether a limit cycle forms.",
        "bifurcation": "Time integration while the speed goes up and then down. Shows whether the limit cycle lasts below its onset speed.",
    },
    "ase": {
        "flutter_suppression": "Flutter with and without the control law.",
        "margins": "Gain and phase margins of each control loop at one speed and over the speed range.",
        "gla": "Loads in a 1 − cos gust with and without the control law. Can include freeplay, friction, actuator limits and nonlinear control elements.",
        "mimo_margins": "Margins when all loops vary at the same time. Stricter than one loop at a time.",
        "turbulence": "RMS and design loads in continuous turbulence with and without the control law.",
        "response": "Response of the closed loop to a step or a tabulated input at a chosen signal. Can include freeplay, friction, actuator limits and nonlinear control elements.",
        "statespace": "Writes the state-space matrices with and without the control law for use in other programs.",
        "flutter_freq": "Closed-loop flutter without the rational fit of the aerodynamics, as a check of the state-space result.",
        "synthesis": "Designs the control law (LQR, LQG or H-infinity) at one speed and shows what it does to flutter over the speed range.",
        "force": "Response to forces at the structural nodes or to the release of a store, with the control law and with fixed controls. Can include freeplay, friction, actuator limits and nonlinear control elements.",
        "matched_filter": "Finds, for each load, the gust history of design intensity that makes it largest while the control law works. The worst gusts are repeated with freeplay, friction and actuator limits when given.",
    },
    "whirl": {
        "forward": "Propeller on a flexible pylon with the shaft along the flight direction (pitch and yaw of the pylon).",
        "upward": "Rotor on a flexible mast with a vertical shaft in forward flight (pitch and roll of the mast).",
        "airframe": "Rotors mounted on nodes of the elastic airframe, together with its modes and the wing aerodynamics.",
    },
    "transient": {
        "force": "Response of the flexible vehicle, clamped or free-flying, to force and moment histories at its nodes.",
        "eject": "Response to the release of a store: the ejector pulses and the sudden loss of the store's mass and weight.",
        "frequency": "Steady response, amplitude and phase over frequency, to a harmonic control surface rotation, nodal force or prescribed motion.",
    },
}


def key_words(key: str, route: str | None = None) -> dict:
    """Everything Studio needs about one key besides desc / type / default (all fields always present).

    label        plain name of the field
    label_here   the field's name in this route where it differs (LABEL_BY_ROUTE), else None
    choices      closed set of accepted values (list) or None; a select is drawn from it
    choice_info  [{value, desc}] one plain sentence per value (also the suggestions of an open key)
    suggestions  values of an open key (it also takes something else); None for a closed key
    choices_open the note of an open key ('or a file name'), else None
    refers_to    kind of name the value holds, defined elsewhere in the case: controls | sensors | surfaces |
                 station_loads | trim_variables
    value_form   how the names sit in the value: single | list | pairs | triples | values_per (one value per name)
    columns      [{name, unit?, refers_to?}] of a pairs / triples value
    syntax       config-file line of the value (a separate part, not in the help text)
    auto         neutral text of a default that is computed ('auto: <text>')
    shown_when   {other_key: [values]}: the field is read only when every other_key has one of its values (JSON
                 true / false for an on / off key); None = always relevant.  Judge an unset other_key by its
                 default in the route, else by shown_when_unset
    shown_when_unset {other_key: value} taken for an unset other_key that has no default in the route
    tip          short "?" text Studio shows instead of the catalogue description (KEY_TIP; "" = none), else None
    tip_by_mode  {mode: text} that replaces tip in a mode where the key reads differently (KEY_TIP_BY_MODE), else None
    empty_means  {from, to, points, ...} of a three-number range left empty (KEY_EMPTY_MEANS), else None
    unset        the choice a run uses when the key is not set and the route has no default (UNSET_CHOICE), else None
    group        panel name for keys that no catalogue dict names (KEY_GROUP), else None
    shown_when_set [other_key, ...]: the field is read only when every listed key has a value (is set in the
                 config and is not none; a default does not count); None = no such condition.  Beside shown_when, both must hold
    shown_when_set_by_mode {mode: [other_key, ...]}: the same condition for one mode of the route only
    hidden_when_set [other_key, ...]: the field is not read when one of these has a value (it replaces the field:
                 k_list replaces kmax / nk); None = no such condition
    hidden_not_in_mode [mode, ...]: the modes in which hidden_when_set does not apply, else None
    shown_or_set {condition key of shown_when: [other_key, ...]}: the condition holds too when one of the others has
                 a value (not none), else None"""
    out = {"label": label(key), "label_here": LABEL_BY_ROUTE.get(key, {}).get(route), "choices": None,
           "choice_info": None, "suggestions": None, "choices_open": None,
           "refers_to": None, "value_form": None, "columns": COLUMNS.get(key), "syntax": KEY_SYNTAX.get(key),
           "auto": DEFAULT_NOTE.get(key), "shown_when": shown_when(key, route),
           "shown_when_unset": shown_when_unset(key, route), "shown_when_set": shown_when_set(key, route),
           "shown_when_set_by_mode": shown_when_set_by_mode(key, route), "hidden_when_set": HIDDEN_WHEN_SET.get(key),
           "hidden_not_in_mode": HIDDEN_NOT_IN_MODE.get(key), "shown_or_set": shown_or_set(key, route),
           "group": KEY_GROUP.get(key), "tip": KEY_TIP.get(key), "tip_by_mode": KEY_TIP_BY_MODE.get(key),
           "empty_means": KEY_EMPTY_MEANS.get(key),
           "unset": UNSET_CHOICE.get(key)}
    if key in OPEN_CHOICES:
        info = choice_info(key)
        out["suggestions"] = [x["value"] for x in info]
        out["choice_info"] = info
        out["choices_open"] = OPEN_CHOICES[key]
    elif key in CHOICE_DESC:
        vals = route_values(key, route)
        d = CHOICE_DESC[key]
        out["choices"] = list(vals)
        out["choice_info"] = [{"value": v, "desc": d.get(v, "")} for v in vals]
    if key in REFERS_TO:
        out["refers_to"], out["value_form"] = REFERS_TO[key]
    return out


def indexed_choices() -> dict:
    """{row kind: {field: [{value, desc}]}} of the indexed rows (sensorN kind, elementN type, ...)."""
    out = {}
    for kind, fields in ROW_CHOICES.items():
        for fld, d in fields.items():
            vals = row_values(kind, fld)
            out.setdefault(kind, {})[fld] = [{"value": v, "desc": d.get(v, "")} for v in vals]
    return out


def choice_keys() -> list[str]:
    return sorted(set(CHOICE_DESC) | set(OPEN_VALUES))


def row_label(key: str) -> str:
    """'sensor1' -> 'Sensor 1' (the row name of an indexed key in a message)."""
    return label(key)


# plain wording of the row-grammar errors raised as ValueError by the row parsers (ase_spec, nonlinear_spec, ...)
_ROW_PLAIN = [
    (re.compile(r"^at=x,y,z is required"), "the point (x, y, z) is required"),
    (re.compile(r"^(\w+)=x,y,z is required"), r"the \1 (x, y, z) is required"),
    (re.compile(r"^(\w+)= is required"), r"the \1 is required"),
    (re.compile(r"^the first field is the control name"), "the control name is required"),
    (re.compile(r"^name, kind \[, field=value \.\.\.\]"), "give a name and a kind"),
    (re.compile(r"^name, type \[, field=value \.\.\.\]"), "give a name and a type"),
    (re.compile(r"^sensor kind (\S+): one of (.*)$"), r"the sensor kind \1 is not available. Choose one of: \2"),
    (re.compile(r"^element type (\S+): one of (.*)$"), r"the element type \1 is not available. Choose one of: \2"),
    (re.compile(r"^unknown type (\S+) \(one of (.*)\)$"), r"the type \1 is not available. Choose one of: \2"),
]


def plain_row_error(text: str) -> str:
    """Rewrite a parser error of an indexed row in field words (unknown texts are returned unchanged)."""
    s = str(text).strip()
    for rx, rep in _ROW_PLAIN:
        if rx.search(s):
            return rx.sub(rep, s, count=1)
    return s


def syntax_hint(text: str) -> str:
    return f"Config syntax: {text}"


# ----------------------------------------------------------------------------- help texts
# key -> text, or [(prefix of the current text, new text), ...] for keys that several catalogues describe
# differently ("" matches any).  One or two plain sentences: the quantity, its unit, what the default means.
KEY_HELP: dict = {
    # --- common / structure
    "model": "Kind of analysis to run.",
    "mode": "Which calculation of the chosen analysis to run.",
    "title": "Free-text name of the case; it appears in the results.",
    "plots": "Write figures (PNG) of the results.",
    "verbose": "Print progress messages while running.",
    "output_json": "Also write every result file as JSON, not only as text.",
    "structure": [
        ("section | goland_flap (built-in plants), or any builder structure (goland, plate, nastran, calculix, ...): the",
         "Structural model that carries the nonlinear elements: a built-in plant, or any model built here or read from a file."),
        ("section | goland_flap (built-in plants), or any builder structure (goland, plate, nastran, calculix, ...) whose",
         "Structural model with the actuated control surfaces: a built-in plant, or any model built here or read from a file."),
        ("section | goland_flap", "Built-in plant to use."),
        ("", "How the structural model is obtained: a built-in model, a finite-element model solved here, or the "
             "modal results of another program."),
    ],
    "structure_file": "File that holds the structural model: modal results of another program, a finite-element "
                      "deck solved here, a CAD or mesh file.",
    "nmodes": [
        ("goland_flap", "Number of wing modes of the built-in plant."),
        ("", "Number of structural modes used."),
    ],
    "rigid_modes": "Keep the rigid-body modes of a free-free model in front of the elastic ones, for free-flying "
                   "flutter and body-freedom analysis.",
    "unsupported_cards": "What to do with deck cards that change stiffness, mass or constraints but are not "
                         "modelled by the built-in finite-element solver.",
    "nastran_laminate_shear": "Transverse shear stiffness for PCOMP and PCOMPG bulk data.",
    "nastran_corner_thickness": "How the corner thicknesses of a shell element enter the finite-element model.",
    "nastran_dampers": "Whether the viscous damper elements of the deck (CDAMP1, CDAMP2, CVISC, PBUSH B) enter the "
                       "flutter and response analyses as a full modal damping matrix, added to the damping ratio.",
    "nastran_reduction": "Whether the modes come from the full model or from the analysis set of the deck's ASET / OMIT "
                         "cards. The reduction raises the frequencies a little; use it to repeat a Nastran run that "
                         "had these cards.",
    "spc_set": "The SPC set of the deck to apply, when it is not the one its case control selects. A half-model deck "
               "can hold a symmetric and an antisymmetric set: one run uses each.",
    "rigid_body_axes": "Rigid-body motions (plunge, pitch, roll, surge, lateral, yaw) built from the rigid modes "
                       "of a free-free model; needed for trim and free-aircraft analyses.",
    "rigid_body_shapes": "How the rigid-body mode shapes are formed.",
    "rigid_hz": "Modes below this frequency [Hz] count as rigid-body modes.",
    "units": "Unit system of the structure file; it sets the length and mass scale to convert to SI.",
    "length_scale": "Factor that multiplies the coordinates to give metres (for example 0.0254 for inches); "
                    "normally set through the unit system.",
    "mass_scale": "Factor that multiplies the generalized masses to give kilograms; normally set through the unit system.",
    "struct_mirror": "Mirror the structure about a coordinate plane before anything else is applied.",
    "struct_rotate": "Rotate the structure about a coordinate axis by an angle in degrees (right-hand rule), after the mirror.",
    "struct_translate": "Shift the structure by dx, dy, dz [m], after scaling, mirror and rotation.",
    "beam_span": "Length of the cantilever beam from the root along the elastic axis [m]. No default.",
    "beam_chord": "Chord of the rectangular aerodynamic planform [m]; the leading edge is at x = 0. No default.",
    "beam_ei": "Bending stiffness EI of the beam [N m^2]. No default.",
    "beam_gj": "Torsional stiffness GJ of the beam [N m^2]. No default.",
    "beam_mass": "Mass per unit length of the beam [kg/m]. No default.",
    "beam_inertia": "Pitch inertia per unit length about the elastic axis [kg m]. It must be larger than the mass "
                    "per length times the squared distance between the centre of gravity and the elastic axis. "
                    "No default.",
    "beam_ea": "Position of the elastic axis as a fraction of the chord behind the leading edge (0 to 1). No default.",
    "beam_cg": "Position of the centre of gravity as a fraction of the chord behind the leading edge (0 to 1). "
               "Without it the centre of gravity lies on the elastic axis.",
    "damping": [("goland_flap", "Modal damping ratio of the built-in plant."),
                ("", "Modal damping ratio (fraction of critical) applied to every mode.")],
    "allow_negative_damping": "Accept a negative damping ratio (a destabilising damping, for a sensitivity study).",
    "material": "Material of the plate or shell.",
    "thickness": "Plate or shell thickness [m].",
    "young": "Young's modulus of a custom material [Pa].",
    "poisson": "Poisson ratio of a custom material.",
    "material_density": "Density of a custom material [kg/m^3].",
    "fe_type": "Kind of finite elements generated from the geometry.",
    "element": "Solid element used for a solid mesh.",
    "mesh_order": "Order of the generated elements.",
    "mesh_dim": "Dimension of the mesh to generate.",
    "mesh_size": "Target size of the finite elements [m]. Empty: chosen from the size of the geometry.",
    "elastic_min_hz": "Modes below this frequency [Hz] are rigid-body modes and are dropped unless rigid-body modes are kept.",
    "unv_cs_matrix": "How the 3 x 3 coordinate-system matrices of a universal file are stored.",
    "op2_backend": "Reader used for Nastran OP2 files.",
    # --- aerodynamics
    "mach": "Free-stream Mach number.",
    "bref": "Reference semi-chord [m] (half the mean aerodynamic chord); it only scales the reduced frequency, so "
            "flutter speeds do not depend on it as long as the largest reduced frequency still covers the "
            "frequencies of interest.",
    "symmetry": "Symmetry condition of the model about the y = 0 plane.",
    "control_hinge_axis": "How a control-surface deflection is applied to the lifting surface.",
    "kmax": "Largest reduced frequency of the aerodynamic table.",
    "nk": [("gust", "Number of reduced-frequency points of the aerodynamic table. Points are added for a long "
                    "aircraft, so that the gust phase between nose and tail stays resolved."),
           ("", "Number of reduced-frequency points of the aerodynamic table.")],
    "k_list": "Explicit list of reduced frequencies of the aerodynamic table.",
    "spline": "How structural displacements are interpolated onto the aerodynamic boxes.",
    "spline_scope": "Whether one spline covers all lifting surfaces or one spline per surface.",
    "spline_parts": "Whether a flap or aileron that hangs on a hinge line of the finite element model gets its own spline.",
    "spline_tol": "Largest distance of a node from the panel plane, as a fraction of the mean chord.",
    "spline_nodes": "Largest number of structural nodes used per surface.",
    "align_wakes": "Whether a surface behind another one gets its span divisions from the wake of the front surface "
                   "(the number of boxes may change).",
    "align_controls": "Move the box edges of surfaces that have controls onto the hinge line and the control ends "
                      "(the box counts may change by a few boxes).",
    "aero_method": "Aerodynamic theory used for the unsteady forces.",
    "mode_symmetry": "Which modes of a full-span structure to keep when the aerodynamic model is a symmetric or "
                     "antisymmetric half model.",
    "body_auto": "Turn the generated fuselage plates into one closed three-dimensional body fitted to the fuselage nodes.",
    "body_n_axial": "Axial panel rows of each body.",
    "body_n_circ": "Panels around each body section (half as many on a symmetric half model).",
    "body_caps": "Whether a blunt body end is closed by flat panels.",
    "body_wake": "What the flow does behind the blunt rear end of a body (a store or missile with a cut-off tail, an engine "
                 "nozzle). Needs no change for bodies with a pointed tail.",
    "body_method": "How the bodies are modelled: potential flow (panels or line doublets) or slender-body theory "
                   "(a pointed nose carries the lift, a cylinder behind it none).",
    "body_thickness": "Above Mach 1 with ZONA7: whether the lift of the bodies includes the flow that their thickness makes "
                      "(shock-expansion method). It adds lift behind the nose of a long body; use it from Mach 3 up.",
    "body_carry_load": "Slender-body bodies: put the load of the carry-through wing boxes on the body (the lift the "
                       "wing carries over to the body); off keeps only the continued circulation.",
    "body_carry": "Add the part of a wing inside the body when its root is at the body side, so the wing lift is "
                  "carried across the body.",
    "machbox_nx": "Number of Mach boxes along the root chord.",
    "zona7_control": "Chord fraction at which the supersonic panels satisfy the boundary condition.",
    "piston_order": "Order of piston theory (1, 2 or 3; 3 includes section thickness). Nastran CAERO5 NTHRY 0 / 1 / 2 = order 3 with piston / van_dyke / van_dyke_sweep coefficients; the CAERO5 cards of an aero deck set them.",
    "piston_coefficients": "Pressure-coefficient set of third-order piston theory (Nastran CAERO5 NTHRY 0 = piston, 1 = van_dyke, 2 = van_dyke_sweep).",
    "thickness_alpha": "Mean incidence of the third-order thickness term [deg].",
    "thickness_sweep": "How the section thickness is related to the sweep of the boxes.",
    "wake_chords": "Wake length in reference chords.",
    "strip_theodorsen": "Lift-deficiency function of the strips: Theodorsen's exact function or the Jones approximation.",
    "tsd_thickness": "Section thickness of the transonic mean flow.",
    "tsd_camber": "Camber line of the transonic mean flow.",
    "tsd_sections": ("Airfoil sections of the transonic mean flow at span stations, as pairs of span fraction (0 at "
                     "the root, 1 at the tip) and section (a section file or a NACA name); they are blended "
                     "linearly in between. Gives thickness and camber, so the thickness profile and the camber "
                     "line are not given as well. The word deck takes the sections from the PAFOIL7 cards of a "
                     "ZAERO deck."),
    "tsd_mean_file": ("Text file with the steady flow around the whole configuration from a CFD run: a line 'mach 0.85', "
                      "a line with the column names x y z cp, then the points. The transonic unsteady pressures are "
                      "computed about this flow, so its shocks and its interference are used. Sections, angle of attack "
                      "and boundary layer are part of the file and are not given. A PLOT3D solution file (Q) can be "
                      "given instead, together with its grid file."),
    "tsd_mean_grid": ("Grid file of a PLOT3D solution. Text, Fortran unformatted and C binary files, single or multi "
                      "block, with or without IBLANK are recognised. Leave it empty for a text file of points."),
    "tsd_mean_axes": ("Which axis of the CFD file points along x (aft), y (right) and z (up) of this model. For a CFD "
                      "model with y up: x -z y."),
    "tsd_mean_scale": "Length of one unit of the CFD file [m]: 0.001 for millimetres, 0.0254 for inches.",
    "tsd_mean_shift": "Position of the origin of the CFD file in this model, x, y, z [m].",
    "tsd_alpha": "Mean incidence of the transonic flow [deg].",
    "nchord": "Number of chordwise aerodynamic boxes of the automatic surface.",
    "nspan": "Number of spanwise aerodynamic boxes of the automatic surface.",
    "gaf_save": "Save the aerodynamic (GAF) tables of this run to a file for reuse.",
    "gaf_file": "Read the aerodynamic (GAF) tables from this file instead of computing them.",
    "gaf_mach_interp": "What to do when the stored tables do not hold the requested Mach number.",
    "aic_correction": "How the aerodynamic influence matrix is corrected to a target steady loading.",
    "aic_correction_source": "Where the target loading of the correction comes from.",
    "aic_correction_level": "How closely the corrected loading follows the target.",
    "aic_correction_unsteady": "Whether the correction factors depend on frequency.",
    "aic_correction_motion": "The motion that gives the loading in the target file.",
    "aic_correction_modes": "The motions whose aerodynamics are corrected.",
    "aic_correction_thickness": "Section thickness of the transonic target solution.",
    "alpha": [("trim loads", "Fixed incidence of the load case [deg], instead of a lift target."),
              ("mean incidence", "Mean incidence of the transonic flow [deg]."),
              ("incidence [deg] (impulsive", "Incidence [deg]: the start of the impulsive motion or the mean angle of the motion."),
              ("", "Rigid incidence of the load case [deg].")],
    "alphas": [("steady VLM", "Incidence sweep of the steady load case [deg]."),
               ("incidence sweep", "Incidence sweep of the load case [deg]: lift, drag and moment against incidence."),
               ("", "Incidence sweep of the steady transonic solution [deg].")],
    "deflections": [("control deflections of the load case", "Control-surface deflections of the load case "
                     "[deg], positive trailing edge down (a deck control: about its hinge axis)."),
                    ("", "Control-surface angles held fixed while the others are trimmed [deg]; controls not listed stay at zero.")],
    "airfoil": "Mean line of the lifting surfaces that have no section of their own (flat plate when empty).",
    "cd0": "Section profile drag coefficient, added to the induced drag.",
    "velocity": [("free-stream speed [m/s]: with it", "Free-stream speed [m/s]; with it the load case also gives forces and moments."),
                 ("speed at which the aerodynamic derivatives", "Speed at which the aerodynamic derivatives and roots are reported [m/s]."),
                 ("", "Flight speed [m/s].")],
    "density": [("air density [kg/m^3] (default: the plant", "Air density [kg/m^3]."),
                ("", "Air density [kg/m^3]; takes the place of the altitude.")],
    "altitude": "Altitude in the standard atmosphere, or in the atmosphere table when one is given [m].",
    "x_ref": [("pitch axis", "Moment reference point, x coordinate [m]."),
              ("moment reference x [m] (default: 1/4", "Moment reference point, x coordinate [m]."),
              ("", "Moment reference point, x coordinate [m], also the axis the rates turn about.")],
    "velocities": [("", "Flight-speed sweep: first speed, last speed and number of speeds [m/s].")],
    "nlag": "Number of Roger lag terms of the rational approximation of the aerodynamics.",
    "methods": "Flutter solution methods to run side by side.",
    "weak_crossing_g": "A branch whose damping stays this close to the structural value over the whole sweep is "
                       "flagged as a weak crossing, for sensitivity review.",
    "rfa_lag_opt": "Optimise the lag roots of the rational approximation instead of using the default lags.",
    # --- hinge / control
    "hinge_dof": "Control surfaces whose rotation is an elastic degree of freedom with its own hinge stiffness; "
                 "their hinge moment and inertia then couple to the wing modes.",
    "hinge_frequency": "Uncoupled hinge frequency of each hinged control [Hz].",
    "hinge_stiffness": "Hinge (actuator) rotational stiffness of each hinged control [N m/rad], instead of a frequency.",
    "hinge_damping": "Viscous damping ratio of each hinge.",
    "control_mass": [("hinge_dof", "Mass of each hinged control surface [kg] (of the modelled half on a symmetric model), "
                      "spread over its boxes."),
                     ("", "Mass of each actuated control surface [kg] (modelled half), spread over its boxes.")],
    "hinge_inertia": [("general plant", "Inertia of each control about its hinge [kg m^2]."),
                      ("", "Inertia of each hinged control about its hinge [kg m^2]; alone it means a mass-balanced control.")],
    "hinge_static_moment": "Static moment of each control about its hinge [kg m], centre of gravity aft positive.",
    # --- flutter parameters
    "sweep": "Which quantity the flutter solution is swept over.",
    "altitudes": "Altitude sweep: first altitude, last altitude and number of altitudes [m].",
    "mach_list": "Mach numbers for the flutter boundary versus Mach.",
    "mach_densities": "Air densities of the Mach numbers [kg/m^3], one per Mach number.",
    "matched_alt_range": "Altitude range [m] searched for the point where speed matches Mach number and altitude.",
    "sweep_pairs": "Speed [m/s] and density or altitude pairs, solved in the order given.",
    "pair_type": "Whether the second value of each pair is a density or an altitude.",
    "isa_delta_temp": "Temperature offset from the standard atmosphere [K].",
    "atmosphere_file": "Air of the altitudes from a file instead of the standard atmosphere: one line per altitude with altitude [m], speed of sound [m/s], density [kg/m^3] and temperature [K], or a ZAERO deck with one ATMOS card. Values between the rows are interpolated: give a row at every altitude where the temperature gradient changes (11 km in the standard atmosphere).",
    "design_speed": "Design dive speed as equivalent airspeed [m/s], for the flutter margin check.",
    "margin_factor": "Required flutter-speed margin on the design speed.",
    "damping_levels": "Structural damping levels g at which the flutter speed is read off the damping curves.",
    "mode_damping": "Damping of each structural mode (one value per mode, or one for all); replaces the single damping ratio.",
    "damping_table": "Damping against frequency: frequency [Hz] and damping value pairs, interpolated at each mode's frequency.",
    "damping_type": "Which kind of damping the per-mode damping and the damping table give.",
    "modes_select": "Mode numbers (counted from 1) to keep in the solution; the others are left out. Only the rigid-body modes: a rigid aircraft.",
    "modes_omit": "Mode numbers (counted from 1) to leave out of the solution.",
    "participation": "Report the participation of each mode in the flutter or divergence motion.",
    "sensitivity": "Compute the sensitivities of flutter speed and frequency to mass, frequency and damping of each mode.",
    "sensitivity_fd": "How the analytic sensitivities are checked.",
    # --- gust
    "gust_gradients": "Gust gradient sweep: first gradient, last gradient and number of gradients [m]. Empty: 8 "
                      "gradients spaced geometrically from 9.144 m to 106.68 m (30 to 350 ft, the 14 CFR 25.341 "
                      "range); given: that many gradients spaced evenly between the first and the last.",
    "fg": "Flight-profile alleviation factor of the gust velocity.",
    "zmo": "Maximum operating altitude [m]; the alleviation factor then rises from its sea-level value to 1 at this altitude.",
    "gust_weights": "Landing, take-off and zero-fuel weights, which give the sea-level alleviation factor.",
    "gust_refine": "Extra gradient values tried around the gradient that gives the largest peak.",
    "gust_velocity": [("gust vertical velocity", "Peak gust velocity [m/s]."),
                      ("", "Peak design gust velocity [m/s] used for every gradient, replacing the regulation formula.")],
    "gust_shape": [("sharp | 1-cos", "Shape of the gust: a sharp-edged step or a one-minus-cosine."),
                   ("", "Shape of the gust velocity along the flight path.")],
    "gust_ncycles": "Number of full sine cycles of the sine gust.",
    "gust_profile_file": "File with the gust velocity profile against time or distance.",
    "gust_psd": "Turbulence spectrum of the continuous-turbulence analysis.",
    "gust_direction": "Direction of the gust velocity.",
    "gust_length": "Gust gradient H of the one-minus-cosine gust [m] (half the wavelength).",
    "turbulence_length": "Turbulence scale length [m].",
    "turbulence_intensity": "Design turbulence intensity [m/s] (true airspeed).",
    "turbulence_duration": "Length of the random turbulence time history used for animation and loads [s].",
    "turbulence_seed": "Seed of the random turbulence time history.",
    "nlag_gust": "Number of lag terms of the gust column of the aerodynamics.",
    # --- trim / maneuver
    "control": "Control surface used for trim, maneuver or control effectiveness.",
    "nz": [("eject", "Load factor of the trimmed flight before the store is released."),
           ("", "Load factor to trim to.")],
    "nz_limit": "Limit load factor of the checked maneuver.",
    "ny": "Lateral load factor (aerodynamic side force over weight, positive to the right).",
    "nx": "Thrust minus drag over weight, forward positive. Needs surge in the rigid-body motions. Empty: 0, constant speed.",
    "roll_accel": "Steady roll acceleration, right wing down [deg/s^2].",
    "pitch_accel": "Steady pitch acceleration, nose up [deg/s^2].",
    "yaw_accel": "Steady yaw acceleration, nose right [deg/s^2].",
    "trim_free": "Trim variables solved for (a control, incidence, sideslip or a rate).",
    "trim_fixed": "Trim variables held at a given value: name and value pairs (angles [deg], rates [deg/s]).",
    "control_limits": [("maneuver checked", "Available deflection of the pitch control: control name, minimum and "
                        "maximum [deg]."),
                       ("", "Limits of the free trim variables: name, minimum and maximum [deg or deg/s].")],
    "trim_weights": "Weights of the minimum-deflection objective when there are more free variables than equations.",
    "amplitude_deg": [
        ("maneuver abrupt", "Size of the control step [deg]. Free-flying aircraft: positive is a nose-up command "
                            "(elevator trailing edge up). Restrained wing: positive is trailing edge down."),
        ("", "Control deflection [deg], positive trailing edge down (a deck control: about its hinge axis).")],
    "asym_other_half": "Only for a store on one side, and only when the structure file is one half of an aircraft that is free to move: the config file of the same half model with the other symmetry. A structure of the whole aircraft or a wing clamped at the root does not need it.",
    "initial_trim": "The loads of a gust, a maneuver or a transient are changes from the flight before it. Give the config file "
                    "of that flight (static trim of the same aircraft at the same speed and density): its station loads are "
                    "added and the total loads are written as well. Needs at least one load station.",
    "trim_other_half": "Config file of the same aircraft and flight condition with the other symmetry. Both half models "
                       "are trimmed and added: loads, control angles and element stresses of the right and of the "
                       "left side.",
    "trim_links": "A control that is not solved for but moves with another trim variable: control = ratio x variable. A "
                  "flap can follow the incidence, a rudder the ailerons.",
    "trim_constraints": "Bounds of net loads that the trim must respect: load, minimum and maximum [N or N m]. It needs "
                        "more free variables than equations.",
    "dynamic_derivatives": "Also compute the unsteady derivatives of plunge, pitch and the controls (in phase and per "
                           "rate) at one small reduced frequency.",
    "dynamic_k": "Reduced frequency (angular frequency times reference semi-chord over airspeed) of the unsteady "
                 "derivatives.",
    "element_stress": "Recover the element stresses: the finite element model is solved for the aerodynamic, inertia and "
                      "applied loads together. In a response over time each element is given at the instant of its largest "
                      "stress.",
    "stress_outputs": "Results of single elements to keep over time, as elementID.result, such as element110.von_mises. "
                      "Empty: the largest stress of each kind of element.",
    "stress_allowable": "Allowable stress [Pa]; the margin of safety is allowable over largest stress minus one.",
    "ground_height": "Height [m] of the plane z = 0 of the model above flat ground (an image of the aircraft below the "
                     "ground is added). Free air when empty.",
    # --- TSD details, piston, flight, output
    "tsd_panel_loads": "Move the TSD pressure onto the aerodynamic panels so that force, moment and modal work are kept.",
    "tsd_increment": "Names of the surfaces of a panel-method (DLM / ZONA6) case that get the difference between a TSD "
                     "solution with thickness and one without, for example wing or wing,tail:naca0006. "
                     "Join the panels of a cranked wing with a plus sign: inner+outer. "
                     "Wings with dihedral and vertical tails work too; draw each surface from its root to its tip.",
    "tsd_beta": "Sideslip of the steady transonic flow [deg], positive with the wind from the right. It loads a vertical "
                "tail and wings with dihedral. Full-span models only.",
    "tsd_interaction": "Solve the pressure of the corrected surfaces together with the other surfaces and bodies. Needed for "
                       "full-span and antisymmetric models.",
    "tsd_interaction_rank": "Largest number of coupling shapes kept per surface. All of them when empty.",
    "tsd_edge_quadrature": "Include the short intervals at the leading and trailing edge when the unsteady TSD pressure "
                           "is integrated.",
    "tsd_coefficients": "Set of coefficients in the transonic small-disturbance equation.",
    "tsd_flux_scheme": "How the streamwise flux switches between subsonic and supersonic flow. The forced pitch needs "
                       "Engquist-Osher; it also converges close to Mach 1, where Murman-Cole may not.",
    "tsd_conservative_thickness": "Integrate the thickness flux over the cell faces, the nose included.",
    "tsd_reynolds": "Adds a turbulent boundary layer and wake at this Reynolds number: the shock moves forward and gets "
                    "weaker, the lift drops a little. Leave it empty for inviscid flow.",
    "tsd_reynolds_length": "Length the Reynolds number is based on [m]. The root chord when empty.",
    "tsd_transition": "Fraction of the chord where the boundary layer turns turbulent (the trip strip in a test). 0.05 "
                      "when empty.",
    "tsd_static_q": "The wing bends and twists under its own lift at this dynamic pressure [Pa]; the transonic flow is "
                    "then solved on that shape. Use the pressure of the flutter point or of the flight condition. "
                    "Leave it empty for the rigid shape.",
    "tsd_gamma": "Ratio of specific heats of the test gas: 1.4 for air, lower for heavy gases of wind tunnels (default 1.4).",
    "tsd_pml_frac": "Share of the outer flow domain taken by the absorbing layer (between 0 and 1).",
    "tsd_pml_sigma": "Strength of the absorbing layer that keeps outgoing waves from being reflected.",
    "tsd_pitch_k": "Reduced frequency of a forced pitch oscillation about the mean flow, based on half the root chord.",
    "tsd_pitch_deg": "Amplitude [deg] of the forced pitch oscillation.",
    "tsd_pitch_axis_x": "Position x of the pitch axis in the coordinates of the geometry [m]; the axis runs along y.",
    "tsd_pitch_order": "Number of harmonics of the periodic solution (1 to 10). 0 gives the response to a small "
                       "oscillation about the mean flow; it is the only choice with a boundary layer.",
    "tsd_pitch_reuse_lu": "Keep one matrix factorization per harmonic: faster, but the iteration can need more steps.",
    "piston_sides": "2 for a wing with flow on both faces, 1 for a panel with flow on one face (first and second order only).",
    "speed_of_sound": "Measured speed of sound [m/s], for a wind-tunnel gas. The speed and the Mach number are compared "
                      "with it. From the altitude when empty.",
    "grid_force_balance": "Write the grid point forces and reactions of the elastic modes in the units of the deck "
                          "(structure read from a Nastran bulk deck).",
    "zona7_fixed_cylinder": "Rigid cylinder standing still beside the wing, such as a tunnel fuselage (experimental): start x, "
                            "axis z, radius, length [m], panels along and around it.",
    "refine_matched_mach": "In a Mach sweep, compute the aerodynamics again at the Mach number between the two points where "
                           "flutter speed and Mach number match.",
    # --- static aero of a flexible wing
    "elastica_ei": "Bending stiffness [N m^2] of the wing, constant along the span. With it the wing bends under its "
                   "own air loads (large deflection, half wing clamped at the root). Rigid wing when empty.",
    "elastica_gj": "Torsional stiffness [N m^2], constant along the span: the wing also twists. Bending only when empty.",
    "elastica_ea": "Elastic axis as a fraction of the local chord from the leading edge (0 to 1).",
    "elastica_polar": "Measured section lift for the wing: pairs of attached-flow CL and measured CL, in rising order "
                      "and through 0, 0. A section outside the pairs stops the run.",
    "elastica_alpha_cl": "Measured section lift curve: pairs of angle from zero lift [deg] and CL. Use this or the CL "
                         "pairs, not both.",
    "elastica_mass": "Mass per length [kg/m] on the elastic axis, for the step response in time.",
    "elastica_inertia": "Mass moment of inertia per length about the elastic axis [kg m], for the step response in time.",
    "elastica_duration": "Length [s] of the response from rest to the suddenly applied air load; it needs the mass and "
                         "the inertia. Static shape only when empty.",
    "elastica_steps": "Number of output intervals of the step response.",
    "elastica_damping": "Damping of the step response proportional to the mass [1/s].",
    "elastica_lag": "First-order lag [s] of the section lift correction in the step response; it needs the CL pairs.",
    # --- load survey
    "survey_source": "Where the flight cases come from: the V-n diagram, the flight cases given here, or both.",
    "vn_mass": "Aircraft mass [kg] of the V-n diagram: the whole aircraft, also on a half model. The mass of the "
               "structural model when empty.",
    "vn_wing_area": "Wing area [m^2] of the V-n diagram: the whole aircraft, also on a half model.",
    "vn_chord": "Mean geometric chord [m] used in the gust alleviation factor.",
    "vn_cl_max": "Largest normal-force coefficient of the aircraft, flaps up: it sets the stall line of the diagram.",
    "vn_cl_min": "Largest negative normal-force coefficient (a negative number).",
    "vn_lift_slope": "Normal-force slope of the whole aircraft [1/rad] in the gust load factor. The flexible slope of "
                     "this model when empty.",
    "vn_nz_max": "Positive limit load factor of the maneuver envelope. The airworthiness formula of the weight when "
                 "empty.",
    "vn_nz_min": "Negative limit load factor of the maneuver envelope.",
    "vn_vc": "Design cruising speed [m/s, equivalent airspeed].",
    "vn_vd": "Design diving speed [m/s, equivalent airspeed].",
    "vn_altitudes": "Altitudes [m] at which the V-n diagram is evaluated.",
    "vn_gusts": "Add the gust lines of the V-n diagram (load factor of a discrete gust at cruising and diving speed).",
    "vn_gust_vc": "Derived gust velocity at the cruising speed [m/s, equivalent airspeed].",
    "vn_gust_vd": "Derived gust velocity at the diving speed [m/s, equivalent airspeed].",
    "vn_pull_up_rate": "Give the maneuver points the pitch rate of a steady pull-up at their load factor.",
    "survey_mach": "Mach number of the aerodynamics of each case: the flight Mach number, or the one value of the "
                   "flow settings.",
    "survey_mach_step": "Cases whose Mach numbers fall in one step of this size share one aerodynamic solution.",
    # --- gust / control extensions
    "gust_method": "How the discrete gust response is solved: time integration of the fitted state space, or directly "
                   "in the frequency domain without a fit.",
    "matched_loads": "Loads whose worst gust is searched by the matched filter. Every load station when empty.",
    "actuator_limit": "Largest deflection of the actuators [deg], one value or one per actuator, in the closed-loop time response. For a force "
                      "effector the largest force [N] or moment [N m]. No limit when empty.",
    "actuator_rate_limit": "Largest rate of the actuators [deg/s], one value or one per actuator, in the closed-loop time response. "
                           "For a force effector the fastest change of its force [N/s] or moment [N m/s]. No limit when empty.",
    "effectiveness_output": "Quantity whose flexible-to-rigid ratio is the control effectiveness.",
    "command_table": "Control command against time: time [s] and angle [deg] pairs (nose-up is negative).",
    "actuator": "Actuator transfer function a0 / (s^3 + a2 s^2 + a1 s + a0); empty means the command acts directly.",
    "lift_mass": "Mass carried by the modelled lifting surfaces [kg] (half the aircraft on a half model); the "
                 "incidence is solved for the lift this mass needs. Required for a clamped model unless the angle "
                 "of attack is set: the model's own mass is not the aircraft's, so it is never taken from the "
                 "model (a free-free model is not run by this analysis).",
    "flexible": "Include the static elastic deformation (otherwise rigid-wing loads).",
    "checked_direction": "Which direction of the checked maneuver to run.",
    "maneuver_method": "How the response to the control motion is solved: time integration of the fitted state space, or a "
                       "Fourier transform directly on the tabulated aerodynamic forces (no fit; the aircraft must be stable).",
    "v_a": "Design maneuvering speed [m/s] (true airspeed at the analysis density).",
    "span_stations": "Number of automatic spanwise load stations on the main wing (0 = none).",
    # --- freeplay / nonlinear / ase
    "nonlinearity": "Type of the nonlinear hinge spring.",
    "freeplay_deg": "Freeplay half-gap of the hinge rotation [deg].",
    "freeplay_dof": "Coordinate of the typical section that carries the freeplay: the flap hinge or the pitch spring.",
    "section_flap": "Whether the typical section has the trailing-edge flap; without it the section is plunge-pitch only.",
    "inner_stiffness_ratio": "Stiffness inside the gap as a fraction of the normal hinge stiffness.",
    "preload_deg": "Offset of the gap centre of a preloaded freeplay [deg].",
    "initial_deflection_deg": "Initial hinge rotation [deg] of the time simulation.",
    "lco_harmonics": "Harmonics in the motion of the limit cycle, 1 to 25. 1 is the describing function: fast, but one symmetric element only. More follow the real shape of the motion and take several nonlinear elements, a preload or a steady angle of attack. Empty: 1 where that is enough, else 7.",
    "alpha0": "Steady angle of attack [deg] of the whole structure against the flow; time marching starts from its steady state and the nonlinear elements are measured from the zero-angle position. Not for a cubic element.",
    "probe_node": "Grid whose rms displacement and velocity are reported for the limit cycle (for example the wing tip).",
    "probe_comp": "Component of the probe grid, 1 to 6 (3 = z).",
    "nonlinear_residual": "Add the static (residual) shape of each nonlinear element to the modes so that its flexibility is exact.",
    "actuator_frequency": "Actuator bandwidth [Hz] (second order).",
    "actuator_damping": "Actuator damping ratio.",
    "sensors": [("section: pitch, pitch_rate, plunge, plunge_rate | goland_flap: root_bending, tip_accel; general plant",
                 "Sensors of the feedback loop, in the order of the feedback gains (every defined sensor when empty)."),
                ("", "Sensors of the feedback loop (measured signals of the plant).")],
    "feedback_gains": "Static output feedback gains, one per sensor (command = gain times measurement).",
    "rfa": "Rational approximation used for the aerodynamics in the control model.",
    "margins_method": "Where the loop transfer function of the margins comes from: the state space with the rational fit, or the "
                      "tabulated aerodynamic forces directly. The direct way shows how much the fit changes the margins.",
    "rfa_max_error": "Largest relative error of the rational approximation before the run stops (0 = only warn).",
    "response_input": "Kind of input signal of the closed-loop response.",
    "rotor_mirror_sense": "Sense of rotation of the mirrored rotor on a half model.",
    "whirl_coupling": "Which aerodynamic and gyroscopic effects are included in the whirl-flutter model.",
    "rotor_inflow": "Model of the rotor induced inflow.",
    "rotor_aero": "Preset of the blade-section aerodynamics.",
    "rotor_compressibility": "Compressibility correction of the blade sections.",
    "rotor_unsteady": "Lift lag of the blade sections at the once-per-revolution harmonics.",
    "rotor_flap": "Whether the blades flap: rigid blades, hinges at an offset from the shaft, or a gimballed disc.",
    "rotor_flap_offset": "Distance of the flap hinge from the shaft axis divided by the rotor radius.",
    "rotor_lag": "Whether the blades move in the plane of the disc about a lag hinge.",
    "rotor_lag_offset": "Distance of the lag hinge from the shaft axis divided by the rotor radius; an equivalent "
                        "hinge stands for an elastic blade.",
    "rotor_lag_frequency": "Lag frequency of one blade on a fixed hub, in multiples of the rotor speed (above one "
                           "for a stiff in-plane blade).",
    "rotor_speed_dof": "Whether the rotor speed may change during the whirl motion.",
    "rotor_lag_damping_basis": "What the lag damping ratio refers to: the rotating lag frequency (the damper follows "
                               "the rotor speed) or the nonrotating one (a damper of constant strength, as measured "
                               "at rest).",
    "support": "What carries the rotor hub: a pylon on springs, or the modes of an elastic wing.",
    "rotor_delta3_deg": "Blade pitch changes by minus tan(delta 3) times the flap angle (flapping toward the thrust "
                        "direction reduces the pitch for a positive angle).",
    "rotor_lift_slope_correction": "Factor applied to the section lift-curve slope (a number, none, or a finite-blade factor).",
    "rotor_twist_table": "Blade twist at several radii: the radius as a fraction of the rotor radius, then the twist in "
                         "degrees relative to 75 % radius. Linear in between, constant beyond the ends. Replaces the "
                         "linear blade twist.",
    "rotor_lag_frequency_table": "Rotating lag frequency at several advance ratios: the flight speed divided by the tip "
                                 "speed, then the frequency per revolution. Linear in between, constant beyond the ends. "
                                 "Use it instead of one lag frequency when the frequency changes with collective pitch.",
    "rotor_lag_damping": "Damping of the blade lag motion as a fraction of critical. The lag damping reference sets "
                         "whether the rotating or the nonrotating lag frequency is meant.",
    "wing_pylon_cg": "Centre of gravity of the rigid pylon, without the rotor, measured from the wing reference point: "
                     "x, y, z in metres.",
    "wing_pylon_inertia": "Moments of inertia of the rigid pylon, without the rotor, about the wing reference point: "
                          "Ixx, Iyy, Izz in kg m^2.",
    "wing_bending_exponent": "Shape of the bending modes along the wing: deflection grows as the span fraction to this "
                             "power (default 2, a parabola).",
    "wing_torsion_exponent": "Shape of the torsion along the wing: twist grows as the span fraction to this power "
                             "(default 1, linear).",
    "aero_derivative_area": "Wing area S that the given stability derivatives were divided by, of the complete aircraft "
                            "[m^2]. Empty: the reference area of this run.",
    "aero_derivative_chord": "Chord c of the given pitching moments and pitch-rate derivatives [m]. Empty: the "
                             "reference chord of this run.",
    "aero_derivative_span": "Span b, tip to tip, of the given rolling and yawing moments and of the roll- and yaw-rate "
                            "derivatives [m]. Empty: the reference span of this run.",
    "aero_derivative_point": "Point x, y, z [m] about which the given moments were measured. Empty: the reference point "
                             "of this run.",
    "loads_method": "How net structural loads are recovered from the dynamic response.",
    "mass_matrix_file": "Structural mass matrix of the finite element run that gave the modes. With it the station loads "
                        "include the inertia of the structure (net loads). Accepted: Nastran OUTPUT4 with MGG or MGH, DMIG "
                        "cards, or an Abaqus mass matrix. Same units as the structure file.",
    "mass_matrix_name": "Which matrix to use when the file holds several. Empty: MGG, then MGH, else the only one.",
    "modal_matrices_file": "Generalized mass, stiffness and damping matrices (Nastran SMHH, SKHH, SBHH as OUTPUT4 or DMI), "
                           "one row and column per mode of the structure file. Each one given replaces the values that came "
                           "with the modes, for example after a change of fuel or stores.",
    "mode_stress_file": "Element stresses of each mode, from the program that gave the modes: a Nastran .f06 with STRESS or "
                        "FORCE output, DMI cards, or a text table. With it element stresses can be computed for imported modes.",
    "modal_mass": "Generalized masses of the imported modes: taken from the file when it has them, otherwise 1 "
                  "(the shapes are then taken as mass-normalised) with a warning.",
    "thickness_section": "Airfoil thickness shape of every lifting surface for the supersonic panel method and "
                         "third-order piston theory; flat (no thickness) when empty. The word deck takes it from the "
                         "PAFOIL7 cards of a ZAERO deck. Body plates stay flat; bodies keep the linear theory.",
}
# config-file grammar, separate from the help text
KEY_SYNTAX = {
    "group_thickness": "group_thickness Skin, 0.003, Spar, 0.005  (group name, thickness [m])",
    "store_at": "store_at 1.2, 5.0, -0.3", "store_cg": "store_cg 0.10, 0.0, -0.30",
    "store_inertia": "store_inertia 4.0, 60.0, 60.0", "rpm_range": "rpm_range 2000, 9000, 29",
    "map_scales": "map_scales 0.25, 4.0, 9", "map_modes": "map_modes 3, 4",
    "altitudes": "altitudes 0, 11000, 45", "matched_alt_range": "matched_alt_range -1000, 20000",
    "scan_velocities": "scan_velocities 5, 200, 40", "tm_velocities": "tm_velocities 4.0, 6.0, 8.0",
    "statespace_velocities": "statespace_velocities 100, 150",
    "mach_list": "mach_list 0.5, 0.68, 0.9", "mach_densities": "mach_densities 0.39, 0.19, 0.09",
    "response_table": "response_table 0, 0, 0.01, 0.017, 0.11, 0.017, 0.12, 0  (time, value pairs)",
    "response_nodes": "response_nodes 21, 35", "section_zeta": "section_zeta 0.001, 0.013, 0",
    "gust_weights": "gust_weights 60000, 80000, 55000", "nonlinear_scan": "nonlinear_scan 0, 1.2, 13",
    "trim_weights": "trim_weights aileron_out, 1.0, aileron_in, 1.0",
    "qhh_k_list": "qhh_k_list 0.0, 0.05, 0.1, 0.2", "aic_correction_k_list": "aic_correction_k_list 0.0, 0.05, 0.1, 0.2",
    "velocities": "velocities 10, 300, 146", "gust_gradients": "gust_gradients 9, 107, 10",
    "alphas": "alphas -2, 10, 7", "deflections": "deflections aileron, 5, flap, 10",
    "hinge_dof": "hinge_dof aileron, flap  (or: all)", "modes_select": "modes_select 1, 2, 4",
    "modes_omit": "modes_omit 3", "mode_damping": "mode_damping 0.02, 0.02, 0.03",
    "damping_table": "damping_table 5 0.01, 50 0.03", "control_limits": "control_limits elevator, -25, 20",
    "matched_loads": "matched_loads root.Mx, root.My", "actuator_limit": "actuator_limit 20  (or one value per actuator: 20, 25)",
    "actuator_rate_limit": "actuator_rate_limit 60  (or one value per actuator: 60, 80)",
    "trim_other_half": "trim_other_half config_antisymmetric.txt",
    "initial_trim": "initial_trim config_level_flight.txt",
    "asym_other_half": "asym_other_half config_antisymmetric.txt",
    "asym_mass": "asym_mass1 1.2, 5.0, -0.3, 80",
    "trim_links": "trim_links flap, alpha, 0.5",
    "aero_derivative_point": "aero_derivative_point 3.2, 0, 0.1",
    "trim_constraints": "trim_constraints elevator.hinge, -200, 200, root.Mx, -1e5, 1e5",
    "trim_load_weights": "trim_load_weights root.Mx, 1e4  (or an element stress: element110.sa1, 5e7)",
    "vn_altitudes": "vn_altitudes 0, 3000, 6000",
    "struct_rotate": "struct_rotate z, 90  (pairs may be chained: z, 90, x, 180)",
    "trim_fixed": "trim_fixed alpha, 2, roll_rate, 0", "sensors": "sensors tip_accel, root_bending",
    "feedback_gains": "feedback_gains 0.5, 0.1", "sweep_pairs": "sweep_pairs 100, 1.0, 150, 0.9",
    "command_table": "command_table 0, 0, 0.5, -2, 1.0, 0", "actuator": "actuator 394800, 12750, 188",
    "damping_levels": "damping_levels 0, 0.01, 0.02", "k_list": "k_list 0, 0.1, 0.2",
    "modal_mass": "modal_mass 1.0, 1.0, 1.0  (or: unit, or: file)",
    "mass_matrix_file": "mass_matrix_file mgg.op4", "mass_matrix_name": "mass_matrix_name MGG",
    "gaf_replace_file": "gaf_replace_file qhc.op4", "gaf_replace_k": "gaf_replace_k 0, 0.1, 0.3",
    "gaf_replace_mach": "gaf_replace_mach 0.6, 0.8",
    "modal_matrices_file": "modal_matrices_file smhh.op4", "mode_stress_file": "mode_stress_file modes.f06",
    "rotor_twist_table": "rotor_twist_table 0.2, 12, 0.75, 0, 1.0, -5  (pairs r/R, twist deg)",
    "rotor_lag_frequency_table": "rotor_lag_frequency_table 0.3, 1.6, 1.0, 1.3  (pairs V/(Omega R), nu)",
    "wing_pylon_cg": "wing_pylon_cg -0.19, 0, 0", "wing_pylon_inertia": "wing_pylon_inertia 0, 257, 231",
    "thickness_section": "thickness_section naca65a004  (or: biconvex, 0.04 | wedge, 0.04 | bevel, 0.04, 0.2 | a file of x/c, z/c | deck)",
}
# neutral text of a default that is computed ("auto: <text>"); true for every case
DEFAULT_NOTE = {
    "aic_correction_motion": "pitch (angle of attack)", "aic_correction_modes": "every motion",
    "gust_psd_interp": "straight lines, or as the deck says",
    "mesh_order": "as in the file", "mesh_dim": "the highest dimension in the file",
    "unv_cs_matrix": "only needed when the file has rotated coordinate systems",
    "survey_source": "the flight case rows when there are any, else the V-n diagram",
    "spline_scope": "one per surface when every surface has its own structural nodes, else one for all",
    "beam_cg": "on the elastic axis (no offset)",
    "bref": "half the mean aerodynamic chord of the lifting surfaces",
    "nmodes": "every mode in the file (4 for built-in models and models solved here)",
    "effectiveness_output": "roll on a full model, lift on a half model",
    "gust_direction": "vertical",
    "spline": "chosen from the structure model",
    "aero_method": "chosen from the model and the Mach number",
    "mode_symmetry": "the modes matching the symmetry condition",
    "nonlinear_residual": "on when the finite-element matrices are available",
    "x_ref": "a quarter of the mean chord behind the root leading edge",
    "airfoil": "flat plate unless a surface has its own camber line",
    "nlag_gust": "chosen so that the gust fit error is small",
    "zona7_control": "chosen from the leading-edge Mach number",
    "damping_type": "structural damping g",
    "cload_file": "cload.inp (CalculiX card); force.bdf (Nastran cards) when the structure is a Nastran model",
}


_TYPES = ("str", "int", "float", "bool", "list", "vec", "path", "any")


def apply_words(modules, extra_dicts=()) -> dict:
    """Replace the help texts of the catalogue dicts in place (``key: (desc, type)``).

    ``modules``: modules whose module-level dicts are scanned; ``extra_dicts``: more dicts (the per-route key
    groups, which are copies).  Returns {module name or 'routes': number of texts changed} (a dict is counted
    once, under the first owner that reaches it)."""
    seen: set[int] = set()
    counts: dict[str, int] = {}

    def one(d) -> int:
        if id(d) in seen or not isinstance(d, dict) or not d:
            return 0
        seen.add(id(d))
        n = 0
        for k, v in list(d.items()):
            if not (isinstance(v, tuple) and len(v) == 2 and isinstance(v[0], str) and v[1] in _TYPES):
                continue
            new = KEY_HELP.get(k)
            if new is None:
                continue
            if isinstance(new, list):
                new = next((txt for pre, txt in new if v[0].startswith(pre)), None)
                if new is None:
                    continue
            if new != v[0]:
                d[k] = (new, v[1])
                n += 1
        return n

    for mod in modules:
        counts[mod.__name__.rsplit(".", 1)[-1]] = sum(one(d) for d in list(vars(mod).values()))
    counts["route groups (copies)"] = sum(one(d) for d in extra_dicts)
    return counts
