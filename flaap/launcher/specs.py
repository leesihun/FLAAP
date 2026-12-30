"""Route specifications: which keys each ``model`` / ``mode`` accepts, defaults
and validation rules (AI-CAE4ALL ``MethodSpec`` analogue)."""
from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path
from typing import Any, Callable

from .diagnostics import DiagnosticReport, Severity
from .parser import ParsedConfig
from . import words_spec as W
from . import study_spec as _study              # parameter study: study_key / study_values, for every route

# ----------------------------------------------------------------- key catalogue
# key -> (description, type) ; type in {"str","int","float","bool","list","vec","path","any"}
COMMON_KEYS: dict[str, tuple[str, str]] = {
    "model": ("analysis route (modal, aero, flutter, gust, trim, maneuver, tsd, uvlm, freeplay, ase, whirl, transient)",
              "str"),
    "mode": ("operation inside the route", "str"),
    "title": ("case title (keeps case)", "str"),
    "output_dir": ("output directory (default output/<config name>)", "path"),
    "plots": ("write PNG figures", "bool"),
    "verbose": ("print progress", "bool"),
    "output_json": ("also write every result file as JSON (default: text only)", "bool"),
    "export": ("post-processing / matrix files written to <output>/export/: vtk, tecplot, unv, op4, mat, npz, "
               "nastran_aero (or all); default none", "list"),
    **_study.STUDY_KEYS,
}
STRUCTURE_KEYS: dict[str, tuple[str, str]] = {
    "structure": ("goland | goland_ctrl | beam | agard445 | demo_aircraft | plate | nastran | ansys | openradioss | "
                  "openradioss_eig | calculix | geometry | stl | gmsh | legacy | unv | nastran_pch | nastran_op2 | "
                  "abaqus | modal_txt | zaero_fre", "str"),
    "structure_file": ("modal result file: .f06 (nastran; a .bdf / .dat / .nas run or bulk deck instead is "
                       "solved here - shell FE of CQUAD4/CQUADR/CTRIA3 + PSHELL/MAT1/MAT2, CONM2, RBE2/RBE3, SPC of "
                       "the case control), ANSYS modal text, OpenRadioss starter deck, "
                       "Radioss /EIG mode VTK folder / <run>A001.vtk / engine listing (openradioss_eig), "
                       "CalculiX *FREQUENCY .frd (calculix), STL/STEP (geometry), gmsh .geo/.msh/STEP (gmsh), "
                       "legacy input directory, universal file .unv / .uff (unv), Nastran punch .pch "
                       "(nastran_pch), Nastran .op2 (nastran_op2), Abaqus .dat with *NODE PRINT eigenvectors "
                       "(abaqus), FLAAP modes.txt (modal_txt), ZAERO free-format modal file .fre (zaero_fre)", "path"),
    "bulk_file": ("Nastran bulk data with the GRID cards when the .f06 has no bulk data echo (ECHO = NONE): "
                  ".bdf / .dat, or an .f06 of the same FE model with the echo (default: a bulk file with the "
                  "same name next to the .f06); openradioss_eig: "
                  "starter deck *_0000.rad (SI coordinates, units, generalized masses); calculix: the ccx input "
                  "deck .inp - maps 3-D-expanded shell/beam .frd nodes onto the deck nodes, gives the "
                  "shell mesh for auto aero and the *BOUNDARY-clamped nodes; nastran_pch / nastran_op2: bulk "
                  "data with the GRIDs (default: same name next to the .pch / .op2; an OP2 with GEOM1 needs "
                  "none); abaqus: the flat .inp of the run (default: same name next to the .dat)", "path"),
    "subcase": ("nastran / nastran_pch / nastran_op2: SOL 103 SUBCASE id to read when the file holds several "
                "(default: the first); modal mode static: the SUBCASE whose LOAD and SPC sets are solved", "int"),
    "mode_files": ("openradioss_eig: folder or <run>A001.vtk of the anim_to_vtk mode files "
                   "(when structure_file is the listing)", "path"),
    "frequency_file": ("openradioss_eig: engine listing / 'mode frequency' table overriding the VTK TIME "
                       "frequencies (solver units); calculix: .dat with the eigenvalue table "
                       "(default: the .dat next to the .frd); nastran_pch / nastran_op2: the .f06 of the run for "
                       "the generalized masses (default: the .f06 next to it)", "path"),
    "radioss_units": ("openradioss_eig: mass, length, time units of the run when no starter deck gives "
                      "them (e.g. kg, mm, ms; 't' for tonne; default SI)", "list"),
    "nmodes": ("number of structural modes (default: every mode in the file for nastran / ansys / calculix / "
               "openradioss_eig / legacy; 4 for presets and FE models solved here; nastran bulk deck: ND of "
               "the case-control EIGRL, else 10)", "int"),
    "rigid_modes": ("nastran: keep the rigid-body modes of a free-free SOL 103 run (zero stiffness) in front "
                    "of the nmodes elastic ones, for free-flying flutter / body-freedom analysis", "bool"),
    "unsupported_cards": ("nastran bulk / run deck (.bdf / .dat / .nas) solved here: error (default) | ignore. "
                          "Cards that change stiffness, mass or constraints but are not modelled by FLAAP's FE "
                          "(e.g. CQUAD8, CTRIA6, DMIG, MAT9, SPOINT) stop the run with their names and counts; "
                          "ignore solves without them with a WARNING (not the deck's model) - the remedy is to "
                          "import the Nastran modes (.f06 / nastran_op2 / nastran_pch)", "str"),
    "nastran_laminate_shear": ("PCOMP / PCOMPG transverse shear: energy (default; ply stress from unit "
                                "bending, the MSC Nastran Reference Guide ch. 4 formula), mean (older "
                                "5/6 sum of G t, far too stiff for a sandwich) or parabolic (assumed shear "
                                "stress profile)", "str"),
    "nastran_corner_thickness": ("nastran bulk deck (.bdf / .dat / .nas) solved here: how CQUAD4 / CTRIA3 corner "
                                 "thicknesses T1..T4 enter. mean (default) = constant element thickness = mean of "
                                 "T1..T4 (reproduces MSC's HA145 bevelled plate within 1 % on f1-f3); interp = "
                                 "interpolate Ti to the quad integration points (+3 to +7 % there). The MSC "
                                 "documentation does not say which Nastran does", "str"),
    "nastran_dampers": ("nastran bulk deck solved here: include (default) = the viscous dampers of the deck "
                        "(CDAMP1 / CDAMP2, CVISC, PBUSH B) become the full modal damping matrix B_hh = Phi^T B Phi, "
                        "added to the modal damping of 'damping' (PK, p and g flutter, time-domain routes; the K "
                        "method has no damping); ignore = leave them out (results before 2026-12-22)", "str"),
    "nastran_reduction": ("nastran bulk deck solved here: none (default) = modes of the full model; guyan = modes of "
                          "the analysis set given by the ASET / ASET1 / OMIT / OMIT1 (BSET, CSET, SUPORT) cards, the other "
                          "DOFs condensed statically as in Nastran. Static solutions use the full stiffness in both "
                          "cases (same result)", "str"),
    "spc_set": ("nastran bulk deck solved here: SPC set of the deck to apply instead of the one its case control "
                "selects (default: the case control). For a half model whose deck holds a symmetric and an antisymmetric "
                "SPC set, so that one deck serves both solutions; 0 = no SPC set", "int"),
    "rigid_body_axes": ("free-free model -> body-axis rigid DOFs (+ elastic modes): plunge, pitch [, roll, surge, "
                        "lateral, yaw], built from the rigid modes (f < rigid_hz), e.g. a Nastran run with "
                        "rigid_modes true; logs mass, CG and inertia. Needed for trim static / maneuver / free "
                        "gust response of an imported aircraft (default none; trim static / maneuver checked on an "
                        "imported nastran / ansys / calculix / openradioss_eig / legacy model: plunge, pitch, with "
                        "rigid_modes true for nastran)", "list"),
    "rigid_body_ref": ("rigid_body_axes reference point x, y, z [m] (pitch axis; default: the CG "
                       "found from the rigid modes)", "vec"),
    "rigid_hz": ("rigid_body_axes: modes below this frequency [Hz] are rigid-body modes (default 0.5)", "float"),
    "rigid_body_shapes": ("rigid_body_axes mode shapes: ideal (exact rigid motion; default) | modes "
                          "(combination of the imported rigid modes)", "str"),
    "damping": ("modal damping ratio zeta", "float"),
    "allow_negative_damping": ("accept damping < 0 (a destabilising structural damping, e.g. for a sensitivity "
                               "study); without it a negative damping is an error", "bool"),
    "units": ("unit system of the structure file: si (m, kg, s) | mm_tonne_s | mm_kg_s | cm_g_s | in_lbf_s "
              "(in, lbf s^2/in, s) | ft_slug_s; sets length_scale / mass_scale (an explicit length_scale / "
              "mass_scale overrides it).  The run log prints the structure bounding box to check it", "str"),
    "length_scale": ("multiply coordinates (e.g. 0.0254 for inch -> m); usually set through units", "float"),
    "mass_scale": ("multiply generalized masses; usually set through units", "float"),
    "struct_mirror": ("mirror the structure about the plane normal to x | y | z (y = left <-> right); "
                      "applied first", "str"),
    "struct_rotate": ("rotate the structure: axis, degrees (right-hand rule), e.g. 'z, 90'; pairs may be "
                      "chained ('z, 90, x, 180'); applied after the mirror", "list"),
    "struct_translate": ("shift the structure dx, dy, dz [m] (after length_scale, mirror and rotation)", "vec"),
    "experimental_frequencies": ("AGARD 445.6: replace FE frequencies by measured ones", "bool"),
    "measured_frequencies": ("measured (ground vibration test) frequencies that replace the computed ones: mode "
                             "number, Hz pairs, e.g. '1, 9.60, 2, 38.17'; mode numbers of the modal analysis (model modal). "
                             "Mode shapes and generalized masses stay, so the modal stiffness follows the test; "
                             "modes not listed keep the computed value. Static solutions of the FE model itself "
                             "(element stresses, restrained trim) keep the model's stiffness", "list"),
    "fe_factors": ("structure nastran with a bulk / run deck only: factors on properties of the deck, applied "
                   "before the modes are solved (the file is not changed): kind:number, factor pairs, e.g. "
                   "'E:1, 1.05, T:3, 0.97'. Kinds: E stiffness and RHO density of a material (MID); T thickness of a "
                   "shell / shear panel / laminate (PID); A, I, J section of a bar / beam / rod (PID); K spring or "
                   "bushing (property id, CELAS2: element id); M mass and inertia of a CONM2 (EID)", "list"),
    "nelem": ("structure goland / goland_ctrl / beam only: number of finite elements of the beam "
              "model (mesh refinement of the preset; default 20)", "int"),
    "beam_span": ("structure beam only: length of the cantilever beam from the root along the elastic axis [m]; "
                  "needed", "float"),
    "beam_chord": ("structure beam only: chord of the rectangular aero planform [m]; the leading edge is x = 0; "
                   "needed", "float"),
    "beam_ei": ("structure beam only: bending stiffness EI about the chordwise axis [N m^2]; needed", "float"),
    "beam_gj": ("structure beam only: torsional stiffness GJ [N m^2]; needed", "float"),
    "beam_mass": ("structure beam only: mass per unit length [kg/m]; needed", "float"),
    "beam_inertia": ("structure beam only: pitch inertia per unit length about the elastic axis [kg m] "
                     "(kg m^2 per m; the Goland value 8.64 is about the elastic axis); must exceed "
                     "mass x (cg - ea)^2 x chord^2; needed", "float"),
    "beam_ea": ("structure beam only: elastic axis position as a fraction of the chord behind the leading edge "
                "(0 ... 1, Goland 0.33); needed", "float"),
    "beam_cg": ("structure beam only: centre-of-gravity position as a fraction of the chord behind the leading "
                "edge (0 ... 1, Goland 0.43); default beam_ea (no offset)", "float"),
    "beam_sweep": ("structure goland / goland_ctrl / beam only: sweep of the beam's elastic axis [deg], positive "
                   "aft (default 0).  The beam (Goland: length 6.096 m, Goland section properties normal to the "
                   "axis; beam: beam_span) and "
                   "the planform are sheared together: streamwise chord kept, semispan span cos(sweep).  Bending "
                   "slope beta and twist theta about the axis give the streamwise section rotation "
                   "theta cos(sweep) - beta sin(sweep) (wash-out aft, wash-in forward: flutter vs divergence)",
                   "float"),
    # plate / geometry FE
    "plate_root_le": ("plate root leading edge x, y, z [m]", "vec"),
    "plate_root_chord": ("plate root chord [m]", "float"),
    "plate_tip_le": ("plate tip leading edge x, y, z [m]", "vec"),
    "plate_tip_chord": ("plate tip chord [m]", "float"),
    "plate_nchord": ("plate FE elements chordwise", "int"),
    "plate_nspan": ("plate FE elements spanwise", "int"),
    "thickness": ("plate / shell thickness [m]", "float"),
    "material": ("aluminum | steel | titanium | cfrp_quasi | custom", "str"),
    "young": ("Young's modulus [Pa]", "float"),
    "poisson": ("Poisson ratio", "float"),
    "material_density": ("material density [kg/m^3]", "float"),
    "clamp": ("clamp condition: 'y, 0.0' (axis, coordinate) or none", "any"),
    "clamp_range": ("plate: clamp only the part of the clamp line between two coordinates [m] along it: 'lo, hi' "
                    "(a partial root fixture; the rest of the root edge is free)", "list"),
    "clamp_spring": ("plate: rotational stiffness of the root fixture [N m/rad per metre of clamp line] for the "
                     "rotation normal to the clamp line (a compliant fixture); unset = rigid clamp", "float"),
    "plate_supports": ("plate: support of each edge instead of clamp: pairs of edge (root, tip, le, te or all) and "
                       "support (free, clamped or simple = deflection held, rotations free), e.g. 'all simple' or "
                       "'root clamped, te simple'; an edge not named is free", "list"),
    "fe_type": ("geometry FE: shell (midsurface) | solid (tetra)", "str"),
    "mesh_size": ("target FE element size [m] for geometry meshing", "float"),
    "element": ("solid element for geometry FE: tet10 | tet4", "str"),
    # gmsh mesher
    "clamp_group": ("gmsh: physical group name(s) whose nodes are clamped (replaces clamp)", "list"),
    "mesh_order": ("gmsh: element order 1 (tri3/quad4/tet4/hex8) | 2 (tet10); unset: 2 for a generated solid "
                   "mesh (tet4 locks in bending), 1 for shells", "int"),
    "recombine": ("gmsh: recombine surface triangles into quad4 (Mesh.RecombineAll)", "bool"),
    "mesh_dim": ("gmsh: mesh dimension 2 (shells) | 3 (solids); default: highest entity dimension", "int"),
    "mesh_algorithm": ("gmsh: Mesh.Algorithm (2-D: 1 MeshAdapt, 5 Delaunay, 6 Frontal-Delaunay, 8 quads)", "int"),
    "group_thickness": ("gmsh: per physical group shell thickness [m]: name, t, name, t, ...", "list"),
    "mesh_save": ("gmsh: also write the FE mesh to this .msh file (relative to the config)", "path"),
}
from .import_spec import (IMPORT_KEY_STRUCTURES, IMPORT_KEYS, IMPORT_STRUCTURES,  # noqa: E402 - modal-data importers
                          IMPORT_UNITS_ASKED, import_rules, mass_matrix_rules, modal_matrices_rules,
                          mode_stress_rules)
STRUCTURE_KEYS.update(IMPORT_KEYS)
# structure keys read by some structure types only (builder._build_structure_raw); set for another structure they
# are ignored (CFG-KEY-002) and Studio hides them
_FE_MAT = ("plate", "gmsh", "geometry", "stl")
KEY_STRUCTURES: dict[str, tuple[str, ...]] = {
    "nelem": ("goland", "goland_ctrl", "beam"),
    "beam_sweep": ("goland", "goland_ctrl", "beam"),
    **{k: ("beam",) for k in ("beam_span", "beam_chord", "beam_ei", "beam_gj", "beam_mass", "beam_inertia",
                              "beam_ea", "beam_cg")},
    "experimental_frequencies": ("agard445",),
    "rigid_modes": ("nastran",),
    "monitor_points": ("nastran",),
    "grid_force_balance": ("nastran",),
    "fe_factors": ("nastran",),
    "unsupported_cards": ("nastran",),
    "nastran_laminate_shear": ("nastran",),
    "nastran_corner_thickness": ("nastran",),
    "nastran_dampers": ("nastran",),
    "nastran_reduction": ("nastran",),
    "spc_set": ("nastran",),
    "spline_parts": ("nastran",),
    "subcase": ("nastran",),
    "bulk_file":("nastran", "ansys", "openradioss_eig", "calculix"),
    "mode_files": ("openradioss_eig",),
    "radioss_units": ("openradioss_eig",),
    "units": ("nastran", "ansys", "calculix", "legacy"),
    "frequency_file": ("openradioss_eig", "calculix"),
    **{k: ("plate",) for k in ("plate_root_le", "plate_root_chord", "plate_tip_le", "plate_tip_chord",
                               "plate_nchord", "plate_nspan")},
    **{k: _FE_MAT for k in ("material", "young", "poisson", "material_density", "thickness", "clamp")},
    **{k: ("plate",) for k in ("clamp_range", "clamp_spring", "plate_supports")},
    **{k: ("gmsh",) for k in ("clamp_group", "mesh_order", "recombine", "mesh_dim", "mesh_algorithm",
                              "group_thickness", "mesh_save")},
    "mesh_size": ("gmsh", "geometry", "stl"),
    "fe_type": ("geometry", "stl"),
    "element": ("geometry", "stl"),
}
for _k, _s in IMPORT_KEY_STRUCTURES.items():
    KEY_STRUCTURES[_k] = KEY_STRUCTURES.get(_k, ()) + _s
AERO_KEYS: dict[str, tuple[str, str]] = {
    "tsd_panel_loads": ("project TSD pressure onto boxes preserving force, moment and modal work", "bool"),
    "tsd_increment": ("local TSD minus flat TSD pressure correction on named DLM/zona6 surfaces, e.g. wing,tail:naca0006; inner+outer joins the panels of a cranked wing; also wings with dihedral, vertical tails and left wings, each from root to tip", "str"),
    "tsd_beta": ("sideslip [deg] of the steady flow of the tsd_increment surfaces, wind from the right positive: loads a "
                 "vertical tail and wings with dihedral (default 0; models without symmetry only)", "float"),
    "tsd_interaction": ("solve two-way pressure feedback with other surfaces and body panels for tsd_increment", "bool"),
    "tsd_interaction_rank": ("maximum induced normalwash rank per surface (default full numerical rank)", "int"),
    "mach": ("free-stream Mach number", "float"),
    "bref": ("reference semi-chord b [m] = c_ref / 2, conventionally MAC / 2; only scales the reduced frequency "
             "k = w b / V (flutter speeds and frequencies do not depend on it, as long as kmax still covers the "
             "frequencies of interest: w_max = kmax V / b). Default: the preset's literature value, else MAC / 2 "
             "of the aero surfaces (area-weighted mean aerodynamic chord)", "float"),
    "symmetry": ("none | symmetric | antisymmetric (about y = 0)", "str"),
    "ground_height": ("ground effect: height [m] of the plane z = 0 of the model above the ground (a flat ground parallel to "
                      "the flow, by images of the lifting surfaces; doublet lattice and vortex lattice, Mach below 1). "
                      "Default: free air", "float"),
    "control_hinge_axis": ("control-surface rotation: streamwise (default; streamwise slope = deflection) | hinge "
                           "(rotation about the swept hinge line, slope = deflection x cos(hinge sweep))", "str"),
    "kmax": ("largest reduced frequency in the GAF table", "float"),
    "nk": ("number of reduced frequencies (a gust adds points where the aircraft is long, so that the gust phase "
           "between nose and tail stays resolved)", "int"),
    "k_list": ("explicit reduced frequency list", "list"),
    "spline": ("ips | fps (finite plate: free edges, so less curl beyond the outer structural nodes; Nastran METH FPS) | "
               "tps | rbf | beam | legacy | volume (3-D thin-plate radial-basis spline with a linear "
               "polynomial: no plane, so wings, fins, winglets and T-tails share one spline; normalwash from the "
               "displacement gradient on each box's own normal)", "str"),
    "spline_scope": ("global (one spline over all surfaces; default) | surface (one spline per lifting surface "
                     "on the structural nodes lying on that panel - multi-panel / canted / vertical surfaces). "
                     "Unset with a planar spline over surfaces in different planes (> 1 deg): surface, with a "
                     "notice (CFG-SPLINE-001); global given explicitly there is an error (CFG-SPLINE-002)",
                     "str"),
    "spline_parts": ("nastran bulk deck, planar spline: separate (default) = a flap or aileron that hangs on the wing by "
                     "springs or hinge links (no common grids) gets its own spline, so the slope jump at the hinge is "
                     "kept (notice CFG-SPLINE-004) | joined = one spline over the hinge line", "str"),
    "spline_tol": ("spline_scope surface: max distance of a node from the panel plane, as a fraction of the "
                   "mean chord (default 0.15)", "float"),
    "spline_nodes": ("spline_scope surface: max structural nodes per surface (planform-uniform subset, "
                     "default 250)", "int"),
    "align_controls": ("yes: move the box edges of each surfaceN that has controls onto the hinge line and the "
                       "eta ends of its controls (nchord / nspan may change by a few boxes); auto planforms always "
                       "do this. The hinge line of a flap or aileron that is a separate part of a nastran bulk deck "
                       "is followed unless this is no (see spline_parts)", "bool"),
    "align_wakes": ("span divisions of a surface that lies behind another one (tail behind a wing, wing behind a canard): "
                    "auto (default) = put its box edges on the trailing lines of the front surface where a line would pass "
                    "close to the middle of a box (the load of the rear surface then depends on the box counts) | yes = "
                    "always | no = keep nspan as given (warning CFG-MESH-005). nspan may change by a few boxes; surfaces "
                    "with a span_spacingN row and meshes of an aero_deck stay as given", "str"),
    "spline_bulk": ("spline_scope surface + structure nastran: Nastran bulk file (or ZAERO deck: SPLINE1/2 + PANLST + "
                    "SET1 / SETADD + ATTACH) whose SPLINE1/2/4 + SET1 cards give the structural grids of each surface; "
                    "a surface whose name ends in the CAERO1 / CAERO7 id uses exactly those grids (>= 3, not on a "
                    "line): the id is the digits after the last '_' (bl15_78001), or the trailing digits of a name "
                    "without '_' (caero1001).  Several splines on one panel keep their box ranges, and ATTACH boxes "
                    "move rigidly with their grid, when the surface has the panel's box counts", "path"),
    "aero_method": ("auto (default: zona6 when the model has a fuselage - an auto-generated body part or bodyN - "
                    "and M < 1, else dlm; sonic at M = 1, zona7 above, both with the bodies) | dlm (flat lifting surfaces only; a fuselage stays a flat DLM plate) | "
                    "zona6 (wing-body panel method: DLM wings + 3-D source-panel bodies, M < 1) | tsd | "
                    "uvlm (linearised UVLM, M = 0) | machbox | piston (supersonic, M > 1) | zona7 (ZONA51-type "
                    "supersonic constant-pressure panels: interfering, non-coplanar surfaces, M > 1; with bodyN also moving bodies: "
                    "line doublets on the body axis + panels around the body for the wing-body interference) | sonic (the same panels "
                    "with the linear theory of Mach 1 exactly, bodies included, no shocks or thickness) | strip "
                    "(Theodorsen strip theory on every spanwise box row, M < 1: flutter, trim, gust, transient, "
                    "ase, maneuver and freeplay; strip_theodorsen; the CAERO4 strips of an aero_deck; trailing-edge controls, "
                    "all-movable surfaces, a flap of the FE model on its own hinge line and a flap given as its own "
                    "surface behind the wing included)", "str"),
    "mode_symmetry": ("full-span structure with symmetry symmetric / antisymmetric: auto (default) keeps only the "
                      "modes of the matching parity about y = 0 (an antisymmetric mode on a symmetric half model "
                      "gets the wrong aerodynamic forces); sym | anti force one parity; all keeps every mode", "str"),
    "body_auto": ("aero_method auto / zona6: yes (default) turns the auto-generated body plates (body, body1, ...) into "
                  "one closed 3-D body fitted to the fuselage nodes; no keeps them as flat panels. With aero_method zona7 / "
                  "sonic chosen by hand the plates stay flat unless this is yes", "bool"),
    "body_n_axial": ("bodies: axial panel rows of each body (default 16)", "int"),
    "body_n_circ": ("bodies: panels around each body section (default 12; half the number on a "
                    "symmetric half model)", "int"),
    "machbox_nx": ("Mach box: boxes along the root chord (default 60)", "int"),
    "zona7_control": ("zona7: control point chord fraction of the boxes: auto (default; per strip 0.95 behind a "
                      "subsonic leading edge, 0.5 behind a supersonic one, blended for edge Mach 1 - 1.5, at least 0.75 where "
                      "sqrt(M^2 - 1) x box width is below about 1.1 box chords) or a "
                      "number in (0, 1]", "str"),
    "piston_sides": ("exposed faces: 2 (wing) or 1 (flat panel, piston_order 1 or 2 only)", "int"),
    "piston_order": ("piston theory: 1 (4/M), Van Dyke 2nd order (default 2) or 3 = third-order piston theory "
                     "with the section thickness (thickness_section, thickness_alpha) and the point-pressure "
                     "coefficients of piston_coefficients (piston | van_dyke | van_dyke_sweep); Nastran CAERO5 "
                     "NTHRY 0 / 1 / 2 = piston_order 3 with piston_coefficients piston / van_dyke / van_dyke_sweep "
                     "(an aero_deck with CAERO5 / PAERO5 cards sets both, the thickness and the mean incidence from "
                     "the cards)", "int"),
    "piston_coefficients": ("needs piston_order 3 (other orders ignore it, CFG-THICK-005): point-pressure "
                            "coefficients, piston (default; Ashley-Zartarian, sweep invariant; the analogue of "
                            "Nastran CAERO5 NTHRY 0) | van_dyke (Van Dyke 2nd order, no sweep correction = NTHRY 1) "
                            "| van_dyke_sweep (Van Dyke with the sweep correction of the box sweep = NTHRY 2; needs "
                            "M cos(sweep) > 1 on every box)", "str"),
    "thickness_section": ("zona7 / piston order 3: section thickness of every lifting surface (default flat = "
                          "none): nacaMPXX | naca65a004 | biconvex, T | wedge, T [, xm] | bevel, T, Lf [, La] | "
                          "file of x/c z/c (closed contour, upper surface first) | deck (the PAFOIL7 cards of the "
                          "ZAERO deck in aero_deck, panel by panel); T = thickness/chord, xm, Lf, La "
                          "chord fractions. Body plates stay flat, for bodies (bodyN) see body_thickness; thickness_sectionN sets one surface", "list"),
    "thickness_alpha": ("zona7 / piston order 3 with thickness: mean incidence of the third-order thickness term "
                        "[deg] (default 0)", "float"),
    "thickness_sweep": ("zona7 with thickness: normal (default; 2-D relation in the plane normal to the box sweep "
                        "line, M_n = M cos sweep) | streamwise (free-stream M, streamwise slope)", "str"),
    "wake_chords": ("UVLM: wake length in reference chords (default 30)", "float"),
    "strip_theodorsen": ("aero_method strip: circulation function C(k) of the strips, exact (default; Theodorsen, Nastran PAERO4 CIRC 0) | jones (W. P. Jones two-term approximation 1 - 0.165/(1 - 0.041 i/k) - 0.335/(1 - 0.32 i/k), PAERO4 CIRC 2 of MSC example HA145D); an aero_deck with CAERO4 takes it from PAERO4", "str"),
    "tsd_thickness": ("TSD mean flow thickness: flat | naca65a004 | nacaMPXX (thickness XX %) | biconvexXX | the "
                      "path of a section coordinate file (its thickness, the same on the whole span)", "str"),
    "tsd_camber": ("TSD mean flow camber line: flat | nacaMPXX / nacaMP (NACA 4-digit mean line, e.g. naca2412) | "
                   "the path of a section coordinate file (its mean line, the same on the whole span)", "str"),
    "tsd_sections": ("TSD mean flow sections along the span: pairs 'span fraction, section' (0 = root, 1 = tip; "
                     "section = a section file path or a name such as naca2412), straight lofting in between; gives "
                     "thickness and camber and excludes tsd_thickness / tsd_camber; the single word deck takes both "
                     "from the PAFOIL7 cards of the ZAERO deck in aero_deck", "str"),
    "tsd_mean_file": ("steady background flow of the TSD taken from a flow-field file (CFD solution of the whole "
                      "configuration) instead of the TSD steady solver: text file with a line 'mach 0.85', a line with "
                      "the column names x y z and one of cp, mach (local) or phi_x, then the points; excludes the "
                      "section, incidence and boundary-layer keys. With tsd_mean_grid it is a PLOT3D solution (Q) file", "path"),
    "tsd_mean_grid": ("PLOT3D grid file of the solution in tsd_mean_file (structured, single or multi block, with or "
                      "without IBLANK; text, Fortran unformatted or C binary, found from the file)", "path"),
    "tsd_mean_axes": ("axis of the CFD file along x (aft), y (right) and z (up) of the model, for example x -z y for a "
                      "CFD model with y up (default x y z)", "str"),
    "tsd_mean_scale": ("length of one unit of the CFD file [m], for example 0.001 for mm (default 1)", "float"),
    "tsd_mean_shift": ("position of the origin of the CFD file in the model x, y, z [m] (default 0, 0, 0)", "vec"),
    "tsd_alpha": ("TSD mean flow angle of attack [deg]: nonlinear lifting mean flow for the GAFs / flutter "
                  "(default 0 = symmetric thickness flow)", "float"),
    "nchord": ("chordwise aero boxes of the automatic surface (preset planform or the one generated from the "
               "structure); ignored when surface1 ... are given, which carry their own counts. For the body/wing/"
               "tail/control split of a shell FE model, leaving it out sizes the boxes per piece: box chord <= "
               "0.08 x the shortest wavelength 2 pi bref/kmax", "int"),
    "nspan": ("spanwise aero boxes of the automatic surface; ignored when surface1 ... are given. Left out for "
              "the split of a shell FE model: per piece, box aspect ratio (width/chord) about 2", "int"),
}
# grid and placement of the flow file tsd_mean_file
TSD_MEAN_PLACE = ("tsd_mean_grid", "tsd_mean_axes", "tsd_mean_scale", "tsd_mean_shift")
TSD_NUMERICS = {
    "tsd_reynolds": ("Reynolds number of a turbulent boundary layer and wake coupled to the TSD flow (its displacement "
                     "thickness changes the steady pressure, the shock and the unsteady pressure); left out: inviscid flow",
                     "float"),
    "tsd_reynolds_length": ("length the Reynolds number tsd_reynolds is based on [m] (default: the root chord)", "float"),
    "tsd_transition": ("chord fraction where the boundary layer turns turbulent (default 0.05; laminar ahead of it)", "float"),
    "tsd_static_q": ("dynamic pressure [Pa] at which the wing is bent and twisted by its own steady lift: the TSD mean "
                     "flow is solved on that static equilibrium shape (clamped modes, aerodynamic load only, the given "
                     "shape is the unloaded one); left out: rigid shape", "float"),
    "tsd_edge_quadrature": ("include both physical edge intervals in TSD GAF integration by parts (default false)", "bool"),
    "tsd_coefficients": ("modified TSD flux coefficients: classic (default), ames or nlr; ames and nlr add "
                         "the swept-flow terms (phi_y^2 and phi_x phi_y), which swept wings with shocks need", "str"),
    "tsd_flux_scheme": ("streamwise flux, eo (Engquist-Osher split; also converges close to Mach 1) or murman (default)", "str"),
    "tsd_conservative_thickness": ("integrate the thickness flux over finite-volume faces including the nose (default false)", "bool"),
    "tsd_gamma": ("specific heat ratio of the tunnel gas (default 1.4)", "float"),
    "tsd_far_growth": ("largest cell growth ratio of the stretched TSD far-field grid (> 1): the outboard, normal, upstream "
                       "and downstream point counts are raised until it holds, so a large far field (high aspect ratio) "
                       "keeps resolved outer cells. Default: the point counts as given", "float"),
    "tsd_far_cell": ("largest outer cell of the stretched TSD far-field grid in root chords (default 1.5; 0 = no limit): the "
                     "point counts are raised until the last cell is that small. The default leaves the default-size "
                     "domain (aspect ratio up to about 3) as it is and fixes high-aspect-ratio wings, whose 20-chord "
                     "normal extent otherwise ends in 4-chord cells (flat plate, aspect ratio 20, k = 0.6: 49 % -> 1.5 % "
                     "against the doublet lattice)", "float"),
    "tsd_section2d": ("true two-dimensional TSD section: a rectangular unswept strip closed by a symmetry wall at both "
                      "span ends (tsd_ny points across it, GAFs integrate over its width); the flow is independent of y "
                      "(default false)", "bool"),
    "tsd_nx": ("TSD grid points chordwise on the wing (default 24)", "int"),
    "tsd_le_refine": ("how many times finer the TSD chordwise grid is at the leading edge than on average (default 1: "
                      "equal cells); the cells grow by 15 % each up to one common size, the number of points stays "
                      "tsd_nx. For thin round noses at incidence, whose suction peak equal cells miss", "float"),
    "tsd_ny": ("TSD grid points spanwise on the half wing (default 10)", "int"),
    "tsd_nz": ("TSD grid points normal to the wing (default 22)", "int"),
    "tsd_n_up": ("TSD upstream grid points (default 12)", "int"),
    "tsd_n_down": ("TSD downstream grid points (default 14)", "int"),
    "tsd_n_out": ("TSD outboard grid points (default 10)", "int"),
    "tsd_x_up": ("TSD upstream extent in root chords (default 4)", "float"),
    "tsd_x_down": ("TSD downstream extent in root chords (default 6)", "float"),
    "tsd_y_out": ("TSD outboard extent beyond the tip in root chords (default max(3, 1.5 semispan/chord))", "float"),
    "tsd_z_top": ("TSD normal far-field distance in root chords (default max(3, 2 semispan/chord))", "float"),
    "tsd_tol": ("TSD steady relative residual tolerance (default 1e-9)", "float"),
    "tsd_maxiter": ("TSD steady Newton iteration limit (default 40)", "int"),
    "tsd_ptc": ("TSD pseudo-transient recovery when Newton fails (default true)", "bool"),
    "tsd_ptc_maxiter": ("TSD recovery iteration limit (default 150)", "int"),
    "tsd_pml": ("TSD absorbing far-field layer for nonzero frequency (default true)", "bool"),
    "tsd_pml_frac": ("fraction of the outer domain occupied by the absorbing layer (default 0.4)", "float"),
    "tsd_pml_sigma": ("positive absorbing layer strength (default 1)", "float"),
}
AERO_KEYS.update(TSD_NUMERICS)
from .aero_db_spec import AERO_DB_KEYS, AERO_DB_METHOD_KEYS  # noqa: E402  GAF save / reuse / QHH / cache / AIC corr.
AERO_KEYS.update(AERO_DB_KEYS)
from .measured_spec import MEASURED_INDEXED, MEASURED_KEYS, MEASURED_METHOD_KEYS  # noqa: E402  given derivatives
AERO_KEYS.update(MEASURED_KEYS)
from .aero_geometry_spec import GEOMETRY_INDEXED, GEOMETRY_KEYS  # noqa: E402  box spacing, attach, body tables
AERO_KEYS.update(GEOMETRY_KEYS)
# method-specific aero options: read only with these aero_method values (CFG-KEY-003 otherwise; Studio hides them)
AERO_METHOD_KEYS: dict[str, tuple[str, ...]] = {
    "ground_height": ("auto", "dlm"),
    **{k: ("tsd",) for k in TSD_NUMERICS},
    "tsd_thickness": ("tsd",), "tsd_camber": ("tsd",), "tsd_sections": ("tsd",), "tsd_alpha": ("tsd",),
    **{k: ("tsd",) for k in ("tsd_mean_file", *TSD_MEAN_PLACE)},
    "tsd_panel_loads": ("tsd",), **{k: ("dlm", "zona6") for k in ("tsd_increment", "tsd_beta", "tsd_interaction", "tsd_interaction_rank")},
    "machbox_nx": ("machbox",), "piston_sides": ("piston",), "piston_order": ("piston",), "piston_coefficients": ("piston",),
    "align_wakes": ("auto", "dlm", "zona6", "sonic", "zona7", "uvlm"),
    "wake_chords": ("uvlm",), "zona7_control": ("zona7",), "zona7_fixed_cylinder": ("zona7",),
    "strip_theodorsen": ("strip",),
    "thickness_section": ("piston", "zona7"), "thickness_alpha": ("piston", "zona7"), "thickness_sweep": ("zona7",),
    **{k: ("auto", "zona6", "sonic", "zona7") for k in ("body_auto", "body_n_axial", "body_n_circ", "body_caps", "body_method")},
    "body_thickness": ("auto", "zona7"),
    "body_carry": ("auto", "zona6"), "body_carry_load": ("auto", "zona6"), "body_wake": ("auto", "zona6"),
}
AERO_METHOD_KEYS.update(AERO_DB_METHOD_KEYS)
AERO_METHOD_KEYS.update(MEASURED_METHOD_KEYS)
# static aerodynamics (model aero) is the steady vortex-lattice method on the rigid planform only: no unsteady /
# method keys, no spline (the structure, if given, only supplies the planform)
VLM_AERO_KEYS = {k: AERO_KEYS[k] for k in ("mach", "symmetry", "ground_height", "control_hinge_axis", "align_controls", "align_wakes", "nchord",
                                           "nspan", "body_n_axial", "body_n_circ")}   # body*: wing-body block
AERO_LOAD_KEYS = {
    "elastica_ei": ("constant bending stiffness [N m^2] for a static inextensible half-wing with VLM follower loads", "float"),
    "elastica_gj": ("torsion stiffness [N m^2], activates coupled bending and twist", "float"),
    "elastica_ea": ("elastic axis fraction of local chord from LE", "float"),
    "elastica_alpha_cl": ("2-D polar pairs of angle [deg relative to attached zero lift] and CL, coupled through VLM", "list"),
    "elastica_polar": ("signed section CL pairs: attached, measured, ... including 0,0. No extrapolation", "list"),
    "elastica_mass": ("uniform mass per length on the elastic axis [kg/m]", "float"),
    "elastica_inertia": ("polar mass moment per length about elastic axis [kg m]", "float"),
    "elastica_duration": ("step response from rest [s], requires mass and inertia", "float"),
    "elastica_steps": ("number of output intervals, default 100", "int"),
    "elastica_damping": ("mass proportional damping rate [1/s]", "float"),
    "elastica_lag": ("first order lag of the section lift correction [s], requires polar", "float"),
    "alpha": ("rigid incidence of the load case [deg] (default 0)", "float"),
    "alphas": ("incidence sweep start, stop, count [deg] with the deflections of the load case: CL, CD, Cm vs "
               "alpha and the drag polar (default: no sweep)", "list"),
    "deflections": ("control deflections of the load case: name, deg, name, deg, ... (controlN names; positive "
                    "trailing edge down)", "list"),
    "airfoil": ("section mean line of every lifting surface without its own airfoilN (not body plates, not fins "
                "with |dihedral| >= 60 deg): flat (default) | nacaMPXX / nacaMP (NACA 4-digit, e.g. naca2412) | "
                "file of x/c z/c. The VLM is a thin lifting surface: the camber enters the boundary condition "
                "(zero-lift angle, Cm0); the thickness XX is not modelled (use model tsd for thickness effects)",
                "str"),
    "cd0": ("section profile (viscous + pressure) drag coefficient, added to the induced drag: CD = cd0 + CDi. "
            "The VLM computes only the induced drag; default 0", "float"),
    "velocity": ("free-stream speed [m/s]: with it the load case also gives forces and moments", "float"),
    "density": ("air density [kg/m^3] (overrides altitude)", "float"),
    "altitude": ("ISA altitude [m]", "float"),
    "x_ref": ("moment reference x [m] (default: 1/4 of the mean chord behind the root leading edge of the "
              "reference wing = the largest lifting surface (with its mirror image when the left half is a separate "
              "surface); S, c_ref, span and AR are that wing's, a tail adds "
              "lift and moment but not reference area)", "float"),
}
FLIGHT_KEYS: dict[str, tuple[str, str]] = {
    "speed_of_sound": ("measured sound speed [m/s] for flutter Mach consistency checks", "float"),
    "density": ("air density [kg/m^3] (overrides altitude)", "float"),
    "altitude": ("ISA altitude [m]", "float"),
    "velocities": ("velocity sweep start, stop, count [m/s]", "list"),
    "velocity": ("analysis velocity [m/s]", "float"),
    "nlag": ("Roger RFA lag terms", "int"),
    "methods": ("flutter methods for mode 'all': pk, k, p, g", "list"),
    "weak_crossing_g": ("flutter identification: a branch whose |g - g_struct| stays below this over the whole valid "
                        "sweep has its g = 0 crossings labelled 'weak-crossing' for sensitivity review. They are "
                        "listed; an upward one is the critical point only when the sweep has no flutter / "
                        "divergence crossing (the label does not prove stability). "
                        "Default 0.005; 0 disables the label",
                        "float"),
}
RFA_FLUTTER_KEYS = {
    "rfa_lag_opt": ("p method: optimise the Roger RFA lag roots (Nelder-Mead on log beta, minimum relative fit error "
                    "|Q_rfa - Q| / |Q|; never worse than the default lags beta_l = 1.7 kmax (l / (nlag + 1))^2). "
                    "Default false (default lags)", "bool"),
}
HINGE_KEYS = {
    "hinge_dof": ("control surface(s) (controlN names, or all) whose rotation is an elastic DOF with its own hinge "
                  "stiffness: the control row/column join the GAF matrix (hinge moment) and the control inertia "
                  "couples to the wing modes.  Default none: the control boxes move rigidly with the wing modes",
                  "list"),
    "hinge_frequency": ("hinge_dof: uncoupled hinge frequency [Hz] sqrt(K_h / I_h) (one value, or one per control)",
                        "list"),
    "hinge_stiffness": ("hinge_dof: hinge (actuator) rotational stiffness K_h [N m/rad] (instead of "
                        "hinge_frequency)", "list"),
    "control_mass": ("hinge_dof: mass of the control surface [kg] (of the modelled half on a symmetric model), "
                     "spread uniformly over its boxes -> I_h and static moment S_h about the hinge", "list"),
    "hinge_inertia": ("hinge_dof: inertia about the hinge I_h [kg m^2] (replaces the one from control_mass; alone "
                      "it means a mass-balanced control, S_h = 0)", "list"),
    "hinge_static_moment": ("hinge_dof: static moment about the hinge S_h [kg m], positive c.g. aft of the hinge "
                            "(negative = over-balanced); replaces the one from control_mass", "list"),
    "hinge_damping": ("hinge_dof: viscous damping ratio of the hinge (default: damping)", "list"),
}
GUST_KEYS = {
    "gust_gradients": ("gust gradient sweep H start, stop, count [m]; 'H, H, 1' for a single gradient", "list"),
    "fg": ("CS-25 / 14 CFR 25.341(a)(6) flight profile alleviation factor F_g (both modes).  With zmo it is the "
           "sea-level value, raised linearly to 1.0 at zmo; without zmo it is applied as given at the altitude",
           "float"),
    "zmo": ("maximum operating altitude Z_mo [m] (14 CFR 25.1527): fg (or gust_weights) is then the sea-level F_g "
            "and F_g(h) = F_g,SL + (1 - F_g,SL) h / Z_mo (25.341(a)(6))", "float"),
    "gust_weights": ("MLW, MTOW, MZFW (any one unit): sea-level F_g = 0.5 (F_gz + F_gm) of 14 CFR 25.341(a)(6) with "
                     "F_gz = 1 - Z_mo / 250000 ft, F_gm = sqrt(R2 tan(pi R1 / 4)); needs zmo, replaces fg", "list"),
    "gust_refine": ("discrete: bisection rounds around the gradient H of the largest peak of the key output (2 more "
                    "1-cos runs per round, inside the gust_gradients range; 0 = the sweep only)", "int"),
    "gust_velocity": ("fixed 1-cos design gust velocity U_ds [m/s TAS] for every gradient, replacing the CS-25 "
                      "U_ref F_g (H/107)^(1/6) law (e.g. ZAERO DGUST WGV x V)", "float"),
    "turbulence_length": ("von Karman scale length [m]", "float"),
    "turbulence_intensity": ("continuous turbulence design intensity U_sigma [m/s TAS] for the design loads "
                             "A-bar U_sigma and the time realisation (default: CS-25.341(b) U_sigma_ref at the "
                             "altitude)", "float"),
    "turbulence_duration": ("length of the random von Karman time realisation used for the animation and the "
                            "time-resolved spanloads [s] (default 10)", "float"),
    "turbulence_seed": ("random seed of the turbulence realisation", "int"),
    "nlag_gust": ("Roger lag terms of the gust column Q_g(k): auto (default: nlag if the gust fit error is <= 0.05, "
                  "else 8, 12, 16, 20, 24 until it is; a tail far behind the gust reference needs more) or an "
                  "integer.  Gust lag states do not change the aeroelastic eigenvalues", "str"),
}
TRIM_KEYS = {
    "nz": ("load factor for trim", "float"),
    "trim_free": ("trim static: the variables solved for (default: control). One control alone is the classic "
                  "longitudinal trim (vertical force = n_z W, pitching moment = 0: incidence + that control). In "
                  "general any of alpha, beta, roll_rate, pitch_rate, yaw_rate, the controls and the rigid-body "
                  "modes; one equation per rigid-body mode (plunge Fz, pitch My, roll Mx, yaw Mz, lateral Fy). "
                  "With surge in rigid_body_axes the force along the flight path is an equation too: thrust (an "
                  "applied_forceN) - drag = n_x W. "
                  "A load factor or angular acceleration may be an unknown too (nz, ny, nx, pitch_accel, "
                  "roll_accel, yaw_accel: Nastran URDD3, URDD2, URDD5, URDD4, URDD6 left free); "
                  "More free variables than equations: the minimum weighted deflection (trim_weights) inside "
                  "control_limits. Controls only: alpha is solved with them", "list"),
    "trim_fixed": ("trim static: prescribed trim variables: name, value, ... (alpha, beta [deg]; roll_rate, "
                   "pitch_rate, yaw_rate [deg/s]: p right wing down, q nose up, r nose right; controls [deg]); "
                   "every variable not free or fixed is 0", "list"),
    "ny": ("trim static: lateral load factor, aerodynamic side force = n_y W to the right (needs rigid_body_axes "
           "lateral; default 0)", "float"),
    "nx": ("trim static: load factor along the flight path, thrust - drag = n_x W, forward positive (needs "
           "rigid_body_axes surge; default 0)", "float"),
    "trim_drag": ("trim static with rigid_body_axes surge: the drag of the trimmed pressures added to the drag= values of "
                  "the aero_derivativeN rows. none (default) | pressure (no leading-edge suction) | induced (from the "
                  "wake, subsonic)", "str"),
    "roll_accel": ("trim static: steady roll acceleration [deg/s^2], right wing down (needs rigid_body_axes roll; "
                   "default 0)", "float"),
    "pitch_accel": ("trim static: steady pitch acceleration [deg/s^2], nose up (needs rigid_body_axes pitch; "
                    "default 0)", "float"),
    "yaw_accel": ("trim static: steady yaw acceleration [deg/s^2], nose right (needs rigid_body_axes yaw; "
                  "default 0)", "float"),
    "control_limits": ("trim static: limits of free trim variables: name, min, max, ... [deg, deg/s]; the "
                       "over-determined trim keeps them inside, an active limit is reported", "list"),
    "trim_weights": ("trim static with more free variables than equations: weights of the minimum-deflection "
                     "objective sum w x^2 (x in deg): name, weight, ... (default 1 for controls, 0 for alpha, "
                     "beta and the rates)", "list"),
    "trim_load_weights": ("trim static with more free variables than equations: loads and element stresses added to "
                          "the objective as (load / scale)^2: label, scale, ... (e.g. root.Mx, 1e4). A label is a "
                          "station load (root.Mx), a hinge moment (elevator.hinge) or an element result "
                          "(element110.sa1, in Pa; the names of element_stress.txt)", "list"),
    "trim_objective": ("trim static with more free variables than equations: what the trim minimises. deflection: the "
                       "sum of weighted squared control angles (trim_weights). pressure_drag: the drag coefficient of "
                       "the box pressures without leading-edge suction (ZAERO CDL). induced_drag: the induced drag "
                       "coefficient from the wake, subsonic only. trim_weights and trim_load_weights add their terms "
                       "(default deflection)", "str"),
    "control": ("control surface (controlN name) used for trim / maneuver / control effectiveness", "str"),
    "deflections": ("trim static: the other controls held at fixed angles while trimming: name, deg, ... "
                    "(e.g. flap, 10); controls not listed stay at 0", "list"),
    "nz_limit": ("checked maneuver: limit load factor", "float"),
    "amplitude_deg": ("control deflection [deg], positive trailing edge down on a restrained wing. trim control: "
                      "static response (default 5); maneuver abrupt: step size (default 1; on a free aircraft "
                      "positive = nose-up command = trailing edge up)", "float"),
    "effectiveness_output": ("trim control: output whose flexible / rigid ratio is the effectiveness: roll "
                             "(default on a full model) | lift (default on a half model) | pitch", "str"),
    "command_table": ("maneuver command: control command time history t1, deg1, t2, deg2, ... (piecewise "
                      "linear, 0 before t1, held after the last point; nose-up = negative = trailing edge up). "
                      "Several controls at once, or other shapes: commandN rows, with or without this table",
                      "list"),
    "actuator": ("maneuver command, transient commandN: actuator a0, a1, a2 of a0 / (s^3 + a2 s^2 + a1 s + a0) "
                 "(ZAERO ACTU A0, A1, A2); it acts on every command.  maneuver: default none = command applied "
                 "directly; transient: needed with commandN", "list"),
    "t_end": ("simulation end time [s]", "float"),
    "dt": ("time step [s]", "float"),
    "lift_mass": ("trim loads: mass [kg] carried by the modelled lifting surfaces (half the aircraft on a symmetric "
                  "half model); the incidence is solved for the lift n_z g lift_mass.  Required unless alpha is "
                  "set: the load case is for a clamped model, whose own structural mass is not the mass of the "
                  "aircraft, so it is never taken from the model (a free-free model is not run by trim loads; use "
                  "trim static)", "float"),
    "alpha": ("trim loads: fixed incidence [deg] of the load case instead of a lift target (lift_mass)", "float"),
    "flexible": ("trim loads: include the static elastic deformation (default true; false = rigid wing loads)",
                 "bool"),
    "cload_file": ("trim loads: name of the load card file of the aerodynamic nodal loads, written to the output "
                   "folder in the structure's axes and solver units: a CalculiX *CLOAD card (default cload.inp), "
                   "or Nastran FORCE/MOMENT cards, load set 1, for structure nastran (default force.bdf)", "str"),
    "x_ref": ("trim derivatives: moment reference x [m] of C_m, C_l, C_n and the axis the rates turn about "
              "(default: rigid_body_ref / c.g. of the free model, else 1/4 of the mean chord of the reference "
              "wing)", "float"),
    "aero_deck": ("trim (every mode), gust, maneuver, transient, flutter, ase (general plant) + structure nastran: Nastran SOL 144 / 145 / 146 deck "
                  "whose aero cards define the aero model (flaap.io.nastran_aero): CAERO1 / PAERO1 / AEFACT panels, SPLINE1 "
                  "(surface) / SPLINE2 (beam) / SPLINE4 (surface spline on an AELIST, METH IPS / TPS / FPS / RIS) / SPLINE5 "
                  "(beam on an AELIST, modelled as the SPLINE2 beam spline: an approximation) / SPLINE6 (finite surface, "
                  "modelled as a finite plate that follows the grid displacements and rotations) / SPLINE7 (finite beam, modelled as the SPLINE2 beam spline) "
                  "+ SET1 / SPLINE3 "
                  "(constraint equations of single boxes, or of the points of a CAERO3), CAERO2 / PAERO2 bodies (-> bodyN bodies of the aero "
                  "method: source panels below Mach 1, line doublets from Mach 1 up; their SPLINE grids -> body_gridsN), "
                  "CAERO4 / PAERO4 strips with aero_method strip, CAERO5 / PAERO5 with piston (thickness integrals, "
                  "mean incidence and NTHRY of the cards), CAERO3 / PAERO3 with machbox / zona7 / sonic; their "
                  "control surfaces too (CAOC of PAERO4 / PAERO5, turned by SPLINE3 COMP 6; NCTRL 1 / 2 of PAERO3, "
                  "moved by the points of LISTC1 / LISTC2), "
                  "AESURF / AELIST controls, AELINK (by TRIM id / ALWAYS; u_D + C u_I = 0; several independents or ANGLEA, SIDES and rates with aero_deck_trim), GUST X0 (gust_x0 deck), "
                  "ZAERO input deck (AEROZ / CAERO7 / BODY7 cards; flaap.io.zaero_deck): ACOORD, CAERO7 / PAFOIL7 "
                  "camber (its thickness with thickness_section deck / tsd_sections deck), BODY7 / SEGMESH, PANLST1 / 2 / 3, SPLINE1 / 2 / 3 / 0, ATTACH, AESURFZ, AESLINK, TRIM / "
                  "TRIMVAR; structure_file is then the .f06 or bulk deck of the FE model; "
                  "AERO / AEROS reference values (S, c, b, moment reference "
                  "RCSID -> rigid_body_ref, REFC / 2 -> bref unless given, SYMXZ -> symmetry; with SYMXZ not 0 the config may choose symmetry symmetric or antisymmetric), DMI W2GJ jig "
                  "incidence; a rotated AERO / AEROS ACSID puts the case in that aero frame (the structure is "
                  "moved with it); the TRIM / AESTAT cards are logged as the equivalent FLAAP keys.  The structure "
                  "is the deck itself or the .f06 of its eigenvalue run (+ bulk_file for the GRIDs); the SET1 grids "
                  "are looked up in it by id.  Replaces surfaceN / auto planforms and the spline keys.  Aero cards "
                  "FLAAP does not model stop the run (unsupported_cards ignore to run without them); output / "
                  "monitor cards are listed as skipped; the FLUTTER card is read on request (aero_deck_flutter), "
                  "so are the ZAERO ASE control system (aero_deck_ase, route ase) and GLOADS / CGUST (aero_deck_gloads, "
                  "route gust), "
                  "without that key Mach, density and the velocities are the config's; MONPNT1 + AECOMP / AECOMPL are computed as monitor outputs by the "
                  "gust, maneuver and trim routes (key monitor_points)", "path"),
    "aero_deck_trim": ("trim + aero_deck: id of a TRIM card of the deck.  mode derivatives takes only that card's "
                       "stability derivatives (ZAERO TRIMVAR DCY .. DCN) and AELINK set.  mode static runs its case: its prescribed "
                       "and free variables (ANGLEA, SIDES, ROLL / PITCH / YAW [p b / 2V with the velocity], the "
                       "controls, URDD2 .. URDD6 divided by PARAM AUNITS as in Nastran: 1/g = values in g, "
                       "length / s^2 when the deck has no AUNITS; aero cards alone without AUNITS: up to 9 = g, with a note) "
                       "become trim_free / trim_fixed / trim_links / nz / ny / "
                       "pitch_accel / roll_accel / yaw_accel (the log lists them).  Cannot be combined with "
                       "those keys.  velocity / density / mach stay the config's (a mismatch with the deck's "
                       "q or mach is reported).  A TRIM card of a ZAERO deck is read the same way (degrees, PRATE / QRATE / "
                       "RRATE, NX .. RDOT, THKCAM, TRIMLNK); a half model solves the variables of its own symmetry only and "
                       "names the others (trim_other_half adds the two halves)", "int"),
}
# keys of the general static trim (flaap.trim.StaticAeroelastic.trim)
_TRIM_GENERAL = ("trim_fixed", "ny", "roll_accel", "pitch_accel", "yaw_accel", "control_limits", "trim_weights",
                 "trim_load_weights", "trim_objective", "nx", "trim_drag")
RESPONSE_KEYS = {
    "span_stations": ("number of automatic spanwise load stations (shear Fz, bending Mx, torque My) on the main "
                      "wing, root to tip; 0 = off.  Written to spanload_<name>.txt", "int"),
    "animation": ("write figures/anim_*.gif of the deformed structure (needs plots and Pillow)", "bool"),
}
ANIM_KEYS = {"animation": RESPONSE_KEYS["animation"]}
_TSD_PITCH = {
    "tsd_pitch_k": ("forced pitch reduced frequency based on half the root chord", "float"),
    "tsd_pitch_deg": ("peak pitch amplitude [deg] for periodic TSD about a lifting mean", "float"),
    "tsd_pitch_axis_x": ("absolute pitch axis x in geometry units, parallel to y", "float"),
    "tsd_pitch_order": ("harmonics for periodic TSD, 1 to 10 (default 2); 0 = small-amplitude (time-linearised) response, the choice with tsd_reynolds", "int"),
    "tsd_pitch_reuse_lu": ("retain one sparse factor per harmonic to save time (default false)", "bool"),
}
TSD_KEYS = {
    **_TSD_PITCH,
    "alpha": ("mean incidence [deg] of the lifting TSD mean flow (same as tsd_alpha)", "float"),
    "alphas": ("steady TSD incidence sweep start, stop, count [deg]: CL and shock positions vs alpha", "list"),
}
UVLM_KEYS = {
    "alpha": ("incidence [deg] (impulsive start / mean angle of the motion)", "float"),
    "alphas": ("steady VLM incidence sweep start, stop, count [deg]", "list"),
    "velocity": ("free-stream speed [m/s]", "float"),
    "x_ref": ("pitch axis / moment reference x [m] (default 1/4 of the mean chord)", "float"),
    "pitch_amplitude_deg": ("harmonic pitch amplitude [deg]", "float"),
    "plunge_amplitude": ("harmonic plunge amplitude [m] (positive up)", "float"),
    "reduced_frequency": ("Frequency of the harmonic motion, k = omega bref / V", "float"),
    "phase_deg": ("pitch phase lead over plunge [deg]", "float"),
    "ncycles": ("harmonic: number of motion cycles", "float"),
    "gust_shape": ("sharp | 1-cos", "str"),
    "gust_velocity": ("gust vertical velocity w0 [m/s]", "float"),
    "gust_length": ("1-cos gust gradient H [m] (half wavelength)", "float"),
    "free_wake": ("force-free (relaxed) wake roll-up instead of a flat prescribed wake", "bool"),
    "wake_length": ("truncate the time-marching wake after this many reference chords", "float"),
    "chord_steps": ("time steps per trailing-edge panel passage (dt = dx_TE / (V chord_steps)); default 1", "int"),
    "t_end": ("simulation end time [s]", "float"),
    "dt": ("time step [s] (default dx_TE / V)", "float"),
}
NONLINEAR_KEYS = {
    "nonlinearity": ("hinge spring: freeplay | bilinear | preloaded", "str"),
    "freeplay_deg": ("freeplay half-gap delta0 [deg] (section 1.0, goland_flap 0.5)", "float"),
    "inner_stiffness_ratio": ("bilinear: stiffness inside the gap / K_h", "float"),
    "preload_deg": ("preloaded freeplay: gap centre offset [deg]", "float"),
    "tm_velocities": ("describing_function: speeds for the time-marching check (default 3 in the LCO band)", "list"),
    "lco_harmonics": ("describing_function: number of harmonics of the motion, 1 to 25.  1 = the describing function "
                      "(one harmonic); more = harmonic balance.  Default: 1 for one element with a symmetric law, 7 "
                      "for several elements, a law that is not symmetric (preloaded, offset, table) or a steady angle "
                      "of attack (alpha0)", "int"),
    "initial_deflection_deg": ("initial hinge rotation [deg] (default 3 delta0)", "float"),
    "t_end": ("simulation end time [s]", "float"),
    "dt": ("time step / output sampling [s]", "float"),
}
ASE_KEYS = {
    "actuator_frequency": ("actuator bandwidth [Hz] (2nd order)", "float"),
    "actuator_damping": ("actuator damping ratio", "float"),
    "sensors": ("section: pitch, pitch_rate, plunge, plunge_rate | goland_flap: root_bending, tip_accel", "list"),
    "feedback_gains": ("static output feedback, one gain per sensor (u_cmd = K y)", "list"),
    "gust_amplitude": ("GLA: 1-cos gust design velocity Uds [m/s]", "float"),
}
NL_PLANT_KEYS = {
    "structure": ("section | goland_flap", "str"),
    "nmodes": ("goland_flap: number of wing modes", "int"),
    "damping": ("goland_flap: modal damping ratio (the section uses Conner damping)", "float"),
    "density": ("air density [kg/m^3] (default: the plant's)", "float"),
    "velocities": ("speed sweep start, stop, count [m/s]", "list"),
    "velocity": ("analysis speed [m/s]", "float"),
}
SECTION_KEYS = {
    "section_b": ("section: semichord b [m] (default: Vasconcellos 2016 section)", "float"),
    "section_a": ("section: elastic axis a [semichords from mid-chord]", "float"),
    "section_c": ("section: hinge line c [semichords from mid-chord]", "float"),
    "section_mass": ("section: wing (pitching) mass [kg]", "float"),
    "section_total_mass": ("section: total plunging mass [kg] (default = section_mass)", "float"),
    "section_span": ("section: effective span [m]; masses are divided by it (default 1 = per unit span)", "float"),
    "section_x_alpha": ("section: (c.g. - e.a.) / b, positive aft", "float"),
    "section_x_beta": ("section: flap static moment about the hinge / (m b)", "float"),
    "section_r_alpha2": ("section: I_alpha / (m b^2)", "float"),
    "section_r_beta2": ("section: I_beta / (m b^2)", "float"),
    "section_f_h": ("section: uncoupled plunge frequency [Hz]", "float"),
    "section_f_alpha": ("section: uncoupled pitch frequency [Hz]", "float"),
    "section_f_beta": ("section: uncoupled flap frequency [Hz]", "float"),
    "section_zeta": ("section: viscous damping ratios plunge, pitch, flap (default: Conner 1997)", "list"),
}
INDEXED_PATTERNS = {
    "surface": (re.compile(r"^surface(\d+)$"),
                "name, rlex, rley, rlez, root_chord, tlex, tley, tlez, tip_chord, nchord, nspan"),
    "control": (re.compile(r"^control(\d+)$"), "name, surface_name, hinge, eta0, eta1 [, gain] [, antisym] "
                "(hinge: chord fraction in [0, 1), 0 = all-moving; eta0 < eta1: span fractions in [0, 1])"),
    "control_link": (re.compile(r"^control_link(\d+)$"),
                     "name, control, gain [, control, gain, ...] (one input moving existing controls, e.g. "
                     "imported Nastran ruddervators as pitch)"),
    "station": (re.compile(r"^station(\d+)$"), "name, px, py, pz, ax, ay, az [, surface name prefix, ...]"),
    "body": (re.compile(r"^body(\d+)$"),
             "name, x_nose, y, z, length, radius [, shape ellipsoid|ogive|cylinder [, attach grid id | nearest]] "
             "(aero_method auto, zona6, sonic or zona7; attach: the body moves rigidly with that structural grid - store, pylon, tip "
             "tank; without it the body follows the structural nodes inside it, or stays fixed with < 4; on a "
             "half model an off-centre body is mirrored)"),
    # jig shape of a lifting surface (flaap.geometry; slope = incidence + twist(eta) - dz_c/dx, nose-up positive)
    "incidence": (re.compile(r"^incidence(\d+)$"),
                  "surface, deg (rigid incidence about the surface span axis; + = LE up)"),
    "twist": (re.compile(r"^twist(\d+)$"),
              "surface, root deg, tip deg [, ...] (linear; or surface, eta:deg, eta:deg ... piecewise linear; "
              "streamwise sections; + = LE up so washout is tip < root)"),
    "airfoil": (re.compile(r"^airfoil(\d+)$"),
                "surface, root mean line [, tip mean line] (flat | nacaMPXX | nacaMP | file of x/c z/c; "
                "linear in eta)"),
    "twist_axis": (re.compile(r"^twist_axis(\d+)$"),
                   "surface, streamwise|normal [, axis chord fraction] (normal: theta_streamwise = theta_normal "
                   "cos(Lambda_axis) with Lambda_axis the sweep of the axis at that chord fraction; default 0.25)"),
    # section thickness of a lifting surface (aero_method zona7 / piston order 3; flaap.aero.section_thickness)
    "thickness_section": (re.compile(r"^thickness_section(\d+)$"),
                          "surface, section [, value ...] (section as thickness_section; append ', tip, "
                          "section' for a different tip section, linear in eta)"),
}
INDEXED_PATTERNS.update(GEOMETRY_INDEXED)               # chord/span_spacingN, attachN, body_sectionsN, ...


@dataclass(frozen=True)
class RouteSpec:
    name: str
    description: str
    modes: dict[str, str]
    key_groups: tuple[dict, ...]
    defaults: dict[str, Any] = field(default_factory=dict)
    required_by_mode: dict[str, tuple[str, ...]] = field(default_factory=dict)
    validators: tuple[Callable[[ParsedConfig, dict, DiagnosticReport], None], ...] = ()
    structures: tuple[str, ...] = ()        # accepted values of 'structure' (Studio builds its picker from it)
    # key -> modes that use it (keys not listed are used by every mode); a given key outside its modes is
    # reported (CFG-KEY-003) and Studio hides it for the other modes
    mode_keys: dict[str, tuple[str, ...]] = field(default_factory=dict)
    # mode -> the keys a user has to look at for that analysis (Studio shows them first, opened)
    essential: dict[str, tuple[str, ...]] = field(default_factory=dict)

    def keys_for_mode(self, mode: str) -> list[str]:
        return [k for k in self.known_keys if mode in self.mode_keys.get(k, (mode,))]

    @property
    def known_keys(self) -> dict[str, tuple[str, str]]:
        out: dict[str, tuple[str, str]] = {}
        for g in (COMMON_KEYS,) + self.key_groups:
            out.update(g)
        return out


STRUCTURES = ("goland", "goland_ctrl", "beam", "agard445", "demo_aircraft", "plate", "nastran", "ansys", "openradioss",
              "openradioss_eig", "calculix", "geometry", "stl", "gmsh", "legacy") + IMPORT_STRUCTURES
NL_PLANTS = ("section", "goland_flap")
BASE_DEFAULTS = {"plots": True, "verbose": True, "structure": "goland", "damping": 0.0,
                 "mach": 0.0, "symmetry": "none", "kmax": 2.0, "nk": 20, "spline": "auto",
                 "aero_method": "auto", "nlag": 4, "length_scale": 1.0, "mass_scale": 1.0,
                 "material": "aluminum", "thickness": 0.002, "plate_nchord": 8, "plate_nspan": 12,
                 "clamp": "y, 0.0", "fe_type": "shell"}
STRUCT_AERO = (STRUCTURE_KEYS, AERO_KEYS)
# rigid static VLM takes only the planform of a structure: no modes, damping or rigid-body set-up
PLANFORM_STRUCTURE_KEYS = {k: d for k, d in STRUCTURE_KEYS.items()
                           if k not in ("nmodes", "rigid_modes", "rigid_body_axes", "rigid_body_ref", "rigid_hz",
                                        "rigid_body_shapes", "damping", "allow_negative_damping",
                                        "experimental_frequencies", "measured_frequencies", "fe_factors", "nelem",
                                        "subcase", "mass_scale")}
FLIGHT = (FLIGHT_KEYS,)


# ----------------------------------------------------------------- validators
def _positive(keys):
    def v(pc: ParsedConfig, vals: dict, rep: DiagnosticReport):
        for k in keys:
            if k in vals and isinstance(vals[k], (int, float)) and not isinstance(vals[k], bool) and vals[k] <= 0:
                rep.add("CFG-VALUE-002", Severity.ERROR, f"{W.label(k)} must be positive (got {vals[k]}).",
                        field_name=k, location=pc.location(k), hint=f"{k} <positive number>")
    return v


_SINGLE_POINT_OK = ("gust_gradients",)          # "H, H, 1" = one gradient (e.g. a ZAERO DGUST case)


def _range3(keys):
    def v(pc, vals, rep):
        for k in keys:
            if k not in vals:
                continue
            x = vals[k]
            if not (isinstance(x, list) and len(x) == 3 and all(isinstance(t, (int, float)) for t in x)):
                rep.add("CFG-VALUE-003", Severity.ERROR, f"{W.label(k)} needs three numbers: from, to and the number of points.",
                        field_name=k, location=pc.location(k), hint=W.range_example(k))
            elif k in _SINGLE_POINT_OK and x[2] == 1 and x[1] == x[0] and x[0] > 0:
                continue
            elif x[1] <= x[0] or x[2] < 2:
                rep.add("CFG-VALUE-004", Severity.ERROR, f"{W.label(k)}: the end value must be larger than the start value and there must be at least "
                        "2 points.", field_name=k, location=pc.location(k), hint=W.range_example(k))
    return v


_BEAM_REQUIRED = ("beam_span", "beam_chord", "beam_ei", "beam_gj", "beam_mass", "beam_inertia", "beam_ea")
_BEAM_EXAMPLE = {"beam_span": "beam_span 6.096", "beam_chord": "beam_chord 1.8288", "beam_ei": "beam_ei 9.77e6",
                 "beam_gj": "beam_gj 0.987e6", "beam_mass": "beam_mass 35.71", "beam_inertia": "beam_inertia 8.64",
                 "beam_ea": "beam_ea 0.33"}


def _beam_rules(pc, vals, rep):
    """structure beam: the section properties have no defaults (CFG-BEAM-001 names each missing one) and the pitch
    inertia about the elastic axis must exceed the part that the c.g. offset alone gives (CFG-BEAM-002)."""
    if vals.get("structure") != "beam":
        return
    for k in _BEAM_REQUIRED:
        if k not in vals:
            rep.add("CFG-BEAM-001", Severity.ERROR,
                    f"The beam model needs the {W.label(k).lower()}: it has no default.",
                    field_name=k, location=pc.location("structure"), hint=_BEAM_EXAMPLE[k])
    nums = {k: _fnum(vals.get(k)) for k in ("beam_chord", "beam_mass", "beam_inertia", "beam_ea", "beam_cg")}
    if None in (nums["beam_chord"], nums["beam_mass"], nums["beam_inertia"], nums["beam_ea"]):
        return
    cg = nums["beam_cg"] if nums["beam_cg"] is not None else nums["beam_ea"]
    part = nums["beam_mass"] * ((cg - nums["beam_ea"]) * nums["beam_chord"]) ** 2
    if nums["beam_inertia"] <= part:
        rep.add("CFG-BEAM-002", Severity.ERROR,
                f"{W.label('beam_inertia')} {nums['beam_inertia']:g} kg m is not larger than {part:g} kg m, the "
                f"part that the {W.label('beam_mass').lower()} of {nums['beam_mass']:g} kg/m gives at the distance "
                f"{abs(cg - nums['beam_ea']) * nums['beam_chord']:g} m between the centre of gravity and the "
                "elastic axis already gives; the inertia about the centre of gravity would be zero or negative.",
                field_name="beam_inertia", location=pc.location("beam_inertia"),
                hint=f"beam_inertia {2 * part + 1e-3:.4g}   # about the elastic axis, larger than {part:.4g}")


_DECK_EXT = (".bdf", ".dat", ".nas", ".blk", ".bulk")


#: route flutter: number of the FLUTTER card of the deck whose flight points are run
_DECK_FLUTTER = "aero_deck_flutter"
DECK_FLUTTER_KEYS = {_DECK_FLUTTER: (
    "number of a FLUTTER card of the aero_deck (or of the structure deck), or auto (the one of the case control, or the "
    "only one): Mach number, density or altitude, speeds, reduced frequencies (six or more), modal damping, number of "
    "modes and omitted modes come from the deck and need not be given.  ZAERO: FLUTTER with FIXMDEN / FIXMACH / FIXMATM "
    "/ FIXHATM, MKAEROZ, ATMOS, TABDMP1, SET1 (units of the cards).  Nastran: FLUTTER (K, KE, PK, PKNL, PKS, PKNLS) with "
    "FLFACT, AERO RHOREF, MKAERO1, SDAMP, PARAM LMODES (units of the deck, key units).  The points of the deck are kept and "
    "the gaps between them divided (about 100 steps); speeds that are not evenly spaced become sweep pairs.  A value given in the config replaces that of the deck; the solution method is the config's mode",
    "str")}


#: route ase / gust: the ZAERO ASE and GLOADS cards of the aero_deck (flaap.io.deck_ase)
_DECK_ASE, _DECK_GLOADS = "aero_deck_ase", "aero_deck_gloads"
DECK_ASE_KEYS = {_DECK_ASE: (
    "ZAERO aero_deck: number of an ASE card, or auto (the one of the case control, or the only one).  Its FLUTTER card "
    "gives Mach number, density, speeds, reduced frequencies, damping and modes; its ASECONT control system becomes "
    "actuatorN (ACTU), sensorN (ASESNSR), elementN (SISOTF, CJUNCT, CONCT, ASEGAIN) and scheduleN (ASEGAIN with a "
    "TABLED1 over density).  A value given in the config replaces that of the deck; any actuatorN, sensorN, elementN "
    "or scheduleN of the config replaces the whole control system of the deck.  The method is the config's mode",
    "str")}
DECK_GLOADS_KEYS = {_DECK_GLOADS: (
    "ZAERO aero_deck: number of a GLOADS card, or auto (the one of the case control, or the only one), for mode "
    "continuous: the flight point of its FLUTTER card (one speed), and its CGUST card (Dryden spectrum: scale length, "
    "RMS gust velocity).  A value given in the config replaces that of the deck", "str")}


def _row_order(k: str):
    """actuator1 < actuator2 < actuator10 < element1 ...: indexed keys by their name, then their number."""
    m = re.match(r"^(\D+)(\d+)$", k)
    return (m.group(1), int(m.group(2))) if m else (k, 0)


def _jsonable_keys(keys: dict) -> dict:
    """The keys a deck card gave, as the text a config line would have (Studio shows them as such)."""
    from .parser import format_value
    return {k: format_value(keys[k]) for k in sorted(keys, key=_row_order)}


def _deck_ase(pc, vals, rep, key):
    """``aero_deck_ase`` / ``aero_deck_gloads``: the keys of the deck's ASE or GLOADS card go into ``vals`` unless the
    config gives them."""
    from ..errors import InputError
    from ..io import deck_ase as DA
    loc = pc.location(key)
    p = _bulk_deck_file(pc, vals, "aero_deck")
    if p is None:
        rep.add("CFG-NASTRAN-004", Severity.ERROR, f"{key} reads the ZAERO aero_deck, and no aero_deck is given (or "
                "the file does not exist).", field_name=key, location=loc,
                hint="aero_deck wing.inp   # the ZAERO input file with the ASE / GLOADS cards")
        return
    try:
        r = (DA.read_deck_ase if key == _DECK_ASE else DA.read_deck_gloads)(str(p), vals[key])
    except InputError as e:
        rep.add("CFG-NASTRAN-004", Severity.ERROR, f"{p.name}: {e}", field_name=key, location=loc,
                hint=getattr(e, "hint", None))
        return
    except Exception as e:                              # noqa: BLE001 - a deck that cannot be read at all
        rep.add("CFG-NASTRAN-004", Severity.ERROR, f"{p.name}: the {key[10:].upper()} card could not be read ({e}).",
                field_name=key, location=loc)
        return
    new, over = DA.merge(r, pc.values)
    vals.update(new)
    vals["_" + key] = {"keys": sorted(new), "text": f"{r.card} {r.sid} of {p.name}: " + "; ".join(r.taken) + "."
                       + (f" Replaced by the config: {', '.join(W.label(k) for k in over)}." if over else ""),
                       "card": f"{r.card} {r.sid}", "file": p.name, "deck_keys": _jsonable_keys(r.keys),
                       "law_dropped": False}
    rep.add("CFG-NASTRAN-005", Severity.NOTICE, "From the deck. " + vals["_" + key]["text"], field_name=key,
            location=loc)
    deck_law = sorted((k for k in r.keys if DA.LAW.match(k)), key=_row_order)
    mine = sorted((k for k in pc.values if DA.LAW.match(k) or k == "feedback_gains"), key=_row_order)
    lost = [k for k in deck_law if k not in pc.values]
    if deck_law and mine:                           # one row of the config replaces the deck's whole control system
        vals["_" + key]["law_dropped"] = True
    if deck_law and mine and lost:                  # ... and rows of the deck are lost (not a copy of all of them)
        n = {w: sum(1 for k in deck_law if k.startswith(w)) for w in ("actuator", "sensor", "element", "schedule")}
        parts = ", ".join(f"{c} {w}{'s' if c != 1 else ''}" for w, c in n.items() if c)
        rep.add("CFG-NASTRAN-008", Severity.WARNING,
                f"{', '.join(W.label(k) for k in mine)} of the config replace{'s' if len(mine) == 1 else ''} the whole "
                f"control system of {r.card} {r.sid} ({parts}), its actuators included: none of the deck's rows is "
                f"used, and {', '.join(W.label(k) for k in lost)} of the deck {'is' if len(lost) == 1 else 'are'} not "
                "in the config.", field_name=mine[0], location=pc.location(mine[0]),
                hint=f"remove the {' / '.join(mine)} line{'s' if len(mine) > 1 else ''} to use the deck's control "
                "system, or give every actuator, sensor and element of the loop in the config")
    for n in r.notes:
        rep.add("CFG-NASTRAN-006", Severity.NOTICE, n[0].upper() + n[1:] + ".", field_name=key, location=loc)


def _deck_flutter(pc, vals, rep):
    """``aero_deck_flutter``: the keys of the deck's FLUTTER card go into ``vals`` unless the config gives them."""
    from ..errors import InputError
    from ..io import deck_flutter as DF
    loc = pc.location(_DECK_FLUTTER)
    p = _bulk_deck_file(pc, vals, "aero_deck") or _bulk_deck_file(pc, vals)
    if p is None:
        rep.add("CFG-NASTRAN-004", Severity.ERROR, "aero_deck_flutter reads the flight points from the aero deck, and no "
                "deck is given (or the file does not exist).", field_name=_DECK_FLUTTER, location=loc,
                hint="aero_deck wing.bdf   # the Nastran or ZAERO deck with the FLUTTER card"
                if str(vals.get("structure")).lower() == "nastran" else f"remove the {_DECK_FLUTTER} line   # it reads the deck of structure nastran")
        return
    num = {k: float(vals[k]) if _is_float(vals.get(k)) else d for k, d in
           (("length_scale", 1.0), ("mass_scale", 1.0), ("mach", None))}
    try:
        r = DF.read_deck_flutter(str(p), vals[_DECK_FLUTTER], **num)
    except InputError as e:
        rep.add("CFG-NASTRAN-004", Severity.ERROR, f"{p.name}: {e}", field_name=_DECK_FLUTTER, location=loc,
                hint=getattr(e, "hint", None))
        return
    except Exception as e:                              # noqa: BLE001 - a deck that cannot be read at all
        rep.add("CFG-NASTRAN-004", Severity.ERROR, f"{p.name}: the FLUTTER card could not be read ({e}).",
                field_name=_DECK_FLUTTER, location=loc)
        return
    new, over = DF.merge(r, pc.values)
    vals.update(new)
    vals["_deck_flutter"] = {"keys": sorted(new), "text": f"FLUTTER {r.sid} of {p.name}: " + "; ".join(r.taken) + "."
                             + (f" Replaced by the config: {', '.join(W.label(k) for k in over)}." if over else "")}
    rep.add("CFG-NASTRAN-005", Severity.NOTICE, "Flight points from the deck. " + vals["_deck_flutter"]["text"],
            field_name=_DECK_FLUTTER, location=loc)
    for k in DF.unused(new, pc.values):
        rep.add("CFG-KEY-003", Severity.WARNING, f"{W.label(k)} is not used: every flight point of the deck has its own "
                "density.", field_name=k, location=pc.location(k), hint=f"remove the {k} line")
    for n in r.notes:
        if n is DF.THICKNESS and vals.get("thickness_section"):
            continue
        rep.add("CFG-NASTRAN-006", Severity.WARNING if "CONMLST" in n or "TABDMP1" in n else Severity.NOTICE,
                n[0].upper() + n[1:] + ".", field_name=_DECK_FLUTTER, location=loc)


def _bulk_deck_file(pc, vals, key: str | None = None) -> Path | None:
    """The Nastran bulk / run deck of the case: ``key`` (e.g. aero_deck), else structure_file when it is a deck,
    else bulk_file next to an .f06; None when there is none or it does not exist."""
    names = [key] if key else ["structure_file"] + (
        ["bulk_file"] if str(vals.get("structure_file", "")).lower().endswith(".f06") else [])
    for k in names:
        f = vals.get(k)
        # ZAERO input files are usually named .inp; only aero_deck reads them
        if not f or not isinstance(f, (str, Path)) or not str(f).lower().endswith(
                _DECK_EXT + ((".inp",) if k == "aero_deck" else ())):
            continue
        p = Path(str(f))
        p = p if p.is_absolute() else pc.base_dir / p
        if p.is_file():
            return p
    return None


def _deck_info(pc, vals, key: str | None = None) -> dict:
    """:func:`flaap.io.nastran_aero.deck_aero_cards` of the case's deck (empty dict when none / unreadable)."""
    p = _bulk_deck_file(pc, vals, key)
    if p is None:
        return {}
    try:
        from ..io.nastran_aero import deck_aero_cards
        return dict(deck_aero_cards(str(p)), file=str(p))
    except Exception:                                   # noqa: BLE001 - only words a notice; the reader reports
        return {}


_NO_FOIL = "that needs a ZAERO deck with PAFOIL7 cards, and there is none."


def _deck_has_sections(pc, vals) -> bool:
    """True when ``aero_deck`` is a ZAERO deck with PAFOIL7 cards (the word ``deck`` of thickness_section /
    tsd_sections)."""
    info = _deck_info(pc, vals, "aero_deck")
    return bool(info.get("zaero") and (info.get("cards") or {}).get("PAFOIL7"))


def _deck_panels_note(pc, vals) -> tuple[str, str | None]:
    """CFG-DEFAULT-004 for a Nastran deck with aero cards of its own: the sentence that says how to use them
    (aero_deck) or why they are not read, and the hint line."""
    info = _deck_info(pc, vals)
    cards = info.get("cards") or {}
    if not any(c.startswith("CAERO") for c in cards):
        return "", None
    name = Path(info["file"]).name
    listed = ", ".join(f"{n} {c}" for c, n in sorted(cards.items()) if c.startswith(("CAERO", "SPLINE", "AESURF")))
    if info.get("panels"):
        given = vals.get("structure_file") if _bulk_deck_file(pc, vals, "structure_file") else vals.get("bulk_file")
        return (f" The deck {name} has aero panels of its own ({listed}): set {W.label('aero_deck')} to {name} to "
                "use them (with its splines, controls and AERO / AEROS card) instead.", f"aero_deck {given}")
    unread_cards = info.get("unread") or []
    unread = ", ".join(unread_cards)
    if not unread:
        return "", None
    if info.get("method"):              # CAERO4 / CAERO5 / CAERO3: read with the aero_method that can use them
        kind = {"CAERO4": "strip ", "CAERO5": "piston-theory ", "CAERO3": "supersonic "}.get(unread, "")
        return (f" The deck {name} has {unread} {kind}panels ({listed}): set {W.label('aero_deck')} to {name} with "
                f"aero_method {info['method']} to use them, or give the lifting surface as surface1.", None)
    return (f" The deck {name} has {unread} panels ({listed}), which {W.label('aero_deck')} does not read "
            "(it reads CAERO1 / CAERO2, or one kind of CAERO4 with aero_method strip, CAERO5 with piston, CAERO3 "
            "with machbox / zona7): give the lifting surface as surface1.",
            None)


def _structure_rules(pc, vals, rep):
    s = vals.get("structure")
    _beam_rules(pc, vals, rep)
    needs_file = {"nastran", "ansys", "openradioss", "openradioss_eig", "calculix", "geometry", "stl",
                  "gmsh", "legacy"}
    if s in needs_file and "structure_file" not in vals:
        rep.add("CFG-REQ-002", Severity.ERROR, f"The {s} structure model needs the {W.label('structure_file')}.",
                field_name="structure_file", location=pc.location("structure"),
                hint="structure_file path/to/file   # relative to the config")
    from .builder import _FILE_READERS
    if "structure_file" in vals and isinstance(vals["structure_file"], (str, Path)) and s in _FILE_READERS:
        p = Path(vals["structure_file"])
        if not p.is_absolute():
            p = pc.base_dir / p
        if not p.exists():
            rep.add("CFG-PATH-001", Severity.ERROR, f"{W.label('structure_file')} not found: {p}.",
                    field_name="structure_file", location=pc.location("structure_file"))
        elif s in ("nastran", "ansys", "openradioss", "geometry", "stl", "legacy"):
            from . import structure_probe as _SP
            try:
                bad = _SP.probe(s, p, vals)
            except OSError as e:                              # unreadable (permissions, locked): the reader will fail too
                bad = (_SP.sentence(s, p, f"cannot be opened ({e.strerror or e})"), _SP.HINTS[_SP.reader_key(s, p)])
            if bad:
                rep.add("CFG-STRUCT-005", Severity.ERROR, bad[0], field_name="structure_file",
                        location=pc.location("structure_file"), hint=bad[1])
    custom_surfaces = any(k.startswith("surface") and k[7:].isdigit() for k in vals)
    # aero_deck: the CAERO1 panels of the Nastran deck are the aero model (no planform from the nodes, bref = REFC / 2)
    deck_aero = bool(vals.get("aero_deck")) and s == "nastran"
    if s in ("nastran", "ansys", "openradioss", "openradioss_eig", "calculix", "geometry", "stl", "gmsh",
             "plate") \
            and not custom_surfaces and not deck_aero \
            and vals.get("model") not in ("modal",):
        if s == "plate":
            rep.add("CFG-DEFAULT-002", Severity.NOTICE,
                    "No surface1 given: the aero surface follows the plate planform.", field_name="surface1")
        else:
            own, own_hint = _deck_panels_note(pc, vals) if s == "nastran" else ("", None)
            rep.add("CFG-DEFAULT-004", Severity.NOTICE,
                    f"No surface1 given: the aero planform is generated from the structural nodes of the {s} "
                    "model (leading / trailing edge envelope, y >= 0 half for a symmetric run). Check it in the "
                    "geometry plot, or give surface1 ... explicitly." + own,
                    field_name="surface1", hint=own_hint or "surface1 wing, 0, 0, 0, 1.0, 0.2, 5.0, 0, 0.6, 8, 12")
    if s in ("nastran", "ansys", "openradioss", "openradioss_eig", "calculix", "geometry", "stl", "gmsh") \
            and "bref" not in vals \
            and vals.get("model") not in ("modal",):
        refc = _deck_info(pc, vals, "aero_deck").get("refc") if deck_aero else None
        rep.add("CFG-DEFAULT-005", Severity.NOTICE,
                f"No bref: the reference semi-chord is REFC / 2 of the deck's "
                f"{'AEROZ' if _deck_info(pc, vals, 'aero_deck').get('zaero') else 'AERO / AEROS'} card (REFC {refc:g} in the "
                "deck's length unit)." if refc else
                "No bref: the reference semi-chord is MAC / 2 of the deck's CAERO panels (its AERO / AEROS card gives "
                "no REFC)." if deck_aero else
                "No bref: the reference semi-chord is MAC / 2 of the aero surfaces.",
                field_name="bref", hint="bref 0.5   # semi-chord in metres")
    if s == "openradioss_eig":
        _radioss_eig_rules(pc, vals, rep)
    if s == "calculix":
        _calculix_rules(pc, vals, rep)
    if s == "nastran" or "unsupported_cards" in vals:
        _nastran_deck_rules(pc, vals, rep)
    if s in IMPORT_STRUCTURES:
        import_rules(pc, vals, rep)
    mass_matrix_rules(pc, vals, rep)
    modal_matrices_rules(pc, vals, rep)
    mode_stress_rules(pc, vals, rep)
    _units_rules(pc, vals, rep)
    if s == "gmsh":
        _gmsh_rules(pc, vals, rep)
    if s in ("plate", "geometry", "stl", "gmsh") and vals.get("material") == "custom":
        for k in ("young", "poisson", "material_density"):
            if k not in vals:
                rep.add("CFG-REQ-005", Severity.ERROR, f'Material "custom" needs {k}.', field_name=k)
    if s in ("geometry", "stl") and vals.get("fe_type") == "shell" and "thickness" not in vals:
        rep.add("CFG-DEFAULT-003", Severity.WARNING, "Shell FE of an STL without 'thickness': 2 mm is used.",
                field_name="thickness", promote_in_strict=True)


def _nastran_deck_rules(pc, vals, rep):
    """structure nastran with a bulk / run deck: unsupported_cards value, and a preflight scan of the card names
    (CFG-NASTRAN-001: cards that change stiffness / mass / constraints but are not modelled; CFG-NASTRAN-002:
    unsupported static load cards, missing INCLUDE files)."""
    mode = str(vals.get("unsupported_cards", "error"))
    if mode not in W.values("unsupported_cards"):
        rep.add("CFG-VALUE-001", Severity.ERROR, W.choice_message("unsupported_cards", mode),
                field_name="unsupported_cards", location=pc.location("unsupported_cards"),
                hint="unsupported_cards error")
        return
    key = "nastran_laminate_shear"
    if key in vals and str(vals[key]) not in W.values(key):
        rep.add("CFG-VALUE-001", Severity.ERROR, W.choice_message(key, vals[key]),
                field_name=key, location=pc.location(key))
    ct = str(vals.get("nastran_corner_thickness", "mean"))
    if ct not in W.values("nastran_corner_thickness"):
        rep.add("CFG-VALUE-001", Severity.ERROR, W.choice_message("nastran_corner_thickness", ct),
                field_name="nastran_corner_thickness", location=pc.location("nastran_corner_thickness"),
                hint="nastran_corner_thickness mean")
        return
    nd = str(vals.get("nastran_dampers", "include"))
    if nd not in W.values("nastran_dampers"):
        rep.add("CFG-VALUE-001", Severity.ERROR, W.choice_message("nastran_dampers", nd),
                field_name="nastran_dampers", location=pc.location("nastran_dampers"),
                hint="nastran_dampers include")
        return
    nr = str(vals.get("nastran_reduction", "none"))
    if nr not in W.values("nastran_reduction"):
        rep.add("CFG-VALUE-001", Severity.ERROR, W.choice_message("nastran_reduction", nr),
                field_name="nastran_reduction", location=pc.location("nastran_reduction"),
                hint="nastran_reduction none")
        return
    from .builder import nastran_fe_deck
    if not nastran_fe_deck(vals, pc.base_dir):
        if key in vals:
            rep.add("CFG-VALUE-001", Severity.ERROR,
                    "nastran_laminate_shear needs a bulk deck solved here; imported modes are fixed.",
                    field_name=key, location=pc.location(key))
        if vals.get("spc_set") is not None:
            rep.add("CFG-VALUE-001", Severity.ERROR,
                    f"{W.label('spc_set')} needs a bulk deck solved here; the constraints of imported modes are fixed.",
                    field_name="spc_set", location=pc.location("spc_set"))
        return
    p = Path(str(vals["structure_file"]))
    p = p if p.is_absolute() else pc.base_dir / p
    if not p.is_file():
        return                                              # CFG-PATH-001 already
    from ..io.nastran_fe import classify_cards, scan_card_names, unsupported_message
    try:
        names, _, missing = scan_card_names(str(p))
    except (OSError, ValueError) as e:
        from . import structure_probe as _SP
        rep.add("CFG-NASTRAN-001", Severity.ERROR, _SP.sentence("nastran", p, f"could not be scanned ({e})"),
                field_name="structure_file", location=pc.location("structure_file"))
        return
    if nr == "guyan" and not missing and not any(n.startswith(("ASET", "OMIT", "BSET", "CSET")) for n in names):
        rep.add("CFG-NASTRAN-003", Severity.ERROR,
                f"{p.name} has no ASET / OMIT card, so there is no analysis set to reduce the modes to.",
                field_name="nastran_reduction", location=pc.location("nastran_reduction"),
                hint="nastran_reduction none   # or add ASET1 cards to the deck")
    cls = classify_cards(names)
    if cls["unsupported"]:
        ign = mode == "ignore"
        rep.add("CFG-NASTRAN-001", Severity.WARNING if ign else Severity.ERROR,
                unsupported_message(p, cls["unsupported"], ignored=ign), field_name="unsupported_cards",
                location=pc.location("unsupported_cards") if ign else pc.location("structure_file"),
                hint=None if ign else "unsupported_cards ignore   # solves WITHOUT these cards",
                promote_in_strict=ign)
    if missing:
        rep.add("CFG-NASTRAN-002", Severity.ERROR, f"{p.name}: INCLUDE file(s) not found: {', '.join(missing)}",
                field_name="structure_file", location=pc.location("structure_file"))
    if cls["load"]:
        lst = ", ".join(f"{n} x{c}" for n, c in cls["load"].items())
        rep.add("CFG-NASTRAN-002", Severity.NOTICE,
                f"{p.name}: static load cards not modelled ({lst}); they matter only for the nodal-load / static "
                "uses of the deck (a load set that uses them stops with an error).", field_name="structure_file")


_MESH_SAVE_EXT = (".msh", ".bdf", ".inp", ".unv", ".vtk", ".stl")      # mesh formats gmsh writes


def _gmsh_rules(pc, vals, rep):
    """gmsh: module installed, file type, clamp_group / group_thickness names present in the file."""
    try:
        import gmsh  # noqa: F401
    except ImportError:
        rep.add("CFG-DEP-001", Severity.ERROR, "structure gmsh needs the gmsh Python module.",
                field_name="structure", location=pc.location("structure"), hint="pip install gmsh")
    if isinstance(vals.get("mesh_save"), str) and Path(vals["mesh_save"]).suffix.lower() not in _MESH_SAVE_EXT:
        rep.add("CFG-PATH-002", Severity.ERROR, f"{W.label('mesh_save')} {vals['mesh_save']}: the ending of the name "
                f"sets the format. Use one of {', '.join(_MESH_SAVE_EXT)}.",
                field_name="mesh_save", location=pc.location("mesh_save"), hint="mesh_save wing.msh")
    exts = (".geo", ".msh", ".step", ".stp", ".iges", ".igs", ".brep", ".brp")
    src = None
    if "structure_file" in vals:
        src = Path(str(vals["structure_file"]))
        src = src if src.is_absolute() else pc.base_dir / src
        if src.suffix.lower() not in exts:
            from . import structure_probe as _SP
            rep.add("CFG-VALUE-007", Severity.ERROR, _SP.sentence("gmsh", src),
                    field_name="structure_file", location=pc.location("structure_file"),
                    hint="structure_file wing.geo   # for an STL mesh use  structure stl")
    gt = vals.get("group_thickness")
    if gt is not None:
        gt = gt if isinstance(gt, list) else [gt]
        ok = len(gt) % 2 == 0 and all(isinstance(t, (int, float)) and not isinstance(t, bool)
                                      for t in gt[1::2])      # the sign is checked by value_rules (CFG-RANGE-012)
        if not ok:
            rep.add("CFG-VALUE-007", Severity.ERROR, "group_thickness needs pairs: name, thickness, ...",
                    field_name="group_thickness", location=pc.location("group_thickness"),
                    hint="group_thickness Skin, 0.002, Spar, 0.004")
    names = []
    for k in ("clamp_group", "group_thickness"):
        if k in vals:
            v = vals[k] if isinstance(vals[k], list) else [vals[k]]
            names += [(k, str(n)) for n in (v[0::2] if k == "group_thickness" else v)]
    if names and src is not None and src.is_file() and src.suffix.lower() in (".geo", ".msh"):
        with open(src, "rb") as fh:
            text = fh.read(4 << 20).decode("latin-1")
        if src.suffix.lower() == ".msh" and "$PhysicalNames" not in text:
            found = set()
        else:
            found = set(re.findall(r'"([^"\n]+)"', text))
        if src.suffix.lower() == ".geo" and re.search(r"(?m)^\s*Include\b", text):
            found = None                                       # names may come from included files
        for k, n in names:
            if found is not None and n not in found:
                rep.add("CFG-PATH-004", Severity.ERROR, f"{k}: physical group \"{n}\" is not defined in {src.name}.",
                        field_name=k, location=pc.location(k),
                        hint=f'add  Physical Curve("{n}") = {{...}};  (or Surface) to the .geo')
    if "clamp_group" not in vals and vals.get("clamp") not in (None, "none", False):
        rep.add("CFG-DEFAULT-001", Severity.NOTICE,
                "gmsh: no clamp_group - the nodes at the clamp plane (default y = 0) are clamped.",
                field_name="clamp_group", hint="clamp_group Root   # a physical group of the .geo")


# unit systems of structure files -> (length_scale to m, mass_scale to kg); consistent sets only
UNIT_SYSTEMS = {"si": (1.0, 1.0), "mm_tonne_s": (1e-3, 1e3), "mm_kg_s": (1e-3, 1.0), "cm_g_s": (1e-2, 1e-3),
                "in_lbf_s": (0.0254, 175.126835), "ft_slug_s": (0.3048, 14.5939029)}
UNIT_ALIASES = {"m": "si", "mks": "si", "m_kg_s": "si", "mm": "mm_tonne_s", "mm_t_s": "mm_tonne_s",
                "mm_mg_s": "mm_tonne_s", "in": "in_lbf_s", "ft": "ft_slug_s"}
_UNITS_ASKED = {"nastran": "Nastran: the results file and the bulk deck carry no unit system",
                "calculix": "CalculiX: the result file carries no unit system",
                "ansys": "ANSYS: unless the listing header gives the units, the file carries no unit system", **IMPORT_UNITS_ASKED}


def unit_system(name) -> str:
    """Canonical unit-system name (aliases such as 'mm' -> 'mm_tonne_s'); unknown names are returned as is."""
    u = str(name).strip().lower()
    return UNIT_ALIASES.get(u, u)


_NO_SCALE = {
    "legacy": ("the deck grid, panels, mode shapes and M_K.txt generalized masses are used in the deck's own "
               "(consistent) units.", "convert the deck instead"),
    "openradioss": ("the deck is converted to SI from its /BEGIN units.", "a deck without /BEGIN is read as SI"),
    "openradioss_eig": ("the modes are converted to SI from the starter deck /BEGIN units or radioss_units.",
                        "give radioss_units mass, length, time"),
}


def _units_rules(pc, vals, rep):
    """units: known name; file structures without any unit information get a warning (mm models read as m
    give a structure 1000 times too large and a meaningless flutter result)."""
    s = vals.get("structure")
    if s in _NO_SCALE:
        # legacy: grid, aero panels and M_K.txt generalized masses are used in deck units; OpenRadioss readers
        # already convert to SI from the /BEGIN units (or radioss_units).  A length / mass scale on top would
        # scale only part of the model (nodes or shapes) and make shapes, masses and GAFs inconsistent.
        scaled = [k for k in ("length_scale", "mass_scale") if k in pc.values and _is_float(pc.values[k])
                  and abs(float(pc.values[k]) - 1.0) > 1e-12]
        if "units" in pc.values and unit_system(pc.values["units"]) in UNIT_SYSTEMS \
                and UNIT_SYSTEMS[unit_system(pc.values["units"])] != (1.0, 1.0):
            scaled.append("units")
        for k in scaled:
            rep.add("CFG-UNITS-002", Severity.ERROR, f"{k} is not supported for structure {s}: {_NO_SCALE[s][0]}",
                    field_name=k, location=pc.location(k), hint=f"remove the {k} line; {_NO_SCALE[s][1]}")
    if "units" in pc.values:
        if unit_system(pc.values["units"]) not in UNIT_SYSTEMS:
            rep.add("CFG-VALUE-001", Severity.ERROR,
                    W.choice_message("units", pc.values["units"], tuple(UNIT_SYSTEMS)),
                    field_name="units", location=pc.location("units"),
                    hint="units mm_tonne_s   # length mm, mass tonne, time s (N, MPa)")
        return
    if s in _UNITS_ASKED and "length_scale" not in pc.values and "mass_scale" not in pc.values:
        rep.add("CFG-UNITS-001", Severity.NOTICE if s == "ansys" else Severity.WARNING,
                f"{_UNITS_ASKED[s]}, so the numbers are read as SI (m, kg, s): give the unit system of the file.  The run "
                "log prints the structure bounding box - an aircraft of 20000 'm' is a model in mm.",
                field_name="units", location=pc.location("structure_file"),
                hint="units si | mm_tonne_s | mm_kg_s | cm_g_s | in_lbf_s | ft_slug_s")


def _calculix_rules(pc, vals, rep):
    """calculix: the .frd is ASCII with result blocks; frequency_file exists; ccx has no unit system."""
    def path(k):
        p = Path(str(vals[k]))
        return p if p.is_absolute() else pc.base_dir / p

    for k in ("frequency_file", "bulk_file"):
        if k in vals and not path(k).exists():
            rep.add("CFG-PATH-001", Severity.ERROR, f"{k} does not exist: {path(k)}",
                    field_name=k, location=pc.location(k))
    if "bulk_file" in vals and path("bulk_file").is_file() and path("bulk_file").suffix.lower() != ".inp":
        rep.add("CFG-PATH-002", Severity.WARNING, f"bulk_file {path('bulk_file').name}: expected a ccx input deck (.inp)",
                field_name="bulk_file", location=pc.location("bulk_file"))
    if "structure_file" in vals and path("structure_file").is_file():
        src = path("structure_file")
        with open(src, "rb") as fh:
            head = fh.read(1 << 20)
        loc = pc.location("structure_file")
        if b"\x00" in head[:4096] or re.search(rb"(?m)^ {4}2C.{18}[ \d]{12}.{37}[23]\s*$", head):
            from . import structure_probe as _SP
            rep.add("CFG-PATH-003", Severity.ERROR, _SP.sentence("calculix", src, "is a binary .frd"),
                    field_name="structure_file", location=loc,
                    hint="write the .frd in ASCII or convert it with cgx")
        elif len(head) < (1 << 20) and not re.search(rb"(?m)^ +100C", head):
            from . import structure_probe as _SP
            rep.add("CFG-PATH-002", Severity.ERROR, _SP.sentence("calculix", src, "has no result blocks"),
                    field_name="structure_file", location=loc,
                    hint="add  *NODE FILE  /  U  to the *FREQUENCY step")


def _radioss_eig_rules(pc, vals, rep):
    """openradioss_eig: optional files exist, mode VTK files found, unit system known."""
    def path(k):
        p = Path(str(vals[k]))
        return p if p.is_absolute() else pc.base_dir / p

    for k in ("mode_files", "bulk_file", "frequency_file"):
        if k in vals and not path(k).exists():
            rep.add("CFG-PATH-001", Severity.ERROR, f"{W.label(k)} does not exist: {path(k)}",
                    field_name=k, location=pc.location(k))
    k = "mode_files" if "mode_files" in vals else "structure_file"
    src = path(k) if k in vals else None
    if src is not None and src.exists():
        if src.is_dir():
            found = any(src.glob("*.vtk")) or any(src.glob("*.VTK"))
        elif src.suffix.lower() == ".vtk":
            found = True
        else:                                   # structure_file is the listing: VTK files beside it
            found = k == "structure_file" and any(src.parent.glob("*.vtk"))
        if not found:
            from . import structure_probe as _SP
            rep.add("CFG-PATH-002", Severity.ERROR,
                    _SP.sentence("openradioss_eig", src, "has no mode VTK files beside it" if not src.is_dir()
                                 else "holds no mode VTK files"),
                    field_name=k, location=pc.location(k),
                    hint="Convert the animation files with the anim_to_vtk program of OpenRadioss, one VTK file per mode, and "
                         "choose the folder that holds them. (config line: mode_files path/to/vtk_folder)")
    if "radioss_units" in vals:
        u = vals["radioss_units"]
        loc = pc.location("radioss_units")
        if not (isinstance(u, list) and len(u) == 3):
            rep.add("CFG-VALUE-005", Severity.ERROR, "radioss_units needs three values: mass, length, time.",
                    field_name="radioss_units", location=loc, hint="radioss_units kg, mm, ms")
        else:
            from ..io.openradioss import UNIT_LENGTH, UNIT_MASS, UNIT_TIME, _unit
            for tab, x, what in zip((UNIT_MASS, UNIT_LENGTH, UNIT_TIME), u, ("mass", "length", "time")):
                try:
                    _unit(tab, str(x), what)
                except ValueError as e:
                    rep.add("CFG-VALUE-001", Severity.ERROR, f"radioss_units: {e}.", field_name="radioss_units",
                            location=loc)
            if re.search(r"\bMg\b", pc.raw_values.get("radioss_units", "")):
                rep.add("CFG-VALUE-001", Severity.WARNING,
                        "radioss_units 'Mg' is read as milligram (config values are lower-cased).",
                        field_name="radioss_units", location=loc, hint="use 't' or 'tonne' for megagram",
                        promote_in_strict=True)
        if "bulk_file" in vals:
            rep.add("CFG-CONFLICT-001", Severity.WARNING,
                    "radioss_units overrides the /BEGIN units of the starter deck (bulk_file).",
                    field_name="radioss_units", location=loc, hint="omit radioss_units to use the deck units",
                    promote_in_strict=True)
    elif "bulk_file" not in vals:
        rep.add("CFG-DEFAULT-001", Severity.NOTICE,
                "openradioss_eig without bulk_file or radioss_units: mode files taken as SI (kg, m, s) "
                "with unit generalized mass (Inorm = 0).", field_name="radioss_units",
                hint="bulk_file path/to/run_0000.rad  or  radioss_units kg, mm, ms")


def _transform_rules(pc, vals, rep):
    if not any(k in vals for k in ("struct_mirror", "struct_rotate", "struct_translate")):
        return
    from ..structures.transform import transform_from_values
    try:
        T = transform_from_values(vals)
    except ValueError as e:
        key = next((k for k in ("struct_rotate", "struct_translate", "struct_mirror") if k in vals),
                   "struct_rotate")
        rep.add("CFG-VALUE-007", Severity.ERROR, str(e), field_name=key, location=pc.location(key))
        return
    if vals.get("structure", "goland") == "demo_aircraft":
        rep.add("CFG-STRUCT-002", Severity.ERROR,
                "struct_mirror / struct_rotate / struct_translate do not apply to demo_aircraft.",
                field_name="structure", location=pc.location("structure"))
    custom = any(k.startswith("surface") and k[7:].isdigit() for k in vals)
    if not custom and vals.get("structure", "goland") in ("goland", "goland_ctrl", "beam", "agard445", "plate"):
        import numpy as np
        if not np.allclose(T.matrix[:, 0], [1.0, 0.0, 0.0]):
            rep.add("CFG-STRUCT-003", Severity.ERROR,
                    f"'{T.describe()}' turns the chord direction: the preset aero surface cannot follow.",
                    field_name="struct_rotate", location=pc.location("struct_rotate"),
                    hint="give the aero surface explicitly (surface1 ...)")
    if custom:
        rep.add("CFG-STRUCT-004", Severity.NOTICE,
                "The structure is re-oriented; the surfaceN keys are taken as written (aero frame: x downstream, "
                "y right, z up).", field_name="struct_rotate")


_CANTILEVER_STRUCTURES = ("goland", "goland_ctrl", "beam", "agard445")


def half_cantilever_wing(vals: dict) -> str | None:
    """Name of the structure when it is a known cantilever wing clamped at y = 0 whose aerodynamic surfaces all lie
    at y >= 0 with the root at y = 0 (built-in goland / goland_ctrl / agard445, or a plate clamped at its root edge
    y = 0), else None.  Such a model is the right half of an aircraft: the aerodynamics needs the mirror image.
    ``vals`` carries the structure the route really uses (the route's default is already in it); a route without a
    structure (aero) gives None, not goland."""
    if vals.get("structure") is None:
        return None                              # the route builds no structure (aero: planform only): no clamped wing
    st = str(vals["structure"]).lower()
    rows = [v for k, v in vals.items() if INDEXED_PATTERNS["surface"][0].match(k)]
    ys = []
    for r in rows:
        if not (isinstance(r, list) and len(r) == 11):
            return None
        try:
            ys += [float(r[2]), float(r[6])]
        except (TypeError, ValueError):
            return None
    if st in _CANTILEVER_STRUCTURES:
        pass
    elif st == "plate":
        c = vals.get("clamp", "y, 0.0")
        if vals.get("plate_supports") not in (None, "none"):      # edge supports: a cantilever only if root clamped
            from ..structures.plate import parse_edge_supports
            try:
                es = parse_edge_supports(vals["plate_supports"])
            except ValueError:
                return None
            if es != {"root": "clamped", "tip": "free", "le": "free", "te": "free"}:
                return None
            c = "y, 0.0"
        if isinstance(c, str):
            c = [t for t in c.replace(",", " ").split() if t]
        try:
            if not (isinstance(c, (list, tuple)) and len(c) == 2 and str(c[0]).lower() == "y"
                    and abs(float(c[1])) < 1e-9):
                return None
            if not rows:
                rle, tle = vals.get("plate_root_le", [0.0, 0.0, 0.0]), vals.get("plate_tip_le", [0.2, 1.0, 0.0])
                ys = [float(rle[1]), float(tle[1])]
        except (TypeError, ValueError, IndexError):
            return None
    else:
        return None
    if ys and (min(ys) < -1e-9 or min(ys) > 1e-9):
        return None
    return st


def _tsd_camber_conflict(pc, vals, rep):
    """CFG-TSD-006: tsd_camber and the mean line of the surface (airfoilN) both give a camber; the run refuses it."""
    from .builder import tsd_camber, tsd_section_field
    from ..aero.tsd_lifting import CAMBER_CONFLICT
    from .. import geometry as _g
    cam_key = "tsd_camber"
    try:
        fld = tsd_section_field({k: pc.values[k] for k in ("tsd_sections", "tsd_thickness", "tsd_camber")
                                 if k in pc.values}, pc.base_dir)
        if fld is not None:
            if not fld.has_camber:
                return
            cam_key = "tsd_sections" if "tsd_sections" in pc.values else "tsd_camber"
        elif tsd_camber(vals.get("tsd_camber")) is None:
            return
    except ValueError:
        return                                    # CFG-VALUE-001 / CFG-TSD-008 / -009 name the bad camber line
    for k, val in vals.items():
        m = re.fullmatch(r"airfoil(\d+)", str(k))
        if not m or not isinstance(val, list):
            continue
        for spec in (str(x) for x in val[1:3]):
            low = spec.lower()
            try:
                if low in ("flat", "none", "0") or (low.startswith("naca") and low[4:].isdigit()):
                    cam = _g.mean_line(low)
                else:
                    p = Path(spec)
                    cam = _g.mean_line(str(p if p.is_absolute() else Path(pc.base_dir) / p))
            except (ValueError, OSError):
                continue                          # the jig-shape check names a bad mean line
            if cam is not None:
                rep.add("CFG-TSD-006", Severity.ERROR, CAMBER_CONFLICT, field_name=cam_key,
                        location=pc.location(cam_key),
                        hint=(f"Set the camber line to flat (the mean line of {W.label(str(k))} then gives the camber), "
                              f"or clear {W.label(str(k))}. (config line: tsd_camber flat)") if cam_key == "tsd_camber" else
                             f"use sections without camber; or remove {k} and keep tsd_sections")
                return


def _half_cantilever_rule(pc, vals, rep, sym):
    """CFG-SYM-002: a clamped wing on y >= 0 analysed with symmetry none sees one wing alone in the flow."""
    if sym != "none":
        return
    spec = ROUTES.get(str(vals.get("model", "")))
    if spec is None or str(vals.get("model")) in ("modal", "whirl")             or "symmetry" not in spec.keys_for_mode(str(vals.get("mode", ""))):
        return                                   # no aerodynamics (modal), the mode does not read symmetry, or a
        # whirl-flutter model, where one wing with its rotor is the usual model and the rotor mount, not the
        # symmetry key, says how the other side is represented
    st = half_cantilever_wing(vals)
    if st is None:
        return
    rep.add("CFG-SYM-002", Severity.WARNING,
            f"The structure ({st}) is a wing clamped at its root y = 0 and every aerodynamic surface lies at y >= 0, "
            f"but {W.label('symmetry')} is none: the aerodynamics treat this one wing alone in the flow, without "
            "the wing on the other side of the plane y = 0 that the real aircraft has, so the loading near the root "
            "and with it the flutter, divergence and gust results differ from the half model of a symmetric "
            "aircraft. Choose symmetric to mirror the wing about y = 0 (antisymmetric for roll and lateral "
            "motions), or keep none when the single wing is meant.",
            field_name="symmetry", location=pc.location("symmetry") if "symmetry" in pc.values else None,
            hint="symmetry symmetric   # mirror image about y = 0")


def _symmetry_rules(pc, vals, rep):
    """Half-model symmetry needs the planform at y >= 0."""
    sym = vals.get("symmetry", "none")
    if sym not in ("symmetric", "antisymmetric"):
        _half_cantilever_rule(pc, vals, rep, sym)
        return
    for k, val in vals.items():
        if INDEXED_PATTERNS["surface"][0].match(k) and isinstance(val, list) and len(val) == 11:
            try:
                ys = (float(val[2]), float(val[6]))
            except (TypeError, ValueError):
                continue
            if min(ys) < -1e-9:
                rep.add("CFG-SYM-001", Severity.WARNING,
                        f"symmetry {sym} images the surface about y = 0, but {k} reaches y = {min(ys):g}: "
                        "the image would overlap the model.",
                        field_name=k, location=pc.location(k),
                        hint="model the right half (y >= 0) or use symmetry none for a full model",
                        promote_in_strict=True)
            try:
                size = max(abs(float(val[4])), abs(float(val[8])), abs(float(val[7]) - float(val[3])), 1e-12)
            except (TypeError, ValueError):
                continue
            if max(abs(y) for y in ys) <= 1e-6 * size:          # a surface lying in the plane y = 0
                if sym == "symmetric":
                    rep.add("CFG-SYM-003", Severity.NOTICE,
                            f"{k} lies in the symmetry plane y = 0: it carries no aerodynamic load in this symmetric "
                            "half model. Its side loads are part of the antisymmetric motion (symmetry antisymmetric, "
                            "or a full model with symmetry none).",
                            field_name=k, location=pc.location(k))
                else:
                    rep.add("CFG-SYM-003", Severity.NOTICE,
                            f"{k} lies in the symmetry plane y = 0: it is its own mirror image, so in this "
                            "half model it carries half of its load and its dCp in cp.txt is half the physical "
                            "pressure jump (generalized forces stay those of the modelled half).",
                            field_name=k, location=pc.location(k))


def _is_float(x) -> bool:
    try:
        float(x)
        return True
    except (TypeError, ValueError):
        return False


def _indexed_rules(pc, vals, rep):
    surfaces = []
    for key, val in vals.items():
        for kind, (rx, fmt) in INDEXED_PATTERNS.items():
            if rx.match(key):
                n_req = len(fmt.split("[")[0].rstrip(", ").split(","))
                n_max = 10 ** 6 if "..." in fmt else len(fmt.split(","))
                if kind == "body_sections":
                    n_req = 1                                        # the name of a file with the table
                lst = val if isinstance(val, list) else [val]
                if kind == "surface":
                    surfaces.append(str(lst[0]))
                if not n_req <= len(lst) <= n_max:
                    want = (f"{n_req}" if n_req == n_max else f"at least {n_req}" if n_max >= 10 ** 6
                            else f"{n_req} to {n_max}")
                    rep.add("CFG-VALUE-005", Severity.ERROR, f"{key} needs {want} values: {fmt}.",
                            field_name=key, location=pc.location(key))
                elif kind == "control" and len(lst) > 5:
                    extra = [str(x) for x in lst[5:]]
                    bad = [x for i, x in enumerate(extra)
                           if not (x.lower() in ("antisym", "antisymmetric") and i == len(extra) - 1)
                           and not (i == 0 and _is_float(x))]
                    if bad:
                        rep.add("CFG-VALUE-005", Severity.ERROR,
                                f"{key}: optional fields are a numeric gain and/or 'antisym' (last), got {bad}.",
                                field_name=key, location=pc.location(key))
                elif kind == "control_link" and (len(lst) % 2 == 0 or not all(_is_float(x) for x in lst[2::2])):
                    rep.add("CFG-VALUE-005", Severity.ERROR,
                            f"{key} needs a name followed by control, gain pairs (gains numeric): {fmt}.",
                            field_name=key, location=pc.location(key))
    for key, val in vals.items():
        if INDEXED_PATTERNS["control"][0].match(key) and isinstance(val, list) and len(val) >= 5 and surfaces:
            if str(val[1]) not in surfaces:
                rep.add("CFG-VALUE-006", Severity.ERROR,
                        f"{key} refers to surface {val[1]!r}, defined surfaces: {', '.join(surfaces)}.",
                        field_name=key, location=pc.location(key))


# (model, mode) pairs that read the jig shape (incidenceN / twistN / airfoilN / twist_axisN); mode None = all
# modes. Everything else builds the same flat-plate boxes and solves about the planar wing (linear flutter,
# gust and ASE are perturbations about the flat mean surface, so the jig only shifts the static mean state).
JIG_USERS = {
    "aero": None,
    "uvlm": ("steady", "impulsive", "harmonic", "gust"),
    "trim": ("static", "derivatives", "loads", "survey"),
    "tsd": ("steady", "gaf", "flutter"),
}


def _jig_users_text() -> str:
    return "; ".join(f"{m}" + ("" if md is None else f" ({' / '.join(md)})") for m, md in JIG_USERS.items())


def _jig_rules(pc, vals, rep):
    """Jig-shape keys: surface names, eta range / format of twist tables, mean lines, plausible angles and the
    routes that ignore them."""
    rx = re.compile(r"^(incidence|twist|airfoil|twist_axis)(\d+)$")
    keys = [k for k in vals if rx.match(k)]
    from .. import geometry as _g
    if isinstance(vals.get("airfoil"), (list, tuple)):
        rep.add("CFG-JIG-004", Severity.ERROR, f"{W.label('airfoil')} takes one mean line for all surfaces, not "
                f"{len(vals['airfoil'])}. The root and the tip of one surface go into an airfoilN row.",
                field_name="airfoil", location=pc.location("airfoil"), hint="airfoil1 wing, naca2412, flat")
    if "airfoil" in pc.values and vals.get("model") == "aero" and isinstance(vals.get("airfoil"), str):
        spec = vals["airfoil"].strip()
        named = spec.lower() in ("", "flat", "none", "0") or (spec.lower().startswith("naca") and spec[4:].isdigit())
        p = Path(spec)
        try:
            _g.mean_line(spec.lower() if named else str(p if p.is_absolute() else Path(pc.base_dir) / p))
        except (ValueError, OSError) as e:
            rep.add("CFG-JIG-004", Severity.ERROR, f"{W.label('airfoil')}: {e}", field_name="airfoil",
                    location=pc.location("airfoil"), hint="airfoil naca2412   # or flat, or a file with the mean line")
    if not keys:
        return
    surfaces = [str((v if isinstance(v, list) else [v])[0]) for k, v in vals.items()
                if INDEXED_PATTERNS["surface"][0].match(k)]
    st = vals.get("structure", "goland")
    if st == "demo_aircraft" or (st == "legacy" and not surfaces):
        rep.add("CFG-JIG-001", Severity.ERROR, f"{keys[0]}: the jig shape needs surfaceN lifting surfaces; "
                f"structure {st} builds a fixed box mesh that cannot take twist / incidence / camber.",
                field_name=keys[0], location=pc.location(keys[0]))
        return
    seen = {}
    for k in keys:
        kind = rx.match(k).group(1)
        lst = vals[k] if isinstance(vals[k], list) else [vals[k]]
        name = str(lst[0])
        if surfaces and name not in surfaces:
            rep.add("CFG-JIG-002", Severity.ERROR, f"{k} refers to surface {name!r}; defined surfaces: "
                    f"{', '.join(surfaces)}.", field_name=k, location=pc.location(k))
        elif not surfaces:
            rep.add("CFG-JIG-002", Severity.NOTICE, f"{k} refers to surface {name!r} of the preset planform; the "
                    "name is checked when the mesh is built.", field_name=k, location=pc.location(k))
        if (kind, name) in seen:
            rep.add("CFG-JIG-003", Severity.ERROR, f"{k} repeats {kind} of surface {name!r} (also {seen[kind, name]}).",
                    field_name=k, location=pc.location(k))
        seen[kind, name] = k
        fields = [str(x) for x in lst[1:]]
        angles = []
        try:
            if kind == "incidence":
                angles = [float(fields[0])]
            elif kind == "twist":
                angles = [d for _, d in _g.parse_twist(fields)]
            elif kind == "twist_axis":
                if fields[0].lower() not in ("streamwise", "normal"):
                    raise ValueError(f"axis must be streamwise or normal, got {fields[0]!r}")
                if len(fields) > 1 and not 0.0 <= float(fields[1]) <= 1.0:
                    raise ValueError(f"axis chord fraction {fields[1]} outside 0..1")
            elif kind == "airfoil":
                for spec in fields[:2]:
                    low = spec.lower()
                    if low in ("flat", "none", "0") or (low.startswith("naca") and low[4:].isdigit()):
                        _g.mean_line(low)
                    else:
                        p = Path(spec)
                        _g.mean_line(str(p if p.is_absolute() else Path(pc.base_dir) / p))
        except (ValueError, IndexError, OSError) as e:
            rep.add("CFG-JIG-004", Severity.ERROR, f"{k}: {e}", field_name=k, location=pc.location(k),
                    hint=INDEXED_PATTERNS[kind][1])
            continue
        if any(abs(a) > 15.0 for a in angles):
            rep.add("CFG-JIG-005", Severity.WARNING, f"{k}: {max(angles, key=abs):g} deg is beyond 15 deg; the "
                    "boxes stay in the flat-plate plane and the slope is taken as a small angle (tan = angle).",
                    field_name=k, location=pc.location(k), promote_in_strict=True)
    model, mode = str(vals.get("model", "")), vals.get("mode")
    use = JIG_USERS.get(model, ())
    if use is not None and mode not in use:
        rep.add("CFG-JIG-006", Severity.NOTICE, f"model {model}" + (f" mode {mode}" if mode else "")
                + " does not read the jig shape (it solves about the flat planform); "
                f"{', '.join(keys)} are ignored here. The jig shape is used by: {_jig_users_text()}.",
                field_name=keys[0], location=pc.location(keys[0]))


def _flight_rules(pc, vals, rep):
    """Flight state: ISA altitude range, plausibility of an SI air density (with its ISA altitude), density vs
    altitude, velocity vs Mach.  FLAAP takes velocity (or the sweep), density and mach as given (a
    non-matched analysis); these checks only flag combinations that look like a unit or typing error."""
    from ..atmosphere import active_table, altitude_from_density, isa, mach_gap, standard

    def num(k):
        x = vals.get(k)
        return float(x) if isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x) else None

    alt, rho = num("altitude"), num("density")
    if vals.get("in_vacuo") is True and str(vals.get("model", "")).lower() == "whirl":
        rho = None                      # in vacuo the whirl route reads no density (only its default would show here)
    atm = None
    if alt is not None:
        try:
            atm = isa(alt)
        except ValueError:
            t = active_table()
            rep.add("CFG-RANGE-012", Severity.ERROR,
                    f"altitude {alt:g} m is outside the " + (
                        "ISA model range (-5 km .. 86 km geopotential)." if t is None
                        else f"atmosphere table ({t.limits[0]:g} to {t.limits[1]:g} m)."),
                    field_name="altitude", location=pc.location("altitude"),
                    hint="altitude is in metres (a value in feet is 3.28 times too large); "
                         "or give density instead")
    if rho is not None and rho > 0:
        loc = pc.location("density")
        rho_sl = standard(0.0).density
        if not 1e-4 <= rho <= 30.0:
            rep.add("CFG-FLIGHT-001", Severity.WARNING,
                    f"density {rho:g} kg/m^3 is not a gas density of a flight or wind-tunnel test: the atmosphere "
                    "spans about 1.9 kg/m^3 (ISA -5 km) to 7e-6 kg/m^3 (86 km; below 1e-4 kg/m^3, about 65 km, no "
                    "aircraft flies), heavy-gas and pressurised / cryogenic tunnels reach about 15 kg/m^3. "
                    "FLAAP reads density in SI kg/m^3.",
                    field_name="density", location=loc, promote_in_strict=True,
                    hint="sea level is density 1.225; 1.225e-9 is the same in t/mm^3 (mm-tonne-s) and "
                         "0.002377 in slug/ft^3 - convert to kg/m^3, or give altitude instead")
        elif rho > 1.2 * rho_sl:
            # heavy gas (R-12 / R-134a at up to about 1 atm: ~4-5 kg/m^3), pressurised or cryogenic tunnels
            rep.add("CFG-FLIGHT-002", Severity.NOTICE,
                    f"density {rho:g} kg/m^3 is {rho / rho_sl:.2f} times the sea-level ISA air density: a heavy-gas "
                    "(R-12, R-134a) or pressurised / cryogenic wind-tunnel test. For air in flight check the unit "
                    "(kg/m^3).", field_name="density", location=loc)
        else:
            try:
                h = altitude_from_density(rho)
            except ValueError:
                h = None
            # below 0.01 kg/m^3 (ISA ~34 km) no flutter test or flight is likely, while 0.002377 is sea level in
            # slug/ft^3; wind-tunnel densities (AGARD 445.6 in air / R-12: 0.055 .. 0.43 kg/m^3) stay notices
            odd = rho < 0.01
            where = (f"the ISA density at {h / 1000:.1f} km" if h is not None
                     else f"{rho / rho_sl:.2f} times the sea-level ISA density")
            msg = f"density {rho:g} kg/m^3 is {where}."
            if odd:
                msg += " That is above about 34 km, where no aircraft flutter case lies: check the unit (kg/m^3)."
            rep.add("CFG-FLIGHT-002", Severity.WARNING if odd else Severity.NOTICE, msg, field_name="density",
                    location=loc, promote_in_strict=odd,
                    hint="0.002377 is sea level in slug/ft^3 (= 1.225 kg/m^3); 1.225e-9 in t/mm^3" if odd else None)
    air = "ISA" if active_table() is None else "table"
    if "density" in vals and "altitude" in vals:
        if atm is not None and rho is not None and rho > 0:
            d = rho / atm.density - 1.0
            if abs(d) > 0.05:
                rep.add("CFG-CONFLICT-001", Severity.WARNING,
                        f"Both density and altitude given and they disagree: density {rho:g} kg/m^3 is used for "
                        f"the dynamic pressure, but the {air} density at altitude {alt:g} m is {atm.density:.4g} "
                        f"kg/m^3 ({d:+.0%}).", field_name="altitude", location=pc.location("altitude"),
                        promote_in_strict=True, hint="remove one of the two lines (or correct the unit)")
            else:
                rep.add("CFG-CONFLICT-001", Severity.NOTICE,
                        f"Both density and altitude given; density {rho:g} kg/m^3 is used ({air} at {alt:g} m: "
                        f"{atm.density:.4g} kg/m^3, consistent).", field_name="altitude",
                        location=pc.location("altitude"))
        elif atm is not None or rho is not None:
            rep.add("CFG-CONFLICT-001", Severity.WARNING, "Both density and altitude given; density is used.",
                    field_name="altitude", location=pc.location("altitude"), promote_in_strict=True)
    if str(vals.get("structure", "")).lower() in NL_PLANTS:      # the built-in plants do not read mach (CFG-NL-001)
        return
    # velocity vs Mach: the speed of sound of the given altitude (or of the ISA altitude of the density)
    a_snd = _fnum(vals.get("speed_of_sound")) or (atm.speed_of_sound if atm is not None else None)
    if a_snd is None and rho is not None and 1e-4 <= rho <= 1.9:
        try:
            a_snd = isa(altitude_from_density(rho)).speed_of_sound
        except ValueError:
            a_snd = None
    default_air = False
    if a_snd is None and alt is None and rho is None:
        # neither altitude nor density: the routes take the atmosphere at altitude 0 (builder.density), so the speed
        # is compared with the speed of sound of that same air
        try:
            atm = isa(0.0, float(_fnum(vals.get("isa_delta_temp")) or 0.0))
            a_snd, default_air = atm.speed_of_sound, True
        except ValueError:
            a_snd = None
    where_air = " at altitude 0, the atmosphere used when neither altitude nor density is given" if default_air else ""
    m = num("mach")
    if a_snd and m is not None and "mach" in pc.values:
        v = num("velocity")
        if v is not None and v > 0 and (not default_air or "velocity" in pc.values):
            mv = v / a_snd
            matched, gap = mach_gap(mv, m)
            if not matched:
                # a slower velocity than mach implies is what a heavy-gas tunnel gives (speed of sound of R-12 /
                # R-134a ~150-165 m/s): only a notice when the speed of sound comes from the density alone
                heavy_gas = atm is None and mv < m
                sev = Severity.WARNING if m > 0 and not heavy_gas else Severity.NOTICE
                rep.add("CFG-FLIGHT-003", sev,
                        f"velocity {v:g} m/s is M = {mv:.3g} (speed of sound {a_snd:.4g} m/s{where_air}), but "
                        f"mach is {m:g}. FLAAP uses both as given (a non-matched state): the aerodynamics at "
                        f"mach {m:g}, the dynamic pressure from velocity and density"
                        + (f"; the compressibility factor sqrt|1 - M^2| differs by {gap:.0%}." if gap is not None else ".")
                        + (" (In a heavy-gas tunnel this is expected: the gas has a lower speed of sound than "
                           "air.)" if heavy_gas else ""),
                        field_name="velocity", location=pc.location("velocity"),
                        promote_in_strict=sev is Severity.WARNING,
                        hint=f"for a matched state use mach {mv:.3g} or velocity {m * a_snd:.4g}")
        vs = vals.get("velocities")
        listed = str(vals.get("sweep") or "").lower() == "pairs"       # its own speeds, not the default ones
        if not listed and not default_air and isinstance(vs, list) and len(vs) == 3 \
                and all(_is_float(x) for x in vs[:2]):
            m_lo, m_hi = float(vs[0]) / a_snd, float(vs[1]) / a_snd
            if not m_lo - 0.1 <= m <= m_hi + 0.1:
                rep.add("CFG-FLIGHT-003", Severity.NOTICE,
                        f"The velocity sweep is M = {m_lo:.3g} .. {m_hi:.3g} at this altitude while the "
                        f"aerodynamics use mach {m:g}: a non-matched analysis (Mach and density fixed, speed "
                        "varied). The flutter point is matched only if V_f / a equals mach; otherwise re-run at "
                        "the flutter Mach.", field_name="velocities", location=pc.location("velocities"))
    elif a_snd and "mach" not in pc.values and not m and not vals.get("aero_deck_trim") and _reads_point_flight(vals):
        # no Mach number: the panels are at M = 0 (incompressible), whatever the speed
        v = num("velocity") if "velocity" in pc.values else None
        if v is not None and v > 0 and not mach_gap(v / a_snd, 0.0)[0]:
            mv, gap = v / a_snd, mach_gap(v / a_snd, 0.0)[1]
            rep.add("CFG-FLIGHT-004", Severity.WARNING,
                    f"Mach number not given: the aerodynamics are computed at M = 0 (incompressible), while "
                    f"velocity {v:g} m/s is M = {mv:.3g} (speed of sound {a_snd:.4g} m/s{where_air})"
                    + (f"; the compressibility factor sqrt|1 - M^2| differs by {gap:.0%}." if gap is not None else "."),
                    field_name="mach", location=pc.location("velocity"), promote_in_strict=True,
                    hint=f"mach {mv:.3g}   # the Mach number of this speed")


def _velocity_from_mach(pc, vals, rep):
    """A route that needs ``velocity`` without it, but with ``mach`` > 0: the true airspeed M a, with a the speed of
    sound of ``speed_of_sound``, or of the atmosphere at ``altitude`` (altitude 0 when neither altitude nor density
    is given, as the routes take it).  Not with a density alone: its altitude, and so its speed of sound, is not known
    (a wind tunnel); the velocity then stays required."""
    from ..atmosphere import isa
    m = _fnum(pc.values.get("mach"))
    if m is None or m <= 0:
        return
    a = _fnum(pc.values.get("speed_of_sound"))
    if a is not None and a > 0:
        where = f"speed_of_sound {a:g} m/s"
    elif "density" in pc.values and "altitude" not in pc.values:
        return
    else:
        alt = _fnum(pc.values.get("altitude"))
        try:
            a = isa(alt or 0.0, float(_fnum(pc.values.get("isa_delta_temp")) or 0.0)).speed_of_sound
        except ValueError:                              # outside the atmosphere: CFG-RANGE-012
            return
        where = (f"speed of sound {a:.5g} m/s at altitude {alt:g} m" if alt is not None
                 else f"speed of sound {a:.5g} m/s at altitude 0 (no altitude or density given)")
    vals["velocity"] = m * a
    rep.add("CFG-FLIGHT-005", Severity.NOTICE,
            f"{W.label('velocity')} not given: mach {m:g} x {where} = {m * a:.6g} m/s is used.",
            field_name="velocity", hint=f"velocity {m * a:.6g}   # to fix the speed yourself")


def _reads_point_flight(vals) -> bool:
    """Whether the route / mode of ``vals`` reads both ``mach`` and one flight ``velocity`` (not a speed sweep)."""
    spec = ROUTES.get(str(vals.get("model", "")).lower())
    mode = str(vals.get("mode", ""))
    return spec is not None and all(k in spec.known_keys and key_is_read(spec, mode, k, vals)
                                    for k in ("mach", "velocity"))


def _hinge_rules(pc, vals, rep):
    h = vals.get("hinge_dof")
    if h in (None, "none", "", []):
        return
    L = W.label

    def none(*keys):
        return all(vals.get(k) in (None, "none") for k in keys)

    if none("hinge_frequency", "hinge_stiffness"):
        rep.add("CFG-HINGE-001", Severity.ERROR, f"{L('hinge_dof')} needs the {L('hinge_frequency')} [Hz] or the "
                f"{L('hinge_stiffness')} [N m/rad]: they give the spring of the hinge.",
                field_name="hinge_frequency", location=pc.location("hinge_dof"),
                hint="hinge_frequency 10   # uncoupled hinge frequency [Hz]; or hinge_stiffness 100")
    if none("control_mass", "hinge_inertia"):
        rep.add("CFG-HINGE-002", Severity.ERROR, f"{L('hinge_dof')} needs the {L('control_mass')} [kg] or the "
                f"{L('hinge_inertia')} [kg m^2]: they give the inertia of the control about its hinge and its "
                "coupling to the wing modes.",
                field_name="control_mass", location=pc.location("hinge_dof"),
                hint="control_mass 3.7   # kg, the modelled half; or hinge_inertia 0.25 (a mass-balanced control)")
    elif none("control_mass", "hinge_static_moment"):
        rep.add("CFG-HINGE-003", Severity.NOTICE, f"{L('hinge_inertia')} without {L('control_mass')} or "
                f"{L('hinge_static_moment')}: the control is taken as mass-balanced (static moment 0), so there is "
                "no inertial coupling through the static moment - classic control-surface flutter is driven by a "
                "positive static moment.",
                field_name="hinge_static_moment", location=pc.location("hinge_inertia"),
                hint="hinge_static_moment 0.6   # kg m, centre of gravity aft of the hinge is positive")
    if vals.get("aero_method") in ("tsd", "uvlm") or vals.get("structure") in ("legacy", "demo_aircraft"):
        rep.add("CFG-HINGE-004", Severity.ERROR, f"{L('hinge_dof')} needs DLM / zona6 / supersonic boxes with "
                "control surfaces (not tsd / uvlm / legacy / demo_aircraft).", field_name="hinge_dof",
                location=pc.location("hinge_dof"))
    try:                                  # Cauchy-Schwarz: S^2 <= m I for any mass distribution about the hinge
        S, I, m = (float(vals[k][0] if isinstance(vals[k], list) else vals[k])
                   for k in ("hinge_static_moment", "hinge_inertia", "control_mass"))
    except (KeyError, TypeError, ValueError, IndexError):
        return
    if m > 0 and I > 0 and S * S > m * I * (1.0 + 1e-9):
        rep.add("CFG-HINGE-005", Severity.WARNING, f"{L('hinge_static_moment')} {S:g} kg m is larger than any mass "
                f"distribution allows for a {L('control_mass').lower()} of {m:g} kg and a {L('hinge_inertia').lower()} "
                f"of {I:g} kg m^2 (the static moment squared cannot exceed mass times inertia: {S * S:.4g} > "
                f"{m * I:.4g}); the mass matrix with the hinge DOF is then usually not positive definite.",
                field_name="hinge_static_moment", location=pc.location("hinge_static_moment"),
                hint=f"hinge_static_moment {0.9 * (m * I) ** 0.5:.3g}   # at most sqrt(mass x inertia)")


def _hinge_rules_general(pc, vals, rep):
    """The hinge rules for the model freeplay: only the general plant (builder structure) has a hinge DOF."""
    if str(vals.get("structure", "section")) not in NL_PLANTS:
        _hinge_rules(pc, vals, rep)


def _body_rules(pc, vals, rep, am, m, bodies):
    """bodyN: a subsonic body method at Mach 1 and above, half-model placement, attach field, axial panels per
    wavelength, panel aspect ratio, wing root against the body side, and the routes that do not carry bodies."""
    sym = vals.get("symmetry", "none")
    half = sym in ("symmetric", "antisymmetric")
    na = vals.get("body_n_axial", 16)
    nc = vals.get("body_n_circ", 12)
    na = int(na) if _is_float(na) else 16
    nc = int(nc) if _is_float(nc) else 12
    k0 = bodies[0]
    loc = pc.location(k0)
    if isinstance(m, (int, float)) and m >= 1.0 and am == "zona6":
        rep.add("CFG-BODY-002", Severity.ERROR,
                f"{k0}: the source-panel bodies (zona6) are subsonic and cannot run at mach {m}.",
                field_name="aero_method", location=pc.location("aero_method") or loc,
                hint="aero_method auto   # bodies with the sonic panels at Mach 1, the supersonic panels above")
    ml = vals.get("mach_list")
    ml = [x for x in (ml if isinstance(ml, list) else [ml]) if _is_float(x)]
    low = any(float(x) < 1.0 for x in ml) or not (isinstance(m, (int, float)) and m >= 1.0)   # a subsonic run
    model = vals.get("model")
    heating = vals.get("model") == "aero" and vals.get("mode") == "heating"      # each part is heated on its own
    if model in ("aero", "uvlm", "whirl") and am in ("auto", "zona6", "zona7", "sonic") and not heating:
        if model == "aero" and low:
            rep.add("CFG-BODY-003", Severity.NOTICE,
                    f"{k0}: the steady VLM (model aero) loads the lifting surfaces only; the bodies are solved "
                    "separately with zona6 at k = 0 and reported as the wing-body block (CL_alpha with bodies, "
                    "body lift and moment).", field_name=k0, location=loc)
        else:
            rep.add("CFG-BODY-003", Severity.WARNING, f"{k0}: model {model} / aero_method {am} does not use the "
                    "source-panel bodies.",
                    field_name=k0, location=loc, promote_in_strict=True,
                    hint="bodies enter flutter / gust / trim / maneuver / ase with aero_method auto")
    if (model == "freeplay" and str(vals.get("structure", "section")).lower() in ("section", "goland_flap")) or (
            model == "ase" and am in ("auto", "zona6", "zona7", "sonic")
            and str(vals.get("structure", "")).lower() in ("section", "goland_flap")):
        rep.add("CFG-BODY-003", Severity.WARNING, f"{k0}: the built-in {model} plant (structure "
                f"{vals.get('structure')}) has its own aerodynamics; the source-panel bodies are not used.",
                field_name=k0, location=loc, promote_in_strict=True,
                hint="bodies enter ase on the general path (builder structure: goland, plate, nastran, ...) and "
                     "flutter / gust / trim / maneuver with aero_method auto; freeplay has no bodies")
    kmax = None
    if _is_float(vals.get("kmax")):
        kmax = float(vals["kmax"])
    kl = vals.get("k_list")
    if isinstance(kl, list) and kl and all(_is_float(x) for x in kl):
        kmax = max(float(x) for x in kl)
    surfs = []
    for s in (s for s in vals if re.fullmatch(r"surface\d+", s)):
        p = vals[s] if isinstance(vals[s], list) else [vals[s]]
        if len(p) >= 9 and all(_is_float(x) for x in p[1:9]):
            surfs.append((s, [float(x) for x in p[1:9]]))
    for k in bodies:
        b = vals[k] if isinstance(vals[k], list) else [vals[k]]
        if len(b) < 6 or not all(_is_float(x) for x in b[1:6]):
            continue
        xn, yn, zn, L, R = (float(x) for x in b[1:6])
        if L <= 0 or R <= 0:
            continue
        loc = pc.location(k)
        if half and 1e-9 * L < abs(yn) < R:
            rep.add("CFG-BODY-004", Severity.ERROR, f"{k}: on a half model (symmetry {sym}) the body crosses the "
                    f"plane y = 0 (y = {yn:g}, radius {R:g}).", field_name=k, location=loc,
                    hint="put a fuselage on y = 0 (it is modelled as a half body) and keep stores / nacelles "
                         "clear of the plane (they are mirrored)")
        if len(b) > 7:
            t = str(b[7]).strip().lower()
            if t not in ("nearest", "auto") and not (_is_float(t) and float(t) == int(float(t))):
                rep.add("CFG-VALUE-005", Severity.ERROR, f"{k}: attach must be a structural grid id or nearest.",
                        field_name=k, location=loc)
        if len(b) > 8:
            rep.add("CFG-VALUE-005", Severity.ERROR, f"{k}: too many fields (name, x_nose, y, z, length, radius, "
                    "shape, attach).", field_name=k, location=loc)
        dx = 0.5 * math.pi * L / max(na, 1)                         # largest (mid-body) axial panel, cosine rows
        ncb = nc if not (half and abs(yn) <= 1e-9 * L) else 2 * max(3, nc // 2)
        ds = 2.0 * math.pi * R / max(ncb, 3)
        if kmax and kmax > 0 and _is_float(vals.get("bref")) and float(vals["bref"]) > 0:
            lam = 2.0 * math.pi * float(vals["bref"]) / kmax
            if dx > 0.08 * lam:                                     # 12.5 per wavelength, as the boxes (CFG-MESH-001)
                rep.add("CFG-BODY-005", Severity.NOTICE, f"{k}: axial body panels of up to {dx:.3g} m are longer "
                        f"than 0.08 x the shortest wavelength 2 pi bref / kmax = {lam:.3g} m (12.5 panels per "
                        "wavelength, the rule of the wing boxes); matters for a moving body (attach / structural "
                        "nodes), little for a fixed one (Goland + fuselage ex13: 153.129 m/s with 16 axial rows, "
                        "153.122 with 48)", field_name=k, location=loc,
                        hint=f"body_n_axial >= {int(math.ceil(0.5 * math.pi * L / (0.08 * lam)))}")
        if dx / ds > 6.0 or ds / dx > 6.0:
            rep.add("CFG-BODY-006", Severity.NOTICE, f"{k}: body panel aspect ratio about {max(dx / ds, ds / dx):.1f} "
                    f"(axial {dx:.3g} m, around {ds:.3g} m).", field_name=k, location=loc,
                    hint="balance body_n_axial and body_n_circ (aspect <= 6)")
        joined = False
        # from Mach 1 up the panels around the body carry the wing lift across: no carry-through boxes are needed
        for s, p in (surfs if low else []):
            xr, yr, zr, cr = p[0], p[1], p[2], p[3]
            if xn <= xr <= xn + L and xn <= xr + cr <= xn + L and abs(zr - zn) < R:
                ry = abs(yr - yn)
                if ry < 0.7 * R:                                    # the surface crosses the body
                    joined = True
                    raw = vals[s] if isinstance(vals[s], list) else [vals[s]]
                    lo, hi = min(yr, p[5]), max(yr, p[5])
                    if len(raw) > 10 and _is_float(raw[10]) and hi > lo:
                        n_in = float(raw[10]) * max(0.0, min(hi, yn + R) - max(lo, yn - R)) / (hi - lo)
                        if n_in < 8:
                            rep.add("CFG-BODY-008", Severity.WARNING if n_in < 3 else Severity.NOTICE,
                                    f"{s}: only about {n_in:.1f} spanwise strips lie inside {k} (radius {R:g}); "
                                    "these carry-through boxes carry the wing load across the body and are what "
                                    "the body interference converges with (rectangular wing, r/s 0.4, K_B(W) "
                                    "against slender-body theory: -16 % with 2 strips, -11 % with 4, -7.5 % with "
                                    "7, -5 % with 12, -3 % with 24).", field_name=s, location=pc.location(s),
                                    promote_in_strict=n_in < 3,
                                    hint=f"raise the nspan of {s} to >= "
                                         f"{int(math.ceil(8.0 * (hi - lo) / max(min(hi, yn + R) - max(lo, yn - R), 1e-9)))}"
                                         " (>= 8 strips inside the body)")
                if 0.7 * R <= ry <= 1.3 * R and str(vals.get("body_carry", "none")).lower() == "auto":
                    rep.add("CFG-BODY-007", Severity.NOTICE,
                            f"{s}: the wing root (y = {yr:g}) sits at the side of {k} (radius {R:g}); body_carry "
                            "auto adds its carry-through surface inside the body (root chord, in to the body axis).",
                            field_name=s, location=pc.location(s))
                elif 0.7 * R <= ry <= 1.3 * R:
                    rep.add("CFG-BODY-007", Severity.WARNING,
                            f"{s}: the wing root (y = {yr:g}) sits at the side of {k} (radius {R:g}): no "
                            "carry-through boxes inside the body. The body (source-only zona6 or slender-body) cannot carry the wing "
                            "lift across, so the root acts as a free tip: the wing loses its own root lift even when "
                            "the body is held fixed (ZAERO SPLINE0), and the lift the body carries between the wing "
                            "halves is missed (rectangular wing, r/s 0.2: body carry-over 0.10 instead of 0.34 of the "
                            "wing-alone lift; ZAERO CROP wing-body: flutter M 1.08 without, 0.96 with the "
                            "carry-through, ZAERO 0.92).",
                            field_name=s, location=pc.location(s), promote_in_strict=False,
                            hint="body_carry auto (adds the carry-through surface), or start the surface at the "
                                 "body axis; the boxes inside the body become carry-through boxes")
        if joined and ncb < 24:
            rep.add("CFG-BODY-008", Severity.WARNING if ncb < 8 else Severity.NOTICE,
                    f"{k}: {ncb} panels around the body section" + (" (the half body of the symmetry plane)"
                                                                       if ncb != nc else "") +
                    " with a wing joined to it: the wing-body interference converges slowly with the circumferential "
                    "count (rectangular wing, r/s 0.4, K_B(W) against slender-body theory: -9.8 % with 8 panels, "
                    "-7.5 % with 16, -6.0 % with 24, -5.1 % with 32, -3.7 % with 64).",
                    field_name=k, location=loc, promote_in_strict=ncb < 8,
                    hint="body_n_circ >= 32 for interference factors; flutter speeds change much less "
                         "(Goland + fuselage: see CFG-BODY-005)")


def _auto_reads_method(vals) -> bool:
    """True when the (model, mode) resolves aero_method (auto -> dlm / zona6 / zona7 in builder.build_case);
    model aero (steady VLM) and the routes with their own aerodynamics do not."""
    spec = ROUTES.get(str(vals.get("model")))
    if spec is None or "aero_method" not in spec.known_keys or str(vals.get("model")) == "modal":
        return False                       # modal only draws the aero mesh (no aerodynamic solve)
    used = spec.mode_keys.get("aero_method")
    return used is None or vals.get("mode", spec.defaults.get("mode")) in used


def _zona7_rules(pc, vals, rep, m):
    """aero_method zona7 (supersonic constant-pressure panels): Mach range, control point key, and the mesh
    requirements of :func:`flaap.aero.supersonic_panel.mesh_requirements` for surfaceN planforms (preset /
    structure planforms are checked when the case is built; the run log lists them)."""
    if 1.0 < m < 1.05:
        rep.add("CFG-ZONA7-002", Severity.WARNING, f"mach {m} is close to 1: linear supersonic theory loses "
                "accuracy (upstream waves shorten as M -> 1).", field_name="mach", location=pc.location("mach"),
                hint="use aero_method tsd below M = 1, or check the result against a finer mesh",
                promote_in_strict=True)
    if vals.get("structure") == "demo_aircraft" or (vals.get("structure") == "legacy" and not any(
            k.startswith("surface") and k[7:].isdigit() for k in vals)):
        rep.add("CFG-ZONA7-007", Severity.ERROR, "aero_method zona7 needs a box mesh built by FLAAP (surfaceN or a "
                "structure planform), not the fixed demo_aircraft / legacy aero mesh.", field_name="aero_method",
                location=pc.location("aero_method"))
    c = vals.get("zona7_control", "auto")
    if str(c).strip().lower() != "auto" and not (_is_float(c) and 0.0 < float(c) <= 1.0):
        rep.add("CFG-VALUE-001", Severity.ERROR, f"Control-point position {c!r} is not valid: use auto or a chord fraction in (0, 1].",
                field_name="zona7_control", location=pc.location("zona7_control"), hint="zona7_control 0.95")
        return
    if m <= 1.0 or not any(k.startswith("surface") and k[7:].isdigit() for k in vals):
        return
    try:
        from ..aero.supersonic_panel import mesh_requirements, panel_mesh
        from ..geometry import build_mesh
        from .builder import auto_bref, checked_surfaces, k_values
        surfs = checked_surfaces(vals)
        mesh = panel_mesh(build_mesh(surfs, vals.get("symmetry", "none")), mach=m,
                          control="auto" if str(c).strip().lower() == "auto" else float(c))
        bref = float(vals["bref"]) if "bref" in vals else auto_bref(surfs)[0]
        steady = vals.get("model") == "trim" or (vals.get("model") == "aero" and vals.get("mode") == "steady")
        notes = mesh_requirements(mesh, m, kmax=None if steady else float(max(k_values(vals))), bref=bref)
    except Exception:          # malformed surfaceN / k keys are reported by their own rules
        return
    sev = {"error": Severity.ERROR, "warning": Severity.WARNING, "notice": Severity.NOTICE}
    for level, code, msg in notes:
        if code in ("CFG-ZONA7-001", "CFG-ZONA7-002"):
            continue               # Mach range: reported above / by CFG-RANGE-003
        rep.add(code, sev[level], msg, field_name="aero_method", location=pc.location("aero_method"),
                promote_in_strict=level == "warning")


def _sonic_rules(pc, vals, rep):
    """aero_method sonic (panels at Mach 1 exactly): the mesh checks of
    :func:`flaap.aero.sonic_panel.sonic_requirements` for surfaceN planforms."""
    rows = any(k.startswith("surface") and k[7:].isdigit() for k in vals)
    if vals.get("structure") == "demo_aircraft" or (vals.get("structure") == "legacy" and not rows):
        rep.add("CFG-ZONA7-007", Severity.ERROR, "aero_method sonic needs a box mesh built by FLAAP (surfaceN or a "
                "structure planform), not the fixed demo_aircraft / legacy aero mesh.", field_name="aero_method",
                location=pc.location("aero_method"))
    if not rows:
        return
    try:
        from ..aero.sonic_panel import sonic_mesh, sonic_requirements
        from ..geometry import build_mesh
        from .builder import auto_bref, checked_surfaces, k_values
        surfs = checked_surfaces(vals)
        mesh = sonic_mesh(build_mesh(surfs, vals.get("symmetry", "none")))
        bref = float(vals["bref"]) if "bref" in vals else auto_bref(surfs)[0]
        kmax = None if vals.get("model") == "trim" else float(max(k_values(vals)))
        notes = sonic_requirements(mesh, kmax=kmax, bref=bref)
    except Exception:          # malformed surfaceN / k keys are reported by their own rules
        return
    for _level, code, msg in notes:
        rep.add(code, Severity.WARNING, msg, field_name="aero_method", location=pc.location("aero_method"),
                promote_in_strict=True)


def _machbox_rules(pc, vals, rep, m):
    """aero_method machbox (:mod:`flaap.aero.supersonic`): Mach range, box count, subsonic leading edges and
    coplanarity.  The planform checks need surfaceN keys; for a planform that comes from the structure only
    the coplanarity is checked, by the kernel at run time (ValueError)."""
    if m < 1.1:
        rep.add("CFG-MACHBOX-001", Severity.WARNING, f"mach {m} is below 1.1: the Mach box grid degenerates as "
                "M -> 1 (dx = beta dy) and the lift slope is not reliable there (it is not even monotonic in M).",
                field_name="mach", location=pc.location("mach"),
                hint="use aero_method zona7 near M = 1, or check the result against M = 1.1",
                promote_in_strict=True)
    nx = vals.get("machbox_nx", 60)
    if _is_float(nx) and float(nx) < 30:
        rep.add("CFG-MACHBOX-002", Severity.WARNING, f"machbox_nx {float(nx):g}: the Mach box error falls only as 1/nx "
                "(lift slope of a rectangular wing about +5 % at nx 10 and +1.5 to 3 % at nx 20).",
                field_name="machbox_nx", location=pc.location("machbox_nx"),
                hint="use machbox_nx 40 or more (default 60)", promote_in_strict=True)
    surf = [vals[k] for k in sorted(vals) if INDEXED_PATTERNS["surface"][0].match(k)]
    try:
        rows = [(str(s[0]), *(float(x) for x in s[1:9])) for s in surf]
    except (TypeError, ValueError, IndexError):
        return                     # malformed surfaceN: reported by its own rule
    if not rows:
        return
    beta = math.sqrt(m * m - 1.0)
    size = max(max(abs(r[6] - r[2]), abs(r[4]), abs(r[8])) for r in rows)
    zs = [(r[0], 0.5 * (r[3] + r[7])) for r in rows]
    for r in rows:
        if abs(r[7] - r[3]) > 1e-6 * size:
            rep.add("CFG-MACHBOX-005", Severity.ERROR, f"surface {r[0]} has dihedral: the Mach box method needs "
                    "surfaces in one plane z = const.", field_name="aero_method", location=pc.location("aero_method"),
                    hint="use aero_method zona7 (supersonic panel method) for non-planar configurations")
        span = abs(r[6] - r[2])
        if span > 0 and beta * (r[5] - r[1]) / span >= 1.0:
            rep.add("CFG-MACHBOX-004", Severity.WARNING, f"surface {r[0]}: subsonic leading edge (beta tan(sweep) "
                    f"= {beta * (r[5] - r[1]) / span:.2f} >= 1): the Mach box resolves the leading-edge suction "
                    "singularity poorly and converges slowly with machbox_nx.",
                    field_name="aero_method", location=pc.location("aero_method"),
                    hint="refine machbox_nx and compare, or use aero_method zona7", promote_in_strict=True)
    lo, hi = min(zs, key=lambda t: t[1]), max(zs, key=lambda t: t[1])
    if hi[1] - lo[1] > 1e-6 * size:
        rep.add("CFG-MACHBOX-005", Severity.ERROR, f"surfaces {lo[0]} (z = {lo[1]:g}) and {hi[0]} (z = {hi[1]:g}) "
                "lie in different planes: the Mach box method needs coplanar surfaces.",
                field_name="aero_method", location=pc.location("aero_method"),
                hint="use aero_method zona7 (supersonic panel method) for non-coplanar configurations")
    steady = vals.get("model") == "trim" or (vals.get("model") == "aero" and vals.get("mode") == "steady")
    if steady or not _is_float(nx) or float(nx) <= 0:
        return
    try:
        from .builder import auto_bref, k_values, surfaces_from_values
        kmax = float(max(k_values(vals)))
        bref = float(vals["bref"]) if "bref" in vals else auto_bref(surfaces_from_values(vals))[0]
    except Exception:              # malformed k / surface keys are reported by their own rules
        return
    x0 = min(min(r[1], r[5]) for r in rows)
    x1 = max(max(r[1] + r[4], r[5] + r[8]) for r in rows)
    dx = (x1 - x0) / float(nx)
    # the supersonic kernel exp(-i lam X) J0(kap X) oscillates up to the wavenumber
    # lam + kap = (omega / U) M / (M - 1)  (lam = (omega/U) M^2/beta^2, kap = (omega/U) M/beta^2)
    if kmax > 0 and bref > 0 and dx > 0:
        per_wave = 2 * math.pi * (m - 1.0) * bref / (m * kmax * dx)
        if per_wave < 10:
            rep.add("CFG-MACHBOX-003", Severity.WARNING, f"at the highest reduced frequency k = {kmax:g} the "
                    f"supersonic kernel wavelength 2 pi (M - 1) b / (M k) spans only {per_wave:.1f} boxes "
                    f"(machbox_nx {float(nx):g}).", field_name="machbox_nx", location=pc.location("machbox_nx"),
                    hint=f"use machbox_nx >= {int(math.ceil(float(nx) * 10 / per_wave))} or a lower kmax",
                    promote_in_strict=True)


def _tsd_sections_rules(pc, vals, rep):
    """CFG-TSD-007 tsd_sections together with tsd_thickness / tsd_camber; CFG-TSD-008 a section file or name that
    cannot be used; CFG-TSD-009 the span stations of tsd_sections; CFG-TSD-010 (notice) a section file whose chord
    line is inclined (the incidence is removed from the section, enter it as twist / incidence)."""
    from ..aero import sections as sec
    base = pc.base_dir

    def say(code, key, sentence, hint):
        rep.add(code, Severity.ERROR, f"{W.label(key)}: {sentence}", field_name=key, location=pc.location(key),
                hint=hint)

    def inclined(key, section):
        a = section.removed_incidence_deg
        if section.is_file and abs(a) > 0.01:      # below 0.01 deg: sampling noise of a closed section
            rep.add("CFG-TSD-010", Severity.NOTICE, f"section file {Path(section.source).name}: chord line "
                    f"inclined by {a:.3f} deg, removed; enter it as twist / incidence.", field_name=key,
                    location=pc.location(key))

    if "tsd_sections" in pc.values:
        for k in ("tsd_thickness", "tsd_camber"):
            if k in pc.values:
                say("CFG-TSD-007", k, f"{W.label('tsd_sections')} already gives the thickness and the camber of "
                    f"the whole span; {W.label(k)} must not be given as well.",
                    f"remove the {k} line   # or remove tsd_sections")
        if sec.from_deck(pc.values["tsd_sections"]):
            if not _deck_has_sections(pc, vals):
                say("CFG-TSD-008", "tsd_sections", f"the word deck takes the sections from {W.label('aero_deck')}: {_NO_FOIL}",
                    "tsd_sections 0 root.dat 1 tip.dat   # or the ZAERO deck with the PAFOIL7 cards in aero_deck")
            return
        try:
            fld = sec.parse_sections_spec(pc.values["tsd_sections"], base)
        except sec.SectionListError as e:
            say("CFG-TSD-009", "tsd_sections", str(e), "tsd_sections 0 root.dat 0.4 mid.dat 1 tip.dat   # span "
                "fraction, section; first 0, last 1, increasing")
        except sec.SectionError as e:
            say("CFG-TSD-008", "tsd_sections", str(e), "tsd_sections 0 root.dat 1 tip.dat   # section files next "
                "to the config, or names such as naca2412")
        else:
            for s_ in fld.sections:
                inclined("tsd_sections", s_)
        return
    for key in ("tsd_thickness", "tsd_camber"):
        val = pc.values.get(key)
        if val is None or sec.is_analytic_name(val):
            continue
        try:
            s_ = sec.load_section(val, base)
        except sec.SectionError as e:
            say("CFG-TSD-008", key, str(e), f"{key} {'naca2412' if key == 'tsd_camber' else 'naca65a004'}   # a name, or the path of a section file next to "
                "the config")
        else:
            inclined(key, s_)


def _tsd_viscous_rules(pc, vals, rep):
    """CFG-TSD-015 boundary-layer settings without a Reynolds number, or together with the forced pitch;
    CFG-TSD-016 a Reynolds number too low for the turbulent layer."""
    if vals.get("tsd_reynolds") is None:
        for key in ("tsd_reynolds_length", "tsd_transition"):
            if key in pc.values:
                rep.add("CFG-TSD-015", Severity.WARNING, f"{W.label(key)} is not used: the flow is inviscid until "
                        f"{W.label('tsd_reynolds')} is given.", field_name=key, location=pc.location(key),
                        hint="tsd_reynolds 1e7   # or remove this line", promote_in_strict=True)
        return
    if any(k in pc.values for k in _TSD_PITCH) and vals.get("tsd_pitch_order", 2) != 0:
        rep.add("CFG-TSD-015", Severity.ERROR, "The forced pitch of finite amplitude has no boundary layer; the "
                "small-amplitude response has one.", field_name="tsd_pitch_order",
                location=pc.location("tsd_pitch_order") or pc.location("tsd_reynolds"),
                hint="tsd_pitch_order 0   # small-amplitude response; or remove tsd_reynolds")
    re_ = _fnum(vals.get("tsd_reynolds"))
    if re_ is not None and 0 < re_ < 3e5:
        rep.add("CFG-TSD-016", Severity.WARNING, f"{W.label('tsd_reynolds')} {re_:g} is low: the boundary layer is "
                "computed as turbulent from the transition point on, which is not expected below about 3e5.",
                field_name="tsd_reynolds", location=pc.location("tsd_reynolds"), promote_in_strict=True)


def _tsd_static_rules(pc, vals, rep):
    """CFG-TSD-017 the statically deformed mean flow (tsd_static_q): what it cannot be combined with, and a wing
    without lift, which keeps its shape."""
    steady = vals.get("model") == "tsd" and vals.get("mode", "steady") == "steady"
    if vals.get("tsd_static_q") is None:
        if steady:
            for key in ("nmodes",) + _SPLINE_KEYS:
                if key in pc.values:
                    rep.add("CFG-KEY-003", Severity.WARNING, f"{W.label(key)} is not used: the steady flow needs "
                            f"structural modes only when {W.label('tsd_static_q')} is given.", field_name=key,
                            location=pc.location(key), hint=f"remove the {key} line")
        return

    def bad(message, hint, severity=Severity.ERROR):
        rep.add("CFG-TSD-017", severity, message, field_name="tsd_static_q", location=pc.location("tsd_static_q"),
                hint=hint, promote_in_strict=severity is Severity.WARNING)

    name = W.label("tsd_static_q")
    if vals.get("tsd_increment"):
        return bad(f"{name} is not available together with {W.label('tsd_increment')}.",
                   "remove tsd_static_q, or use aero_method tsd for the whole wing")
    if any(k in pc.values for k in _TSD_PITCH):
        return bad("The forced pitch is computed on the rigid shape.",
                   "remove tsd_static_q, or use the method 'gaf' for small oscillations about the deformed shape")
    if vals.get("tsd_section2d"):
        return bad("A two-dimensional section has no static deformation.", "remove tsd_static_q or tsd_section2d")
    if steady and "structure" not in pc.values and any(INDEXED_PATTERNS["surface"][0].match(k) for k in pc.values):
        return bad("The deformed shape needs the structure of the wing; this case has only its planform.",
                   "add the structure (structure ..., structure_file ...), or remove tsd_static_q")
    if any(k.startswith(("incidence", "twist", "airfoil", "aero_deck")) for k in pc.values):
        return
    alphas = vals.get("alphas")
    if steady and isinstance(alphas, (list, tuple)) and any((_fnum(a) or 0.0) != 0.0 for a in alphas[:2]):
        return
    from .builder import tsd_lifting
    try:
        lifts = tsd_lifting(vals, pc.base_dir)
    except Exception:                                    # a wrong section or number is reported by its own rule
        return
    if not lifts:
        bad(f"{name} has no effect: at zero incidence without camber or twist the wing carries no lift and keeps "
            "its shape.", "alpha 1.0   # or remove tsd_static_q", Severity.WARNING)


def _tsd_mean_file_rules(pc, vals, rep):
    """CFG-TSD-018 the steady flow of a file (tsd_mean_file): the file itself, its Mach number, and the settings of the
    TSD steady flow, which it replaces."""
    if vals.get("model") == "uvlm":                      # does not read the file (CFG-KEY-003 says so)
        return
    name = vals.get("tsd_mean_file")
    if not name:
        for key in (k for k in TSD_MEAN_PLACE if k in pc.values):
            rep.add("CFG-TSD-018", Severity.ERROR, f"{W.label(key)} belongs to {W.label('tsd_mean_file')}, which is not given.",
                    field_name=key, location=pc.location(key), hint="tsd_mean_file flow.q")
        return
    label = W.label("tsd_mean_file")

    def bad(message, hint, field="tsd_mean_file", severity=Severity.ERROR):
        rep.add("CFG-TSD-018", severity, message, field_name=field, location=pc.location(field), hint=hint,
                promote_in_strict=severity is Severity.WARNING)

    for key in ("tsd_thickness", "tsd_camber", "tsd_sections", "alpha", "tsd_alpha", "tsd_beta", "alphas", "tsd_reynolds",
                "tsd_static_q", "tsd_section2d", *(k for k in _TSD_PITCH if k != "tsd_pitch_reuse_lu")):
        if key in pc.values and pc.values[key] is not False:
            bad(f"{label} gives the steady flow; {W.label(key)} belongs to the steady flow that TSD computes itself.",
                f"remove the {key} line   # or remove tsd_mean_file", key)
    for key in ("tsd_tol", "tsd_maxiter", "tsd_ptc", "tsd_ptc_maxiter"):
        if key in pc.values:
            bad(f"{W.label(key)} is not used: the steady flow comes from {label}.", f"remove the {key} line", key,
                Severity.WARNING)
    if vals.get("tsd_increment"):
        from ..aero.tsd_coupling import regions
        try:
            named = [n for n, profile in regions(vals["tsd_increment"]) if profile]
        except ValueError:                               # reported by CFG-TSD-014
            named = []
        if named:
            bad(f"{label} gives the flow of every wing; a section after the surface name ({', '.join(named)}) is "
                "not used with it.", "tsd_increment wing,tail   # names only", "tsd_increment")
    from ..aero.tsd_background import BackgroundError, Placement, flow_mach, read_field
    path, grid = (None if not x else Path(str(x)) if Path(str(x)).is_absolute() else Path(pc.base_dir or ".") / str(x)
                  for x in (name, vals.get("tsd_mean_grid")))
    try:
        Placement(vals.get("tsd_mean_axes") or "x y z").columns()
    except BackgroundError as exc:
        bad(f"{W.label('tsd_mean_axes')}: {exc}.", "tsd_mean_axes x -z y   # CFD model with y up", "tsd_mean_axes")
    scale = _fnum(vals.get("tsd_mean_scale"))
    if scale is not None and scale <= 0:
        bad(f"{W.label('tsd_mean_scale')} must be positive.", "tsd_mean_scale 0.001   # CFD file in mm", "tsd_mean_scale")
    if grid is not None and not grid.is_file():
        return bad(f"cannot read {grid}: no such file", "tsd_mean_grid wing.xyz   # PLOT3D grid of the solution", "tsd_mean_grid")
    try:
        mach = flow_mach(path, grid)
        if sum(p.stat().st_size for p in (path, grid) if p) < 2e7:   # a larger flow is read once, in the run
            read_field(path, grid)
    except BackgroundError as exc:
        return bad(str(exc), "tsd_mean_file flow.txt   # text file: mach 0.85, then x y z cp, then the points"
                   if grid is None else "tsd_mean_file wing.q   # PLOT3D solution of the grid in tsd_mean_grid")
    m = _fnum(vals.get("mach"))
    if m is not None and abs(m - mach) > 1e-3:
        bad(f"{path.name} is a flow at Mach {mach:g}, the analysis is at Mach {m:g}.", f"mach {mach:g}")


def _increment_refusal(vals) -> tuple:
    """(message, hint) of CFG-TSD-011: which setting keeps tsd_increment from being used."""
    name, drop = W.label("tsd_increment"), "remove the tsd_increment line"
    if vals.get("model") not in ("flutter", "gust", "ase", "maneuver", "transient") or vals.get("mode") in ("uq", "margin"):
        return f"'{name}' is not available in this job.", drop
    given = next((k for k in ("qhh_file", "gaf_file") if vals.get(k)), None)
    if given:
        return (f"'{name}' changes the pressures that FLAAP computes; here the aerodynamics come from {W.label(given)}.", drop)
    if not 0 <= (_fnum(vals.get("mach")) or 0.) < 1:
        return f"'{name}' works at subsonic speed only; the Mach number is {vals.get('mach')}.", drop
    return (f"'{name}' works with DLM or the ZONA6 panels; the method here is {vals.get('aero_method')}.",
            "aero_method dlm")


def transonic_keys(vals) -> dict:
    """The keys that bring thickness and shocks into this linear subsonic job: the first of FLAAP's three ways that the
    job accepts, {} when it accepts none (hint of CFG-RANGE-007; tests/test_transonic_hint.py applies it to every
    shipped example)."""
    from .aero_db_spec import _reads
    model, mode = str(vals.get("model")), str(vals.get("mode"))
    has = lambda kind: any(INDEXED_PATTERNS[kind][0].match(k) for k in vals)
    rows = [str(vals[k][0]) for k in vals if k.startswith("surface") and k[7:].isdigit() and vals[k]]
    if not rows and not vals.get("aero_deck"):               # the wing a built-in structure brings (builder)
        rows = [{"demo_aircraft": "wing"}.get(s, s) for s in [vals.get("structure")]
                if s in ("goland", "agard445", "plate", "beam", "demo_aircraft")]
    half = vals.get("symmetry", "none") == "symmetric"
    single = vals.get("mach_list") in (None, "", []) and vals.get("sweep") != "mach" and mode not in ("uq", "margin")
    across = any(float(vals[k][2]) * float(vals[k][6]) < 0 for k in vals                 # one surface over both halves
                 if k.startswith("surface") and k[7:].isdigit() and vals[k] and len(vals[k]) > 6)
    if (half and single and vals.get("hinge_dof") in (None, "", "none") and (model in ("flutter", "gust", "freeplay", "transient", "aero") or mode == "divergence")
            and len(rows) == 1 and not vals.get("aero_deck") and not has("body") and not has("station")
            and vals.get("structure") != "demo_aircraft" and vals.get("rigid_body_axes") in (None, "none")):
        return {"aero_method": "tsd", "tsd_thickness": "naca0006"}                   # the whole wing (CFG-TSD-003 / 005)
    if (model in ("flutter", "gust", "ase", "maneuver", "transient") and single and not across
            and (rows or vals.get("aero_deck")) and not vals.get("qhh_file")):
        way = {"tsd_increment": rows[0] if rows else "CAERO_panel_name",             # one surface (CFG-TSD-011)
               "tsd_thickness": "naca0006"}
        if not half:
            way["tsd_interaction"] = "true"                  # no mirror image: the other half is coupled
        return way if vals.get("aero_method") in ("dlm", "zona6") else {"aero_method": "dlm", **way}
    if not _reads(vals, "aic_correction") or str(vals.get("structure")) in ("section", "goland_flap"):
        return {}
    source = "tsd" if half and len(rows) == 1 and not across and not has("body") else "file"                  # CFG-AERODB-011 / 014
    return {"aic_correction": "pressure", "aic_correction_source": source,
            **({"aic_correction_file": "your_loading.txt"} if source == "file" else {"aic_correction_thickness": "naca0006"})}


def _transonic_hint(vals) -> str:
    """:func:`transonic_keys` in the words of the settings, with the config line behind (Studio shows the words)."""
    ways, L = transonic_keys(vals), W.label
    if not ways:
        return "This job has no transonic correction: a flutter run with the TSD method shows how large the effect is."
    if "tsd_increment" in ways:
        say = (("Choose DLM as '" + L("aero_method") + "'. " if "aero_method" in ways else "")
               + f"Enter {ways['tsd_increment']} in '{L('tsd_increment')}' and the section of your wing in '{L('tsd_thickness')}'"
               + (f", and turn on '{L('tsd_interaction')}'." if "tsd_interaction" in ways else "."))
    elif "aic_correction" not in ways:
        say = f"Choose TSD as '{L('aero_method')}' and enter the section of your wing in '{L('tsd_thickness')}'."
    elif "aic_correction_file" in ways:
        say = f"Correct the loads with a measured or CFD loading: '{L('aic_correction')}' and '{L('aic_correction_file')}'."
    else:
        say = (f"Turn on '{L('aic_correction')}' with the TSD flow as '{L('aic_correction_source')}' and enter the section "
               f"of your wing in '{L('aic_correction_thickness')}'.")
    return f"{say} (config line: {', '.join(f'{k} {v}' for k, v in ways.items())})"


def _tsd_flat_rules(pc, vals, rep):
    """CFG-TSD-020: a transonic method whose mean flow is a flat plate at zero incidence is linear theory again."""
    from ..aero.tsd_coupling import regions
    from .aero_db_spec import _reads
    if vals.get("model") == "tsd" or vals.get("aero_deck"):  # its own default section; a deck may bring camber (run: note)
        return
    shape = lambda v: str(v if v is not None else "flat").strip().lower() not in ("flat", "none", "0", "")
    aic = (vals.get("aic_correction") not in (None, "none") and vals.get("aic_correction_source") == "tsd"
           and _reads(vals, "aic_correction"))
    inc = vals.get("tsd_increment")
    if aic and vals.get("aero_method") != "tsd":
        key, way = "aic_correction_thickness", W.label("aic_correction_source") + " tsd"
        flat = key not in pc.values
    elif inc or vals.get("aero_method") == "tsd":
        key, way = "tsd_thickness", W.label("tsd_increment") if inc else "The TSD method"
        try:
            profiles = [p for _, p in regions(inc)] if inc else []
        except ValueError:
            return                                           # CFG-TSD-014
        turned = any(INDEXED_PATTERNS[k][0].match(q) for q in vals for k in ("incidence", "twist"))
        flat = (key not in pc.values and not any(map(shape, profiles)) and not shape(vals.get("tsd_camber"))
                and not vals.get("tsd_sections") and not vals.get("tsd_mean_file") and not turned
                and not any(_fnum(vals.get(k)) for k in ("tsd_alpha", "alpha", "tsd_beta")))
    else:
        return
    if flat:
        rep.add("CFG-TSD-020", Severity.WARNING,
                f"{way}: no wing section is given, so the transonic flow is that of a flat plate"
                f"{'' if aic else ' at zero incidence'}. It has no shocks, and the result stays that of linear theory.",
                field_name=key, hint=f"Enter the section of your wing in '{W.label(key)}'. (config line: {key} naca0006)")


def _tsd_nose_rules(pc, vals, rep):
    """CFG-TSD-022: a round nose at incidence on equal chordwise cells, or a swept wing without the swept-flow terms."""
    from ..aero.tsd_coupling import regions
    inc = vals.get("tsd_increment")
    if not (inc or "tsd" in (vals.get("model"), vals.get("aero_method"))) or vals.get("tsd_mean_file"):
        return
    lift = [abs(_fnum(vals.get("tsd_alpha", vals.get("alpha"))) or 0.0)]
    if not inc and isinstance(vals.get("alphas"), (list, tuple)):
        lift = [abs(_fnum(a) or 0.0) for a in vals["alphas"][:2]]
    if max(lift) < 2.0:
        return
    try:
        names = {part for name, _ in regions(inc) for part in str(name).split("+")} if inc else set()
    except ValueError:
        return                                               # CFG-TSD-014
    swept = False
    for key in (k for k in vals if k.startswith("surface") and k[7:].isdigit()):
        try:
            s = vals[key]
            root, tip = [float(q) for q in s[1:4]], [float(q) for q in s[5:8]]
        except (TypeError, ValueError, IndexError):
            continue
        if len(root) < 3 or len(tip) < 3:
            continue                                         # a short row: reported by the geometry check
        if not inc or str(s[0]) in names:
            swept |= abs(tip[0] - root[0]) > 0.36 * math.hypot(tip[1] - root[1], tip[2] - root[2])   # 20 deg
    coarse = "tsd_le_refine" not in pc.values
    plain = swept and "tsd_coefficients" not in pc.values
    if not (coarse or plain):
        return
    says, ways = [], []
    if coarse:
        says.append("equal chordwise cells miss the suction peak at the nose, and with it lift")
        ways.append("tsd_le_refine 4")
    if plain:
        says.append("the classic equation leaves out the swept-flow terms, which weakens the shocks of a swept wing")
        ways.append("tsd_coefficients nlr")
    rep.add("CFG-TSD-022", Severity.NOTICE,
            f"The transonic mean flow is at {max(lift):g} deg incidence: {', and '.join(says)}.",
            field_name="tsd_le_refine" if coarse else "tsd_coefficients", hint="\n".join(ways))


def _tsd_sonic_rules(pc, vals, rep):
    """CFG-TSD-023: close to Mach 1 on an unswept wing the Murman switch does not converge (measured: rectangular wing,
    5 % thick, from M 0.97; the 4 % AGARD 445.6 wing with 45 deg sweep converges at M 0.99)."""
    from ..aero.tsd_coupling import regions
    inc = vals.get("tsd_increment")
    mach = _fnum(vals.get("mach")) or 0.0
    if (not (inc or "tsd" in (vals.get("model"), vals.get("aero_method"))) or vals.get("tsd_mean_file")
            or not 0.965 <= mach < 1.0 or vals.get("tsd_flux_scheme", "murman") != "murman"):
        return
    try:
        names = {part for name, _ in regions(inc) for part in str(name).split("+")} if inc else set()
    except ValueError:
        return                                               # CFG-TSD-014
    for key in (k for k in vals if k.startswith("surface") and k[7:].isdigit()):
        try:
            s = vals[key]
            root, tip = [float(q) for q in s[1:4]], [float(q) for q in s[5:8]]
        except (TypeError, ValueError, IndexError):
            continue
        if (not inc or str(s[0]) in names) and \
                abs(tip[0] - root[0]) <= 0.36 * math.hypot(tip[1] - root[1], tip[2] - root[2]):       # 20 deg
            rep.add("CFG-TSD-023", Severity.WARNING,
                    f"At Mach {mach:g} the transonic flow of a wing with little sweep often does not converge with "
                    f"Murman-Cole switching, and the run can take long before it stops.", field_name="tsd_flux_scheme",
                    location=pc.location("tsd_flux_scheme"), hint="tsd_flux_scheme eo")
            return


def _tsd_region_rules(pc, vals, rep):
    """The layout of the surfaces of tsd_increment (the rows; a deck is checked when it is read)."""
    from ..aero.tsd_coupling import regions
    from ..aero.tsd_region import frame
    from ..geometry import Surface
    rows = {}
    for key in (k for k in vals if k.startswith("surface") and k[7:].isdigit()):
        try:
            s = vals[key]
            rows[str(s[0])] = key, Surface(str(s[0]), tuple(map(float, s[1:4])), float(s[4]),
                                           tuple(map(float, s[5:8])), float(s[8]))
        except (TypeError, ValueError, IndexError):
            pass                                             # the row itself is reported by its own check
    try:
        named = [n for n, _ in regions(vals["tsd_increment"])]
    except ValueError:                                       # CFG-TSD-014
        return
    for name in named:
        parts = [name] if name in rows else [p.strip() for p in name.split("+")]
        if any(p not in rows for p in parts):
            continue
        key = rows[parts[0]][0]
        try:
            fr = frame([rows[p][1] for p in parts])
        except ValueError as exc:
            rep.add("CFG-TSD-011", Severity.ERROR, f"{W.label('tsd_increment')} {name}: {exc}", field_name=key,
                    location=pc.location(key))
            continue
        if fr.needs_coupling(vals.get("symmetry", "none")) and not vals.get("tsd_interaction"):
            rep.add("CFG-TSD-011", Severity.ERROR,
                    f"{name} starts at y = 0 and the model is not a symmetric half model. The transonic flow of one "
                    f"wing takes its other half as a mirror image; the difference needs the coupled solution "
                    f"({W.label('tsd_interaction')}).", field_name="tsd_interaction", hint="tsd_interaction true")
            return


def _tsd_rules(pc, vals, rep):
    import math
    _tsd_mean_file_rules(pc, vals, rep)
    _tsd_viscous_rules(pc, vals, rep)
    _tsd_static_rules(pc, vals, rep)
    if any(k in pc.values for k in _TSD_PITCH):
        def pitch_error(key, message):
            rep.add("CFG-TSD-014", Severity.ERROR, message, field_name=key, location=pc.location(key))

        for key in ("tsd_pitch_k", "tsd_pitch_deg", "tsd_pitch_axis_x"):
            if key not in vals or not math.isfinite(vals[key]) or (key != "tsd_pitch_axis_x" and vals[key] <= 0):
                pitch_error(key, f"{W.label(key)} is missing: the forced pitch oscillation needs it." if key not in vals
                            else f"{W.label(key)} must be above 0 (got {vals[key]}).")
        if (vals.get("mode", "steady") != "steady" or "alphas" in vals or
                (vals.get("tsd_flux_scheme") != "eo" and vals.get("tsd_pitch_order", 2) != 0)
                or not vals.get("mach", 0.) > 0.):
            pitch_error("tsd_pitch_k", f"The forced pitch oscillation runs in mode steady with one {W.label('alpha').lower()} "
                        f"(not {W.label('alphas')}), a Mach number above 0 and {W.label('tsd_flux_scheme')} eo.")
        if not 0 <= vals.get("tsd_pitch_order", 2) <= 10:
            pitch_error("tsd_pitch_order", f"{W.label('tsd_pitch_order')} must be 1 to 10, or 0 for the small-amplitude response "
                        f"(got {vals['tsd_pitch_order']}).")
    if vals.get("tsd_coefficients", "classic") not in ("classic", "ames", "nlr"):
        rep.add("CFG-TSD-013", Severity.ERROR, "tsd_coefficients must be classic, ames or nlr.",
                field_name="tsd_coefficients", location=pc.location("tsd_coefficients"))
    if vals.get("tsd_flux_scheme","murman") not in ("eo","murman"):
        rep.add("CFG-TSD-012", Severity.ERROR, "tsd_flux_scheme must be eo or murman.",
                field_name="tsd_flux_scheme",location=pc.location("tsd_flux_scheme"))
    refine = _fnum(vals.get("tsd_le_refine")) or 1.0
    if refine > 1:
        from ..aero.tsd import max_le_refine
        nx = int(_fnum(vals.get("tsd_nx")) or 24)
        most = max_le_refine(nx) if nx >= 2 else refine
        if refine > most:
            rep.add("CFG-TSD-021", Severity.ERROR,
                    f"{W.label('tsd_le_refine')} {refine:g} is too large for {nx} chordwise points: cells that grow by "
                    "15 % each do not reach the trailing edge.",
                    field_name="tsd_le_refine", location=pc.location("tsd_le_refine"),
                    hint=f"tsd_le_refine {max(1.0, int(most * 5) / 10):g}   # or a larger tsd_nx")
    inc = vals.get("tsd_increment")
    beta = _fnum(vals.get("tsd_beta")) or 0.0
    if beta:
        if not inc:
            rep.add("CFG-TSD-019", Severity.ERROR,
                    f"{W.label('tsd_beta')} is the sideslip of the surfaces with a TSD correction; no surface is named.",
                    field_name="tsd_beta", location=pc.location("tsd_beta"), hint="tsd_increment fin")
        elif str(vals.get("symmetry", "none")).lower() != "none":
            rep.add("CFG-TSD-019", Severity.ERROR,
                    "A steady sideslip loads the two sides of the aircraft differently; a half model cannot hold it.",
                    field_name="tsd_beta", location=pc.location("tsd_beta"),
                    hint="symmetry none   # and draw both halves; or remove tsd_beta")
        if abs(beta) > 5.0:
            rep.add("CFG-RANGE-006", Severity.WARNING,
                    f"tsd_beta {beta:g} deg: small-disturbance theory loses accuracy beyond a few degrees "
                    "(leading-edge suction peak, separation not modelled).",
                    field_name="tsd_beta", location=pc.location("tsd_beta"), promote_in_strict=True)
    if vals.get("tsd_interaction") and not inc:
        rep.add("CFG-TSD-014", Severity.ERROR, "tsd_interaction couples the surfaces that carry a TSD correction, and "
                "no surface has one.", field_name="tsd_interaction", location=pc.location("tsd_interaction"),
                hint="Name the surfaces in tsd_increment, or set tsd_interaction false")
    if "tsd_interaction_rank" in vals:
        if (_fnum(vals.get("tsd_interaction_rank")) or 0) < 1:
            rep.add("CFG-TSD-014", Severity.ERROR, "tsd_interaction_rank must be a whole number of 1 or more.",
                    field_name="tsd_interaction_rank", location=pc.location("tsd_interaction_rank"),
                    hint="remove the tsd_interaction_rank line")
        elif not vals.get("tsd_interaction"):
            rep.add("CFG-TSD-014", Severity.ERROR, "tsd_interaction_rank limits the coupling of the corrected surfaces, "
                    "and that coupling is off.", field_name="tsd_interaction_rank",
                    location=pc.location("tsd_interaction_rank"),
                    hint="tsd_interaction true   # or remove the tsd_interaction_rank line")
    if inc:
        from ..aero.tsd_coupling import regions
        try:
            from .builder import tsd_thickness
            selected = regions(inc)
            for _, profile in selected:
                if profile:
                    tsd_thickness(profile)
            if not vals.get("tsd_interaction") and (len(selected) > 1 or selected[0][1]):
                raise ValueError("Multiple regions or profile overrides require tsd_interaction true.")
            rows = [str(vals[k][0]) for k in vals if k.startswith("surface") and k[7:].isdigit() and vals[k]]
            unknown = [p for n, _ in selected if rows and n not in rows for p in map(str.strip, n.split("+"))
                       if p not in rows]
            if unknown and not vals.get("aero_deck"):
                raise ValueError(f"tsd_increment names {', '.join(unknown)}; the surfaces are {', '.join(rows)}.")
        except ValueError as exc:
            rep.add("CFG-TSD-014", Severity.ERROR, str(exc), field_name="tsd_increment")
        _tsd_region_rules(pc, vals, rep)
        if (vals.get("aero_method", "dlm") not in ("dlm", "zona6")
                or vals.get("model") not in ("flutter", "gust", "ase", "maneuver", "transient")
                or vals.get("mode") in ("uq", "margin") or any(vals.get(k) for k in ("qhh_file", "gaf_file"))
                or not 0 <= (_fnum(vals.get("mach")) or 0.) < 1):
            message, hint = _increment_refusal(vals)
            rep.add("CFG-TSD-011", Severity.ERROR, message, field_name="tsd_increment",
                    location=pc.location("tsd_increment"), hint=hint)
        _tsd_sections_rules(pc, vals, rep)
    if inc or vals.get("aero_method") == "tsd" or vals.get("model") == "tsd":
        for key, (_, kind) in TSD_NUMERICS.items():
            if key not in vals or kind not in ("float","int"):
                continue
            x = vals[key]
            valid = _is_float(x) and math.isfinite(float(x)) and float(x) > 0
            if valid and kind == "int":
                valid = float(x).is_integer() and float(x) >= (1 if key in ("tsd_maxiter", "tsd_ptc_maxiter") else 2)
            if valid and key == "tsd_tol":
                valid = float(x) < 1
            if not valid:
                rep.add("CFG-TSD-004", Severity.ERROR, f"{W.label(key)} must be "
                        + (("a whole number of 1 or more" if key in ("tsd_maxiter", "tsd_ptc_maxiter") else
                            "a whole number of 2 or more") if kind == "int" else
                           "above 0 and below 1" if key == "tsd_tol" else "a number above 0") + f" (got {x}).",
                        field_name=key, location=pc.location(key), hint=f"remove the {key} line   # takes the default")
        m = vals.get("mach", 0.0)
        if not 0 <= m < 1:
            rep.add("CFG-TSD-004", Severity.ERROR, "This TSD solver requires 0 <= mach < 1.",
                    field_name="mach", location=pc.location("mach"))
        if not 0.5 <= m < 1.0:
            rep.add("CFG-RANGE-001", Severity.WARNING,
                    f"TSD is meant for transonic flow; mach {m} is outside 0.5 <= M < 1.",
                    field_name="mach", location=pc.location("mach"), promote_in_strict=True)
    if vals.get("aero_method") == "tsd" or vals.get("model") == "tsd":
        rows = sorted((k for k in vals if k.startswith("surface") and k[7:].isdigit()), key=lambda k: int(k[7:]))
        if len(rows) > 1:
            from ..aero.tsd_planform import join_surfaces
            from ..geometry import Surface
            try:
                panels = [Surface(str(s[0]), tuple(map(float, s[1:4])), float(s[4]), tuple(map(float, s[5:8])),
                                  float(s[8]), nchord=int(s[9]), nspan=int(s[10])) for s in (vals[k] for k in rows)]
            except (TypeError, ValueError, IndexError):
                panels = None                           # the row itself is reported by its own check
            try:
                if panels:
                    join_surfaces(panels)
            except ValueError as exc:
                rep.add("CFG-TSD-001", Severity.ERROR, f"TSD needs one half wing: {exc}",
                        field_name=rows[1], location=pc.location(rows[1]),
                        hint="give the wing panels only, each root on the tip of the panel inboard of it, "
                             "or use another aerodynamic method")
            n = vals.get("tsd_ny", 10)
            if panels and _is_float(n) and float(n) < len(panels) + 1:
                rep.add("CFG-TSD-001", Severity.ERROR, f"tsd_ny is {n}; a half wing of {len(panels)} panels needs "
                        f"at least {len(panels) + 1} spanwise TSD grid points.", field_name="tsd_ny",
                        location=pc.location("tsd_ny"))
        if vals.get("symmetry", "none") != "symmetric":
            rep.add("CFG-TSD-003", Severity.ERROR,
                    "TSD requires symmetry symmetric: its y = 0 wall cannot represent a full-span or "
                    "antisymmetric flow.", field_name="symmetry", location=pc.location("symmetry"),
                    hint="use a symmetric half-wing model, or choose another aerodynamic method")
        if vals.get("model") in ("maneuver", "ase") or (vals.get("model") == "trim"
                and vals.get("mode") != "divergence"):
            _mdl, _md = vals.get("model"), vals.get("mode")
            _what = (f"the {TASKS[task_of(_mdl, _md)]['title']} task" if _mdl != "trim" and task_of(_mdl, _md) else
                     f"the {_mdl} task" if _mdl != "trim" else f"the method '{method_words(_mdl, _md)}'")
            rep.add("CFG-TSD-005", Severity.ERROR,
                    "This TSD coupling does not provide control columns or panel load transfer, which "
                    f"{_what} needs. Control deflection, trim, load-factor loads, maneuver and ASE jobs "
                    "use another aerodynamic method.", field_name="aero_method")
        if vals.get("structure") == "demo_aircraft" or vals.get("rigid_body_axes") not in (None, "none"):
            rep.add("CFG-TSD-005", Severity.ERROR,
                    "This TSD coupling requires a single clamped modal wing, not a free-aircraft body-axis model.",
                    field_name="structure")
        if "alpha" in pc.values and "tsd_alpha" in pc.values and pc.values["alpha"] != pc.values["tsd_alpha"]:
            rep.add("CFG-CONFLICT-002", Severity.ERROR,
                    "alpha and tsd_alpha specify different TSD mean-flow incidences; give only one.",
                    field_name="tsd_alpha", location=pc.location("tsd_alpha"))
        if any(INDEXED_PATTERNS["body"][0].match(k) for k in vals):
            rep.add("CFG-TSD-005", Severity.ERROR,
                    "TSD does not couple bodyN fuselage panels; a wing/body configuration needs another solver.",
                    field_name="aero_method")
        if any(INDEXED_PATTERNS["station"][0].match(k) for k in vals):
            rep.add("CFG-TSD-005", Severity.ERROR,
                    "TSD pressure-to-panel load transfer is not available for stationN loads. "
                    "The modal response and native TSD-grid pressures can be computed without stationN.",
                    field_name="aero_method")
        from .builder import tsd_camber, tsd_thickness
        from ..aero.sections import is_analytic_name
        for key, fn in (("tsd_thickness", tsd_thickness), ("tsd_camber", tsd_camber)):
            if key in vals and (key not in pc.values or is_analytic_name(vals[key])):     # a file: _tsd_sections_rules
                try:
                    fn(vals[key])
                except ValueError as e:
                    hint = "tsd_thickness naca0006   # NACA 00xx, naca65a004 or a section file"
                    if key == "tsd_camber":
                        hint = "tsd_camber naca2412   # NACA 4-digit mean line, a section file, or flat"
                        try:
                            tsd_thickness(vals[key])
                            hint = f"tsd_camber flat   # {vals[key]} has no camber line; it is a name for tsd_thickness"
                        except ValueError:
                            pass
                    rep.add("CFG-VALUE-001", Severity.ERROR, str(e), field_name=key, location=pc.location(key), hint=hint)
        _tsd_sections_rules(pc, vals, rep)
        _tsd_camber_conflict(pc, vals, rep)
        for key in ("tsd_alpha", "alpha"):
            a = vals.get(key)
            if isinstance(a, (int, float)) and abs(a) > 5.0:
                rep.add("CFG-RANGE-006", Severity.WARNING,
                        f"{key} {a} deg: small-disturbance theory loses accuracy beyond a few degrees "
                        "(leading-edge suction peak, separation not modelled).",
                        field_name=key, location=pc.location(key), promote_in_strict=True)
        if "alphas" in vals and vals.get("model") == "tsd" and vals.get("mode", "steady") != "steady":
            rep.add("CFG-TSD-002", Severity.WARNING, "alphas (incidence sweep) is only used by mode steady; "
                    "the GAFs use tsd_alpha.", field_name="alphas", location=pc.location("alphas"),
                    promote_in_strict=True)
    _tsd_flat_rules(pc, vals, rep)
    _tsd_nose_rules(pc, vals, rep)
    _tsd_sonic_rules(pc, vals, rep)
    am = vals.get("aero_method", "auto")
    m = vals.get("mach", 0.0)
    if am in ("machbox", "piston", "zona7"):
        if m <= 1.0:
            rep.add("CFG-RANGE-003", Severity.ERROR, f"The aerodynamic method '{am}' is for supersonic flow: the Mach number must be above 1.",
                    field_name="mach", location=pc.location("mach"),
                    hint="At Mach 1 exactly choose the sonic method (aero_method sonic)." if m == 1.0 else
                    "For Mach below 1 choose the subsonic method (aero_method dlm).")
        elif am == "piston" and m < 1.6:
            rep.add("CFG-RANGE-004", Severity.WARNING,
                    f"Piston theory is a high-Mach approximation; at Mach {m} the Mach-box method is more accurate "
                    "(aero_method machbox).",
                    field_name="mach", location=pc.location("mach"), promote_in_strict=True)
        if am == "zona7":
            _zona7_rules(pc, vals, rep, m)
        elif am == "machbox" and m > 1.0:
            _machbox_rules(pc, vals, rep, m)
    elif am == "auto" and m > 1.0 and _auto_reads_method(vals):
        from .auto_aero import auto_method_note
        rep.add("CFG-AUTO-001", Severity.NOTICE, auto_method_note(m) + ".", field_name="aero_method",
                location=pc.location("aero_method") or pc.location("mach"))
        _zona7_rules(pc, vals, rep, m)
    elif am == "auto" and m == 1.0 and _auto_reads_method(vals):
        from .auto_aero import auto_method_note
        rep.add("CFG-AUTO-001", Severity.NOTICE, auto_method_note(m) + ".", field_name="aero_method",
                location=pc.location("aero_method") or pc.location("mach"))
        _sonic_rules(pc, vals, rep)
    elif am == "sonic":
        if m == 1.0:
            _sonic_rules(pc, vals, rep)
        else:
            rep.add("CFG-RANGE-003", Severity.ERROR, f"The aerodynamic method 'sonic' is for Mach 1 exactly; the Mach "
                    f"number is {m}.", field_name="mach", location=pc.location("mach"),
                    hint="Set the Mach number to 1, or choose the automatic method (DLM below, sonic at, supersonic panels "
                         "above Mach 1). (config line: aero_method auto)")
    elif am == "auto" and (str(vals.get("model")) == "modal" or vals.get("mode") == "heating"):
        pass                               # no potential-flow solve, any mach (the aero mesh is only drawn)
    elif m >= 1.0:
        rep.add("CFG-RANGE-002", Severity.ERROR, "The selected aerodynamic method (DLM, TSD, UVLM or strip theory) is limited to Mach numbers below 1. "
                "For supersonic flow choose the supersonic panel method, the Mach-box method or piston theory.",
                field_name="mach", location=pc.location("mach"),
                hint="aero_method sonic (Mach 1 exactly)" if m == 1.0 else "aero_method zona7 (several / non-coplanar surfaces), aero_method machbox or aero_method piston")
    elif (am in ("auto", "dlm", "zona6") and m >= 0.7 and vals.get("model") in ("flutter", "aero", "gust", "ase", "freeplay",
                                                                                      "trim", "maneuver", "transient")
          and not vals.get("gaf_file") and not vals.get("tsd_increment")
          and vals.get("aic_correction") in (None, "none")):
        steady = (vals["model"], vals.get("mode")) == ("aero", "steady")             # vortex lattice, no aero_method
        rep.add("CFG-RANGE-007", Severity.NOTICE,
                f"mach {m} is transonic: linear DLM has no thickness and no shocks, so "
                + ("it misses the transonic dip and usually over-predicts the flutter speed."
                   if vals["model"] in ("flutter", "ase", "freeplay") else
                   "the size of the air loads and the point where they act are only approximate."), field_name="mach",
                location=pc.location("mach"), hint="Choose the steady TSD method for this job. (config line: model tsd, mode steady)" if steady else
                _transonic_hint(vals))
    bodies = [k for k in vals if INDEXED_PATTERNS["body"][0].match(k)]
    if am not in ("zona6", "auto", "zona7", "sonic") and (bodies or any(k in vals for k in ("body_auto", "body_n_axial",
                                                                           "body_n_circ"))):
        k0 = (bodies or [k for k in ("body_auto", "body_n_axial", "body_n_circ") if k in vals])[0]
        rep.add("CFG-BODY-001", Severity.WARNING, f"{k0}: bodies are only used by the aerodynamic methods auto, "
                "zona6, sonic and zona7.", field_name=k0, location=pc.location(k0), hint="aero_method auto",
                promote_in_strict=True)
    for k in bodies:
        b = vals[k] if isinstance(vals[k], list) else [vals[k]]
        if len(b) >= 6 and not (all(_is_float(x) for x in b[1:6]) and float(b[4]) > 0 and float(b[5]) > 0):
            rep.add("CFG-VALUE-005", Severity.ERROR, f"{k}: x_nose, y, z, length, radius must be numbers "
                    "(length and radius > 0).", field_name=k, location=pc.location(k))
        if len(b) >= 7 and str(b[6]).lower() not in ("ellipsoid", "ogive", "cylinder"):
            rep.add("CFG-VALUE-001", Severity.ERROR, f"{W.row_label(k)}: the body shape must be one of {', '.join(W.row_values('body', 'shape'))}.",
                    field_name=k, location=pc.location(k))
    if bodies:
        _body_rules(pc, vals, rep, am, m, bodies)
    if (am == "uvlm" or vals.get("model") == "uvlm") and m > 0.3:
        rep.add("CFG-RANGE-005", Severity.WARNING,
                f"The UVLM is incompressible; mach {m} is ignored by the unsteady solver "
                "(the steady VLM applies Prandtl-Glauert).",
                field_name="mach", location=pc.location("mach"), promote_in_strict=True)


UVLM_MIN_CYCLES = 2.0     # harmonic motion: the first cycle is the wake start-up, the last one is analysed


def _uvlm_cycles_rule(pc, vals, rep):
    """Harmonic UVLM: the simulation end time rules (``vlm_routes``), so a carried-over end time shorter than
    the cycles asked for runs fewer cycles.  Checked when the reference semichord follows from the config
    (``bref`` or ``surfaceN`` keys); the route repeats the check on the real mesh and writes the cycles into the result."""
    try:
        te, k, U = _fnum(vals.get("t_end")), _fnum(vals.get("reduced_frequency")), _fnum(vals.get("velocity"))
        if te is None or not k or not U:
            return
        nc = _fnum(vals.get("ncycles")) or 4.0
        b = _fnum(vals.get("bref"))
        if b is None:
            from ..geometry import mean_aerodynamic_chord
            from .builder import surfaces_from_values
            sf = surfaces_from_values(vals)
            if sf is None:
                return
            b = 0.5 * mean_aerodynamic_chord(sf)
        T = 2.0 * math.pi * b / (k * U)
    except Exception:                                                    # noqa: BLE001
        return
    n_run = te / T
    if n_run >= nc - 1e-9 and n_run >= UVLM_MIN_CYCLES:
        return
    only = (f"covers {n_run:.2f} cycles of the motion (period {T:.4g} s)")
    if n_run < nc - 1e-9:
        msg = (f"{W.label('t_end')} {te:g} s {only}, fewer than the {nc:g} cycles asked for in {W.label('ncycles')}; the end "
               f"time rules, so the run stops there and the harmonic comes from the last cycle")
    else:
        msg = (f"{W.label('t_end')} {te:g} s {only}: the first cycle is the wake start-up and the harmonic is taken "
               f"from the last one, so at least {UVLM_MIN_CYCLES:g} cycles are needed")
    rep.add("CFG-UVLM-005", Severity.ERROR if n_run < 1.0 else Severity.WARNING, msg + ".",
            field_name="t_end", location=pc.location("t_end"),
            hint=f"remove {W.label('t_end').lower()} (the run then takes {nc:g} cycles = {nc * T:.4g} s) or set it to "
                 f"{max(nc, UVLM_MIN_CYCLES) * T:.4g} s")


def _uvlm_rules(pc, vals, rep):
    if vals.get("mode") == "harmonic" and not (vals.get("pitch_amplitude_deg") or vals.get("plunge_amplitude")):
        rep.add("CFG-UVLM-001", Severity.ERROR, "mode harmonic needs pitch_amplitude_deg and/or plunge_amplitude.",
                field_name="pitch_amplitude_deg", location=pc.location("mode"))
    if vals.get("mode") == "harmonic":
        _uvlm_cycles_rule(pc, vals, rep)
    if vals.get("mode") == "gust" and vals.get("gust_shape", "1-cos") == "1-cos" and "gust_length" not in vals:
        rep.add("CFG-UVLM-002", Severity.ERROR, "A 1-cos gust needs gust_length (gradient H [m]).",
                field_name="gust_length", location=pc.location("gust_shape"))
    if vals.get("free_wake") and vals.get("mode") in ("steady", "flutter"):
        rep.add("CFG-UVLM-003", Severity.WARNING, f"free_wake is only used by the time-marching modes, "
                f"not by mode {vals.get('mode')}.", field_name="free_wake", location=pc.location("free_wake"),
                promote_in_strict=True)


UVLM_NCHORD_5PCT = 20      # chordwise rings for ~5 % pitching-moment GAF error vs Theodorsen (k <= 1)


def _uvlm_mesh_rules(pc, vals, rep):
    """Mesh notice for UVLM GAFs / harmonic loads.  The vortex-ring lattice converges at first order in the
    chordwise count; measured on an AR-40 wing against Theodorsen (k = 0.3 and 1.0, nchord 4-32, after the
    TE-ring correction of audit A3/U3) the error of M_alpha about c/4 is about 75-100/nchord %, of the lift
    about 15-30/nchord %, so ~5 % on the moment needs nchord >= 20."""
    am = str(vals.get("aero_method", "")).lower()
    if not (am == "uvlm" or (vals.get("model") == "uvlm" and vals.get("mode") in ("flutter", "harmonic"))):
        return
    counts = []
    for key, val in vals.items():
        if INDEXED_PATTERNS["surface"][0].match(key) and isinstance(val, list):
            x = _fnum(val[9]) if len(val) > 9 else _fnum(vals.get("nchord"))
            if x is not None:
                counts.append(int(x))
    if not counts and _fnum(vals.get("nchord")) is not None:
        counts.append(int(_fnum(vals["nchord"])))
    if counts and 1 <= min(counts) < UVLM_NCHORD_5PCT:      # below 1: CFG-COUNT-001 already refuses it
        n = min(counts)
        rep.add("CFG-UVLM-004", Severity.NOTICE,
                f"UVLM with {n} chordwise rings: the lattice converges at first order in nchord, so the "
                f"pitching-moment GAFs are off by about {75.0 / n:.0f}-{100.0 / n:.0f} % and the lift by "
                f"{15.0 / n:.0f}-{30.0 / n:.0f} % against Theodorsen (k <= 1).",
                field_name="nchord", location=pc.location("nchord"),
                hint=f"nchord >= {UVLM_NCHORD_5PCT} for ~5 % on the moment (cost grows with nchord^2 to nchord^3)")


def _section_rules(pc, vals, rep):
    if vals.get("structure", "section") != "section":
        for k in vals:
            if k in SECTION_KEYS:
                rep.add("CFG-SECTION-001", Severity.WARNING, f"{k} only applies to structure section "
                        f"(the plant is {vals.get('structure')}).", field_name=k, location=pc.location(k),
                        promote_in_strict=True)
    z = vals.get("section_zeta")
    no_flap = vals.get("model") == "freeplay" and str(vals.get("section_flap", True)).strip().lower() in (
        "false", "no", "0", "off", "none")                  # 2-DOF plunge-pitch section: plunge, pitch
    if z is not None and (not isinstance(z, (list, tuple)) or len(z) not in ((2, 3) if no_flap else (3,))):
        rep.add("CFG-SECTION-002", Severity.ERROR, "section_zeta needs 3 values: plunge, pitch, flap"
                + (" (or 2 without the flap: plunge, pitch)." if no_flap else "."),
                field_name="section_zeta", location=pc.location("section_zeta"))
    given = [k for k in SECTION_KEYS if k in pc.values]
    if vals.get("structure", "section") != "section" or not given \
            or any(d.severity is Severity.ERROR and d.field in SECTION_KEYS for d in rep.diagnostics):
        return
    import numpy as np
    from .ext_routes import _section_overrides
    from ..models.typical_section import vasconcellos2016
    try:
        M = vasconcellos2016(**_section_overrides(vals)).matrices()[0]
    except (TypeError, ValueError, ZeroDivisionError):    # a value that is no number: its own message
        return
    n = 2 if no_flap else 3
    if not np.all(np.isfinite(M)) or np.linalg.eigvalsh(M[:n, :n])[0] <= 0:
        M2 = M[:2, :2]
        wing = np.all(np.isfinite(M2)) and np.linalg.eigvalsh(M2)[0] <= 0
        k = next((q for q in (("section_x_alpha", "section_r_alpha2") if wing else ("section_x_beta",
                  "section_r_beta2")) if q in pc.values), given[0])
        rep.add("CFG-SECTION-003", Severity.ERROR, "No real section has these masses: " + (
                "the distance of the center of gravity from the elastic axis is too large for the moment of inertia "
                "in pitch." if wing else "the static moment of the flap is too large for its moment of inertia."),
                field_name=k, location=pc.location(k),
                hint="section_r_alpha2 must be larger than section_x_alpha^2 (times wing mass / total mass)" if wing
                else "lower section_x_beta or raise section_r_beta2")


def _choice(key, choices=None):
    """Value must be one of a fixed set.  Without ``choices`` the set is the single source of words_spec
    (the same set Studio draws its select from); Studio reads the closure names ``key`` / ``choices``."""
    choices = tuple(choices) if choices is not None else W.values(key)

    def v(pc, vals, rep):
        if key in vals and str(vals[key]) not in choices:
            rep.add("CFG-VALUE-001", Severity.ERROR,
                    W.choice_message(key, vals[key], choices),
                    field_name=key, location=pc.location(key), hint=f"{key} {choices[0]}")
    return v


def _body_axes(vals) -> list:
    a = vals.get("rigid_body_axes")
    if a in (None, "none"):
        return []
    return [str(x) for x in (a if isinstance(a, list) else [a])]


FREE_FREE_IMPORTS = ("nastran", "ansys", "calculix", "openradioss_eig", "legacy") + IMPORT_STRUCTURES

# methods whose equations are those of a free-flying aircraft (rigid-body plunge / pitch, n_z, trim): the checked
# pitch maneuver and the trim of a free aircraft.  The other methods of the same routes (control effectiveness,
# divergence, abrupt / commanded control response, ...) also work on a clamped wing.
FREE_FLYING_METHODS = (("maneuver", "checked"), ("trim", "static"), ("trim", "survey"))


def needs_free_flying(model: str, mode: str) -> bool:
    """True when the method ``(model, mode)`` needs a free-flying model (the demo aircraft, or a free-free
    structure with rigid-body motions); a clamped wing cannot run it.  Studio reads it from /api/models."""
    return (model, mode) in FREE_FLYING_METHODS


def clamped_structure(vals: dict) -> bool | None:
    """True when the structure of the config is a built-in model that is clamped at its root and so has no
    rigid-body modes (goland, goland_ctrl, beam, agard445, a plate with a clamp), False for one that is free-free
    (demo_aircraft, a plate with ``clamp none``), None when only the built model can tell (a file, a mesh)."""
    s = str(vals.get("structure") or "goland").lower()
    if s in ("goland", "goland_ctrl", "beam", "agard445"):
        return True
    if s == "demo_aircraft":
        return False
    if s == "plate":
        c = vals.get("clamp", "y, 0.0")
        if vals.get("plate_supports") not in (None, "none"):
            from ..structures.plate import parse_edge_supports
            try:
                return any(k != "free" for k in parse_edge_supports(vals["plate_supports"]).values())
            except ValueError:
                return None
        if c in (None, "none", False) or (isinstance(c, str) and c.strip().lower() in ("none", "false")):
            return False
        return True
    return None


def free_flying_refusal(vals: dict, m: str, md: str) -> tuple[str, str, str]:
    """(sentence, hint, field) for a free-flying method (``needs_free_flying``) on a model that has no rigid-body
    modes.  One wording for the preflight (CFG-ROUTE-003) and the run."""
    s = vals.get("structure", "goland")
    msg = (f"{method_words(m, md)} needs a free-flying aircraft, and the {W.label('structure')} {s!r} has no "
           f"rigid-body modes (it is clamped). For a clamped wing choose {method_words('trim', 'control')} or "
           f"{method_words('trim', 'divergence')}.")
    hint = ("To keep this method use the free aircraft: a deck without supports, with its rigid-body modes kept and "
            "used as plunge and pitch   (config line: rigid_modes true and rigid_body_axes plunge, pitch)"
            if s == "nastran" else
            "To keep this method use a free-flying model, for example the demo aircraft   "
            "(config line: structure demo_aircraft)")
    return msg, hint, ("rigid_body_axes" if s in FREE_FREE_IMPORTS else "structure")


def _antisymmetric_half(pc, vals) -> bool:
    """True when the case is an antisymmetric half model: ``symmetry antisymmetric`` given, or (no symmetry
    line) the Nastran bulk deck of the case carries AEROS SYMXZ = -1 (aero_deck, else structure_file)."""
    if "symmetry" in pc.values:
        return str(vals.get("symmetry", "")).lower() == "antisymmetric"
    if vals.get("structure") != "nastran":
        return False
    for key in ("aero_deck", "structure_file"):
        f = vals.get(key)
        if not f or not str(f).lower().endswith((".bdf", ".dat", ".nas", ".blk")):
            continue
        p = Path(str(f))
        p = p if p.is_absolute() else pc.base_dir / p
        if not p.is_file():
            continue
        try:
            from ..io.nastran_aero import read_aero_deck
            return read_aero_deck(str(p)).symmetry == "antisymmetric"
        except Exception:                                   # noqa: BLE001 - only picks a default; the reader reports
            return False
    return False


def _needs_demo(pc, vals, rep):
    m, md = vals.get("model"), vals.get("mode")
    flying = needs_free_flying(m, md)
    if flying and vals.get("structure") in FREE_FREE_IMPORTS and "rigid_body_axes" not in pc.values:
        # an imported model for a free-flying job: take its rigid-body modes as plunge + pitch (the run stops with
        # "no rigid-body modes below rigid_hz" if the model is clamped); an antisymmetric half model has only the
        # lateral motions, so there lateral + roll + yaw
        anti = _antisymmetric_half(pc, vals)
        vals["rigid_body_axes"] = ["lateral", "roll", "yaw"] if anti else ["plunge", "pitch"]
        auto = "rigid_body_axes " + ", ".join(vals["rigid_body_axes"]) + (" (antisymmetric half model)" if anti else "")
        if vals.get("structure") in ("nastran",) + IMPORT_STRUCTURES and "rigid_modes" not in pc.values:
            vals["rigid_modes"] = True
            auto += " and rigid_modes true"
        rep.add("CFG-DEFAULT-001", Severity.NOTICE,
                f"{m}/{md} on an imported model: {auto} (free-flying aircraft from its rigid-body modes).",
                field_name="rigid_body_axes",
                hint="A clamped model has no rigid-body modes and stops at run time; set rigid_body_axes "
                     "explicitly to add roll, surge, lateral or yaw.")
    axes = _body_axes(vals)
    if axes and vals.get("structure") == "nastran" and "rigid_modes" not in pc.values:
        vals["rigid_modes"] = True                 # the motions asked for are those modes
        rep.add("CFG-DEFAULT-001", Severity.NOTICE, f"{W.label('rigid_modes')} not given; it is on because "
                f"{W.label('rigid_body_axes')} needs those modes.", field_name="rigid_modes")
    if axes and vals.get("structure") == "nastran" and pc.values.get("rigid_modes") is False:
        rep.add("CFG-STRUCT-006", Severity.ERROR, f"{W.label('rigid_modes')} is off, so the rigid-body modes of the "
                "structure file are left out, and the model cannot move as a free aircraft.", field_name="rigid_modes",
                location=pc.location("rigid_modes"), hint="rigid_modes true")
    bad = [a for a in axes if a not in ("plunge", "pitch", "roll", "surge", "lateral", "yaw")]
    if bad:
        rep.add("CFG-VALUE-001", Severity.ERROR, f"rigid_body_axes: unknown motion(s) {bad}.",
                field_name="rigid_body_axes", location=pc.location("rigid_body_axes"),
                hint="Use plunge, pitch, roll, surge, lateral, yaw.")
    free = vals.get("structure") == "demo_aircraft" or {"plunge", "pitch"} <= set(axes)
    clamped = clamped_structure(vals)
    if axes and clamped and not bad:
        # rigid-body motions asked of a model that is clamped at its root: it has none (run-time sentence is the
        # same: maneuver.body_axes_model)
        rep.add("CFG-STRUCT-006", Severity.ERROR,
                f"{W.label('rigid_body_axes')}: the {W.label('structure')} {vals.get('structure', 'goland')!r} is "
                f"clamped at its root and has no rigid-body motion to give.",
                field_name="rigid_body_axes", location=pc.location("rigid_body_axes"),
                hint="Remove the rigid_body_axes line for a clamped wing, or choose a free-free model "
                     "(structure demo_aircraft, or a Nastran / CalculiX model of the whole aircraft).")
    elif flying and clamped and not free:
        # a free-flying method on a clamped built-in wing: say what to choose instead, in the words of the methods
        msg, hint, fld = free_flying_refusal(vals, m, md)
        rep.add("CFG-ROUTE-003", Severity.ERROR, msg, field_name="structure", location=pc.location("structure"),
                hint=hint)
    elif flying and not free and not (m == "trim" and axes):      # general trim: any rigid-body equation (roll, ...)
        rep.add("CFG-ROUTE-003", Severity.ERROR,
                f"{m}/{md} needs a free-flying model: structure demo_aircraft, or a free-free modal model "
                f"with rigid_body_axes plunge, pitch" + (" (trim static: any of plunge, pitch, roll, yaw, lateral)."
                                                        if m == "trim" else "."),
                field_name="rigid_body_axes" if vals.get("structure") in FREE_FREE_IMPORTS else "structure",
                location=pc.location("rigid_body_axes" if "rigid_body_axes" in pc.values else "structure"),
                hint="Free-free aircraft model (the rigid-body modes are in the model): set "
                     "rigid_body_axes plunge, pitch" + (" and rigid_modes true (Nastran SOL 103 of the free aircraft)."
                                                        if vals.get("structure") == "nastran" else ".")
                     + " A clamped (restrained) wing cannot be trimmed: use trim / mode control (control "
                     "effectiveness, reversal, deformed wing) or maneuver / mode abrupt or command (control input "
                     "response).")
    if m in ("trim", "maneuver") and md in ("control", "abrupt", "command") and not free \
            and not any(INDEXED_PATTERNS["control"][0].match(k) for k in pc.values) \
            and "aero_deck" not in pc.values and vals.get("structure") not in ("goland_ctrl",):   # aero_deck: AESURF
        rep.add("CFG-REQ-002", Severity.ERROR,
                f"{method_words(m, md)} needs a control surface, and the case has none.",
                field_name="control1", location=pc.location("structure"),
                hint=CONTROL_HINT)
    if m == "trim" and md == "control":
        eo = vals.get("effectiveness_output")
        if eo not in (None, *W.values("effectiveness_output")):
            rep.add("CFG-VALUE-001", Severity.ERROR, W.choice_message("effectiveness_output", eo),
                    field_name="effectiveness_output", location=pc.location("effectiveness_output"),
                    hint="effectiveness_output roll")
        elif eo == "roll" and vals.get("symmetry", "none") == "symmetric":
            rep.add("CFG-TRIM-006", Severity.WARNING,
                    f"{W.label('effectiveness_output')} is roll, but {W.label('symmetry')} is symmetric: the half "
                    "model is mirrored with the control deflected on both sides, so there is no roll and the "
                    "spanwise loading is that of a symmetric flap, not of an aileron. The roll effectiveness and the "
                    "reversal speed of this run would not describe the aileron. Mirror the half model with opposite "
                    "deflection on the two sides (antisymmetric), or measure the effectiveness on lift.",
                    field_name="symmetry", location=pc.location("symmetry") if "symmetry" in pc.values
                    else pc.location("effectiveness_output"), hint="symmetry antisymmetric")
    if m == "maneuver" and md == "command" and "command_table" in pc.values:      # not given: CFG-REQ-001
        ct = vals.get("command_table")
        ct = ct if isinstance(ct, list) else ([] if ct is None else [ct])
        if len(ct) < 2 or len(ct) % 2 or not all(_is_float(x) for x in ct):
            rep.add("CFG-VALUE-005", Severity.ERROR, "mode command needs command_table t1, deg1, t2, deg2, ... or commandN rows",
                    field_name="command_table", location=pc.location("command_table"))
    act = vals.get("actuator")
    if act not in (None, "none"):
        act = act if isinstance(act, list) else [act]
        if len(act) != 3 or not all(_is_float(x) and float(x) > 0 for x in act):
            rep.add("CFG-VALUE-005", Severity.ERROR, "actuator needs three positive values a0, a1, a2.",
                    field_name="actuator", location=pc.location("actuator"))


def _export_rules(pc, vals, rep):
    """Key ``export``: unknown formats are errors, formats the route has nothing for are warnings."""
    if not vals.get("export"):
        return
    from ..io.export import check_export
    for code, sev, msg in check_export(vals["export"], str(vals.get("model", "")), vals.get("mode"),
                                       vals.get("structure")):
        rep.add(code, Severity.ERROR if sev == "error" else Severity.WARNING, msg, field_name="export",
                location=pc.location("export"))


# ----------------------------------------------------------------- range / plausibility rules
def _fnum(x):
    """float(x) for a finite real number (bool excluded), else None."""
    if isinstance(x, bool) or not isinstance(x, (int, float)):
        return None
    return float(x) if math.isfinite(x) else None


# key -> (test, what is required).  Keys a route does not know never reach here (unknown keys are reported
# by resolve); a key whose value is not a number is a CFG-TYPE-001 error, not a range error.
_RANGES = {
    "mach": (lambda x: x >= 0, "a Mach number >= 0"),
    "ncycles": (lambda x: x >= 1, ">= 1 (the last whole cycle is evaluated)"),
    "poisson": (lambda x: -1.0 < x < 0.5, "a Poisson ratio in (-1, 0.5): 0.5 makes an isotropic solid "
                "incompressible and the elasticity matrix singular, values outside are not positive definite"),
    "cd0": (lambda x: x >= 0, ">= 0 (a drag coefficient)"),
    "fg": (lambda x: 0 < x <= 1, "the CS-25 flight profile alleviation factor in (0, 1]"),
    "zmo": (lambda x: x > 0, "> 0 m (the maximum operating altitude)"),
    "gust_refine": (lambda x: 0 <= x <= 8, "0 .. 8 bisection rounds"),
    "actuator_frequency": (lambda x: x > 0, "> 0 Hz"),
    "actuator_damping": (lambda x: x >= 0, ">= 0 (a damping ratio)"),
    "freeplay_deg": (lambda x: x >= 0, ">= 0 (the half-gap)"),
    "inner_stiffness_ratio": (lambda x: x >= 0, ">= 0 (stiffness inside the gap / K_h)"),
    "turbulence_duration": (lambda x: x > 0, "> 0 s"),
    "turbulence_intensity": (lambda x: x >= 0, ">= 0 m/s"),
    "turbulence_length": (lambda x: x > 0, "> 0 m"),
    "turbulence_seed": (lambda x: x >= 0, ">= 0 (a random seed must not be negative)"),
    "weak_crossing_g": (lambda x: x >= 0, ">= 0"),
    "rigid_hz": (lambda x: x >= 0, ">= 0 Hz"),
    "design_speed": (lambda x: x > 0, "> 0 m/s"),
    "margin_factor": (lambda x: x > 0, "> 0 (typically 1.15)"),
    "span_stations": (lambda x: x >= 0, ">= 0 (0 = no load stations)"),
    "subcase": (lambda x: x >= 1, ">= 1 (a Nastran SUBCASE id)"),
    "spc_set": (lambda x: x >= 0, ">= 0 (an SPC set id of the deck; 0 = none)"),
    "plate_root_chord": (lambda x: x > 0, "> 0 m"),
    "plate_tip_chord": (lambda x: x > 0, "> 0 m (a zero tip chord collapses the tip elements)"),
    "piston_sides": (lambda x: x in (1, 2), "1 or 2"),
    "piston_order": (lambda x: x in (1, 2, 3), "1, 2 or 3"),
    "beam_sweep": (lambda x: -80 < x < 80, "between -80 and 80 deg"),
    **{k: (lambda x: x > 0, "> 0") for k in ("beam_span", "beam_chord", "beam_ei", "beam_gj", "beam_mass",
                                             "beam_inertia")},
    **{k: (lambda x: 0 <= x <= 1, "a fraction of the chord between 0 and 1") for k in ("beam_ea", "beam_cg")},
    "alpha": (lambda x: -90 < x < 90, "an angle between -90 and 90 deg"),
    "mesh_algorithm": (lambda x: x >= 1, ">= 1 (a gmsh Mesh.Algorithm number)"),
    **{k: (lambda x: x > 0, "> 0") for k in ("section_b", "section_mass", "section_total_mass", "section_r_alpha2",
                                             "section_r_beta2", "section_span")},
    "section_c": (lambda x: -1 < x < 1, "between -1 (leading edge) and 1 (trailing edge)"),
    # an uncoupled frequency of 0 is a free plunge / free pitch / floating flap (zero spring): a legitimate section
    **{k: (lambda x: x >= 0, ">= 0 Hz (0 = no spring: free plunge / pitch / floating flap)")
       for k in ("section_f_h", "section_f_alpha", "section_f_beta")},
    "tsd_gamma": (lambda x: x > 1, "> 1"),
    "tsd_far_growth": (lambda x: x > 1, "> 1 (a cell growth ratio)"),
    "tsd_far_cell": (lambda x: x >= 0, ">= 0 (root chords; 0 = no limit)"),
    "tsd_pml_frac": (lambda x: 0 < x < 1, "between zero and one"),
    "tsd_le_refine": (lambda x: x >= 1, ">= 1 (1 = equal cells)"),
    "tsd_transition": (lambda x: 0 < x < 1, "a fraction of the chord between 0 and 1"),
    "tsd_pml_sigma": (lambda x: x > 0, "> 0"),
    # sign and minimum counts only (value_rules holds the same kind of rule for the elements of a list)
    **{k: (lambda x: x > 0, "> 0") for k in ("store_mass", "rotor_sound_speed", "tsd_reynolds", "tsd_static_q",
                                             "tsd_reynolds_length", "tsd_tol", "tsd_x_up", "tsd_x_down",
                                             "tsd_y_out", "tsd_z_top", "aic_correction_min", "aic_correction_max")},
    **{k: (lambda x: x >= 0, ">= 0") for k in ("elastic_min_hz", "nonlinear_check_tol", "release_time",
                                               "required_gm_db", "required_pm_deg", "rfa_max_error", "qhh_mach")},
    **{k: (lambda x: x >= 2, ">= 2 (a grid needs at least two points)")
       for k in ("tsd_nx", "tsd_ny", "tsd_nz", "tsd_n_up", "tsd_n_down", "tsd_n_out")},
    **{k: (lambda x: x >= 1, ">= 1") for k in ("tsd_maxiter", "tsd_ptc_maxiter", "store_node", "aero_deck_trim")},
}
# panel / element / node counts: an explicit value below 1 used to be replaced by the default silently
_COUNTS = ("nchord", "nspan", "plate_nchord", "plate_nspan", "nelem")


def _range_rules(pc, vals, rep):
    """Generic ranges (_RANGES), counts >= 1, damping sign and size, velocity sweep start."""
    for k, (ok, what) in _RANGES.items():
        x = _fnum(vals.get(k)) if k in pc.values else None
        if x is not None and not ok(x):
            rep.add("CFG-RANGE-010", Severity.ERROR, f"{W.label(k)} {vals[k]!r} is out of range: it must be {what}.",
                    field_name=k, location=pc.location(k), hint=f"{k} <value>   # {what}")
    if vals.get("mode") == "matched_filter" and "turbulence_intensity" in pc.values \
            and _fnum(vals.get("turbulence_intensity")) == 0:
        rep.add("CFG-RANGE-010", Severity.ERROR, f"{W.label('turbulence_intensity')} is 0, so there is no gust to look "
                "for: it must be above 0.", field_name="turbulence_intensity",
                location=pc.location("turbulence_intensity"), hint="turbulence_intensity 15   # [m/s]")
    if "speed_of_sound" in pc.values and not ((_fnum(vals.get("speed_of_sound")) or 0) > 0):
        rep.add("CFG-RANGE-010", Severity.ERROR, "speed_of_sound must be positive", field_name="speed_of_sound")
    for k in _COUNTS:
        x = _fnum(vals.get(k)) if k in pc.values else None
        if x is not None and x < 1:
            rep.add("CFG-COUNT-001", Severity.ERROR, f"{W.label(k)} {vals[k]!r} is too small: give at least 1 (leave it empty for the default).",
                    field_name=k, location=pc.location(k), hint=f"{k} 1")
    z = _fnum(vals.get("damping")) if "damping" in pc.values else None
    if z is not None and z < 0 and vals.get("allow_negative_damping") is not True:
        spec = ROUTES.get(str(vals.get("model")))
        opt = spec is not None and "allow_negative_damping" in spec.known_keys
        rep.add("CFG-RANGE-011", Severity.ERROR,
                f"The damping ratio {z:g} is negative: a negative damping feeds energy into every mode and moves "
                "the flutter speed down.", field_name="damping", location=pc.location("damping"),
                hint="give damping >= 0 (e.g. 0.02 = 2 % critical)"
                     + ("; for a deliberate sensitivity study add: allow_negative_damping true" if opt else ""))
    elif z is not None and z > 0.2:
        rep.add("CFG-RANGE-011", Severity.WARNING,
                f"The damping ratio {z:g} is {z * 100:g} % of critical, and structural damping ratios are a few "
                "per cent. Did you enter a percentage (2 % is 0.02)?", field_name="damping", location=pc.location("damping"),
                promote_in_strict=True)
    vs = vals.get("velocities")
    model = vals.get("model")
    # whirl: V = 0 is hover and V < 0 axial descent (upward rotor axis); trim: the static sweep q = rho V^2 / 2
    # is defined at V = 0 (the rigid point). Every other route forms k = omega b / V or a lag b / V.
    if isinstance(vs, list) and len(vs) == 3 and all(_fnum(t) is not None for t in vs) and model != "whirl" \
            and (vs[0] < 0 if model == "trim" else vs[0] <= 0):
        rep.add("CFG-VALUE-004", Severity.ERROR, f"The speed sweep must start "
                f"{'at or above' if model == 'trim' else 'above'} 0 m/s (got {vs[0]:g}): "
                + ("the dynamic pressure needs a speed of at least 0." if model == "trim" else
                   "the reduced frequency is the frequency times the semi-chord divided by the speed, so "
                   "the speed must be positive."), field_name="velocities",
                location=pc.location("velocities"), hint="e.g. velocities 10, 300, 146")
    for k in ("velocities", "gust_gradients", "alphas"):
        x = vals.get(k)
        if isinstance(x, list) and len(x) == 3 and _fnum(x[2]) is not None and float(x[2]) != int(x[2]):
            rep.add("CFG-VALUE-004", Severity.ERROR, f"{W.label(k)}: the number of points ({x[2]:g}) must be a whole number.",
                    field_name=k, location=pc.location(k), hint=W.range_example(k))
    gg = vals.get("gust_gradients")
    if isinstance(gg, list) and len(gg) == 3 and _fnum(gg[0]) is not None and gg[0] <= 0:
        rep.add("CFG-VALUE-004", Severity.ERROR, "Gust gradients must be larger than 0 m.",
                field_name="gust_gradients", location=pc.location("gust_gradients"),
                hint=W.range_example("gust_gradients"))


def _clamp_plate_rules(pc, vals, rep):
    """clamp: axis + coordinate or none (it used to fall back to 'y, 0.0' silently); plate: flat corner points,
    clamp line on the mesh, thickness against the plate size."""
    s = str(vals.get("structure", "goland"))
    if s not in ("plate", "gmsh", "geometry", "stl"):
        return
    axes = ("x", "y") if s == "plate" else ("x", "y", "z")
    if s == "plate" and vals.get("plate_supports") not in (None, "none"):     # edge supports replace the clamp keys
        from ..structures.plate import parse_edge_supports
        try:
            parse_edge_supports(vals["plate_supports"])
        except ValueError as exc:
            rep.add("CFG-CLAMP-005", Severity.ERROR, f"plate_supports {pc.raw_values.get('plate_supports')!r}: {exc}.",
                    field_name="plate_supports", location=pc.location("plate_supports"),
                    hint="plate_supports all, simple   # or: root clamped, tip free, le free, te free")
        both = [k for k in ("clamp", "clamp_range", "clamp_spring") if k in pc.values]
        if both:
            rep.add("CFG-CLAMP-006", Severity.ERROR,
                    f"plate_supports gives the support of every plate edge; {', '.join(both)} cannot be used with it.",
                    field_name=both[0], location=pc.location(both[0]),
                    hint="Remove " + ", ".join(both) + "   # root clamped: plate_supports root clamped")
        vals = {k: x for k, x in vals.items() if k not in ("clamp_range", "clamp_spring")}
        vals["clamp"] = "none"
    c = vals.get("clamp", "y, 0.0")
    if isinstance(c, str) and c != "none":
        c = [float(p) if _is_float(p) else p for p in c.replace(",", " ").split() if p]
    clamp = None
    if s == "gmsh" and vals.get("clamp_group") not in (None, "none"):
        c = None                                    # clamp_group wins (see _gmsh_rules)
    elif c in (None, "none", False):
        c = None
    elif isinstance(c, list) and len(c) == 2 and str(c[0]).lower() in axes and _fnum(c[1]) is not None:
        clamp = (str(c[0]).lower(), float(c[1]))
    else:
        rep.add("CFG-CLAMP-001", Severity.ERROR,
                f"clamp {pc.raw_values.get('clamp', c)!r}: give the clamped "
                + ("line as axis, coordinate (the plate is clamped where that coordinate equals the value)"
                   if s == "plate" else "region as axis, coordinate (nodes with that coordinate <= the value "
                   "are clamped)") + f"; axis {' or '.join(axes)}"
                + (" (the plate lies in z = const)" if s == "plate" else "") + ", or none.",
                field_name="clamp", location=pc.location("clamp"), hint="clamp y, 0.0   # root at y = 0")
        return
    if s != "plate":
        return
    cr = vals.get("clamp_range")
    if cr not in (None, "none"):
        cr = [float(p) if _is_float(p) else p for p in cr.replace(",", " ").split() if p] if isinstance(cr, str) else cr
        if not (isinstance(cr, list) and len(cr) == 2 and all(_fnum(t) is not None for t in cr)
                and float(cr[0]) < float(cr[1])) or clamp is None:
            rep.add("CFG-CLAMP-003", Severity.ERROR,
                    f"clamp_range {pc.raw_values.get('clamp_range', cr)!r}: give two coordinates lo, hi (lo < hi) "
                    "along the clamp line, with a clamp line (not 'clamp none').",
                    field_name="clamp_range", location=pc.location("clamp_range"),
                    hint="clamp_range 0.05, 0.20   # clamp only this part of the root line")
    ks = vals.get("clamp_spring")
    if ks not in (None, "none") and (_fnum(ks) is None or float(ks) < 0 or clamp is None):
        rep.add("CFG-CLAMP-004", Severity.ERROR,
                f"clamp_spring {ks!r}: give a rotational stiffness >= 0 in N m/rad per metre of clamp line, with a "
                "clamp line (not 'clamp none').", field_name="clamp_spring", location=pc.location("clamp_spring"),
                hint="clamp_spring 500   # N m/rad per m; unset = rigid clamp, 0 = hinge")
    rle = vals.get("plate_root_le", [0.0, 0.0, 0.0])
    tle = vals.get("plate_tip_le", [0.2, 1.0, 0.0])
    rc, tc = _fnum(vals.get("plate_root_chord", 0.5)), _fnum(vals.get("plate_tip_chord", 0.3))
    if not (isinstance(rle, list) and isinstance(tle, list) and all(_fnum(t) is not None for t in rle + tle)
            and rc and tc and rc > 0 and tc > 0):
        return
    zr = float(rle[2]) if len(rle) > 2 else 0.0
    zt = float(tle[2]) if len(tle) > 2 else 0.0
    if len(rle) > 1 and len(tle) > 1 and float(tle[1]) <= float(rle[1]):
        rep.add("CFG-PLATE-003", Severity.ERROR,
                f"{W.label('plate_tip_le')} has y = {float(tle[1]):g}, not greater than y = {float(rle[1]):g} of "
                f"{W.label('plate_root_le')}: the plate runs from the root to a larger y.",
                field_name="plate_tip_le", location=pc.location("plate_tip_le") or pc.location("plate_root_le"),
                hint="plate_tip_le 0.35, 1.0, 0.0   # x, y, z")
        return
    size = max(abs(float(tle[1]) - float(rle[1])), rc, tc)
    if abs(zr - zt) > 1e-6 * size:
        rep.add("CFG-PLATE-001", Severity.ERROR,
                f"{W.label('plate_root_le')} has z = {zr:g} and {W.label('plate_tip_le')} has z = {zt:g}: the "
                "MITC4 plate is flat (z = const) and would silently drop the dihedral.",
                field_name="plate_tip_le", location=pc.location("plate_tip_le") or pc.location("plate_root_le"),
                hint="plate_tip_le 0.35, 1.0, 0.0   # same z as plate_root_le; an inclined or curved plate is a shell FE: "
                     "structure gmsh, or structure geometry (or stl) with fe_type shell")
        return
    h = _fnum(vals.get("thickness", 0.002))
    if h and h > 0:
        ah = size / h
        if ah >= 1e4 or ah < 5:
            rep.add("CFG-PLATE-002", Severity.WARNING,
                    f"thickness {h:g} m on a plate of size {size:g} m is a/h = {ah:.3g}: "
                    + ("so thin that the bending stiffness (~ h^3) is lost against the stiffer terms of the "
                       "element in double precision and the modes come out wrong (0 Hz)" if ah >= 1e4 else
                       "thicker than plate theory covers")
                    + ". Check the unit: thickness is in metres (2 mm = 0.002).", field_name="thickness",
                    location=pc.location("thickness"), promote_in_strict=True)
    if clamp is not None:
        try:
            import numpy as np
            from ..structures.plate import plate_mesh_trapezoid
            nc_, ns_ = int(vals.get("plate_nchord", 8)), int(vals.get("plate_nspan", 12))
            if nc_ < 1 or ns_ < 1:
                return
            nodes, _ = plate_mesh_trapezoid(rle, rc, tle, tc, nc_, ns_)
        except Exception:                           # malformed plate keys are reported by their own rules
            return
        ax = "xy".index(clamp[0])
        co = nodes[:, ax]
        size_m = max(float(np.ptp(nodes[:, 0])), float(np.ptp(nodes[:, 1])), 1e-12)
        if not np.any(np.abs(co - clamp[1]) < 1e-6 * size_m):
            lines = np.unique(np.round(co, 9))
            shown = ", ".join(f"{u:g}" for u in lines[:8]) + (" ..." if lines.size > 8 else "")
            rep.add("CFG-CLAMP-002", Severity.ERROR,
                    f"clamp {clamp[0]}, {clamp[1]:g}: no plate FE node lies on the line {clamp[0]} = {clamp[1]:g} "
                    f"(the mesh spans {clamp[0]} = {co.min():g} .. {co.max():g}; node lines at {shown}).",
                    field_name="clamp", location=pc.location("clamp"),
                    hint=f"clamp {clamp[0]}, <one of the node coordinates above>, or clamp none")


def _surface_rules(pc, vals, rep):
    """surfaceN / controlN geometry: chords and span, box counts, duplicate names, coincident surfaces,
    control hinge and span fractions."""
    seen, geo = {}, {}
    for key, val in vals.items():
        if not INDEXED_PATTERNS["surface"][0].match(key) or not isinstance(val, list) or len(val) < 9:
            continue
        nums = [_fnum(x) for x in val[1:9]]
        if any(x is None for x in nums):
            rep.add("CFG-SURF-001", Severity.ERROR, f"{key}: fields 2-9 (leading-edge points and chords) must be "
                    "numbers.", field_name=key, location=pc.location(key), hint=INDEXED_PATTERNS["surface"][1])
            continue
        name = str(val[0])
        if name in seen:
            rep.add("CFG-SURF-002", Severity.ERROR, f"{key}: surface name {name!r} is already used by {seen[name]}; "
                    "controls, splines and loads find surfaces by name.", field_name=key,
                    location=pc.location(key), hint="give each surfaceN its own name")
        seen.setdefault(name, key)
        rx_, ry_, rz_, rc, tx_, ty_, tz_, tc = nums
        span = math.hypot(ty_ - ry_, tz_ - rz_)
        if rc < 0 or tc < 0 or rc + tc <= 0 or span <= 1e-9 * max(rc, tc, 1.0):
            what = ("a chord is negative" if rc < 0 or tc < 0 else "both chords are 0" if rc + tc <= 0
                    else "root and tip leading edge have the same y and z (zero span)")
            rep.add("CFG-SURF-001", Severity.ERROR, f"{key}: zero-area surface ({what}).", field_name=key,
                    location=pc.location(key), hint=INDEXED_PATTERNS["surface"][1])
        for i, fld in ((9, "nchord"), (10, "nspan")):
            if len(val) > i:
                x = _fnum(val[i])
                if x is None or x < 1 or x != int(x):
                    rep.add("CFG-SURF-001", Severity.ERROR, f"{key}: {fld} {val[i]!r} must be a whole number >= 1.",
                            field_name=key, location=pc.location(key))
        g = tuple(round(x, 9) for x in nums)
        if g in geo:
            rep.add("CFG-SURF-003", Severity.ERROR, f"{key} has the same leading edges and chords as {geo[g]}: "
                    "the two surfaces lie on top of each other (doubled lift, singular influence matrix).",
                    field_name=key, location=pc.location(key))
        geo.setdefault(g, key)
    for key, val in vals.items():
        if not INDEXED_PATTERNS["control"][0].match(key) or not isinstance(val, list) or len(val) < 5:
            continue
        h, e0, e1 = (_fnum(x) for x in val[2:5])
        bad = []
        if h is None or not 0.0 <= h < 1.0:
            bad.append(f"hinge {val[2]!r} must be a chord fraction in [0, 1) (0 = all-moving surface)")
        if e0 is None or e1 is None or not (0.0 <= e0 <= 1.0 and 0.0 <= e1 <= 1.0):
            bad.append(f"the inner and outer span ends {val[3]!r}, {val[4]!r} must be span fractions in [0, 1]")
        elif e0 >= e1:
            bad.append(f"the inner span end {e0:g} must be below the outer span end {e1:g}")
        if bad:
            rep.add("CFG-CTRL-001", Severity.ERROR, f"{W.label(key)}: " + "; ".join(bad) + ".", field_name=key,
                    location=pc.location(key), hint=INDEXED_PATTERNS["control"][1])


def _bref_rules(pc, vals, rep):
    """bref against MAC / 2 of the surfaceN planform (only when both are given)."""
    b = _fnum(vals.get("bref")) if "bref" in pc.values else None
    if not b or b <= 0 or not any(INDEXED_PATTERNS["surface"][0].match(k) for k in vals):
        return
    try:
        from .builder import auto_bref, surfaces_from_values
        b0 = float(auto_bref(surfaces_from_values(vals))[0])
    except Exception:                               # malformed surfaces are reported by their own rules
        return
    if b0 > 0 and not 0.45 <= b / b0 <= 1.9:
        rep.add("CFG-REF-001", Severity.WARNING,
                f"bref {b:g} m is {b / b0:.3g} times MAC / 2 = {b0:.4g} m of the surfaces. bref is the reference "
                "SEMI-chord: it scales k = omega b / V (and with it the GAF table range and the flutter frequency "
                "match).", field_name="bref", location=pc.location("bref"), promote_in_strict=True,
                hint=f"bref {b0:.4g}   # MAC / 2; a full chord or a length in another unit gives a wrong k")


from .numerics_rules import numerics_rules as _numerics_rules  # noqa: E402 - k_list / DLM box mesh (CFG-KLIST, CFG-MESH)


def _time_steps_rule(pc, vals, rep):
    """CFG-VALUE-010: a time step so short that the record of the whole simulation does not fit in memory."""
    te, dt = vals.get("t_end"), vals.get("dt")
    if str(vals.get("model")) == "freeplay" or not (_is_float(te) and _is_float(dt)) or float(te) <= 0 or float(dt) <= 0:
        return                                      # freeplay: CFG-NL-016, with the times of its built-in models
    from ..nonlinear import MAX_TIME_STEPS, time_grid_problem
    if float(te) / float(dt) > MAX_TIME_STEPS:
        rep.add("CFG-VALUE-010", Severity.ERROR, time_grid_problem(te, dt)[1], field_name="dt",
                location=pc.location("dt") or pc.location("t_end"), hint=f"dt {float(te) / 1e4:.3g}")


def _thickness_rules(pc, vals, rep):
    """Section thickness of the supersonic methods (thickness_section / thickness_sectionN): section specs,
    surface names, and the methods that read them (zona7, piston order 3)."""
    rx = re.compile(r"^thickness_section(\d+)$")
    idx = [k for k in vals if rx.match(k)]
    keys = (["thickness_section"] if "thickness_section" in vals else []) + idx
    am = str(vals.get("aero_method", "auto")).lower()
    if reads_zona7(vals):
        am = "zona7"                   # aero_method auto above M 1 is zona7 (auto_aero.auto_method_for_mach)
    if not keys:
        given = [k for k in ("thickness_alpha", "thickness_sweep") if k in pc.values]
        if given and am == "zona7":
            rep.add("CFG-THICK-007", Severity.WARNING, f"{', '.join(given)}: no thickness_section / "
                    "thickness_sectionN, so zona7 has no section thickness factor and ignores "
                    f"{'it' if len(given) == 1 else 'them'}.", field_name=given[0], location=pc.location(given[0]),
                    hint="thickness_section bevel, 0.0198, 0.125   # or remove the line", promote_in_strict=True)
        return
    from ..aero.section_thickness import section, split_tip
    surfaces = [str((v if isinstance(v, list) else [v])[0]) for k, v in vals.items()
                if INDEXED_PATTERNS["surface"][0].match(k)]
    thick, seen = False, {}
    from ..aero.sections import from_deck
    if from_deck(vals.get("thickness_section")):
        keys, thick = idx, True
        if not _deck_has_sections(pc, vals):
            rep.add("CFG-THICK-008", Severity.ERROR, f"{W.label('thickness_section')}: the word deck takes the thickness "
                    f"from {W.label('aero_deck')}: {_NO_FOIL}", field_name="thickness_section",
                    location=pc.location("thickness_section"),
                    hint="thickness_section naca0004   # or the ZAERO deck with the PAFOIL7 cards in aero_deck")
    for k in keys:
        lst = vals[k] if isinstance(vals[k], list) else [vals[k]]
        try:
            if k == "thickness_section":
                specs = [lst]
            else:
                name = str(lst[0])
                if surfaces and name not in surfaces:
                    raise ValueError(f"surface {name!r} is not defined; surfaces: {', '.join(surfaces)}")
                if name in seen:
                    raise ValueError(f"repeats surface {name!r} (also {seen[name]})")
                seen[name] = k
                specs = split_tip(lst[1:])
            for s in specs:
                thick |= section(s, pc.base_dir) is not None
        except (ValueError, IndexError, OSError) as e:
            rep.add("CFG-THICK-001", Severity.ERROR, f"{k}: {e}", field_name=k, location=pc.location(k),
                    hint=INDEXED_PATTERNS["thickness_section"][1] if k in idx else
                    "flat | nacaMPXX | naca65a004 | biconvex, T | wedge, T [, xm] | bevel, T, Lf [, La] | file | deck")
    keys = keys if "thickness_section" not in vals or "thickness_section" in keys else ["thickness_section"] + idx
    if idx and am not in ("zona7", "piston"):
        rep.add("CFG-THICK-002", Severity.WARNING, f"{idx[0]}: the section thickness is read only by aero_method "
                f"zona7 and piston (piston_order 3); aero_method {am} ignores it.", field_name=idx[0],
                location=pc.location(idx[0]), promote_in_strict=True)
    if thick and am == "piston" and not _piston_order_3(pc, vals):
        rep.add("CFG-THICK-003", Severity.WARNING, f"{keys[0]}: piston_order {vals.get('piston_order', 2)} ignores "
                "the section thickness (piston_order 3 reads it).", field_name=keys[0],
                location=pc.location(keys[0]), hint="piston_order 3", promote_in_strict=True)
    if thick and am == "piston" and (vals.get("structure") == "demo_aircraft" or (
            vals.get("structure") == "legacy" and not any(k.startswith("surface") and k[7:].isdigit() for k in vals))):
        rep.add("CFG-THICK-006", Severity.WARNING, f"{keys[0]}: the fixed demo_aircraft / legacy aero mesh carries "
                "no section thickness; piston theory runs without it (thickness is put on the boxes of surfaceN or "
                "of a structure planform).", field_name=keys[0], location=pc.location(keys[0]),
                hint="give surface1 ... or remove the thickness lines", promote_in_strict=True)
    a = vals.get("thickness_alpha", 0.0)
    if _is_float(a) and abs(float(a)) > 10.0:
        rep.add("CFG-THICK-004", Severity.WARNING, f"thickness_alpha {a} deg: the third-order thickness term is a "
                "small-angle series (attached shock); beyond about 10 deg it is outside its range.",
                field_name="thickness_alpha", location=pc.location("thickness_alpha"), promote_in_strict=True)


def _piston_order_3(pc, vals) -> bool:
    """Third-order piston theory: ``piston_order 3``, or the CAERO5 cards of ``aero_deck`` (which set it when the key
    is not given, ``nastran_supersonic.prepare_piston``)."""
    if "piston_order" not in pc.values and vals.get("aero_deck") and vals.get("piston_sides") != 1:
        return "CAERO5" in (_deck_info(pc, vals, "aero_deck").get("cards") or {})
    return str(vals.get("piston_order", 2)).strip() in ("3", "3.0")


def _piston_coefficient_rules(pc, vals, rep):
    """piston_coefficients is read by piston_order 3 only."""
    if vals.get("piston_sides")==1 and vals.get("piston_order")==3:
        rep.add("CFG-THICK-006", Severity.ERROR, "A single exposed face requires piston_order 1 or 2.",
                field_name="piston_sides", location=pc.location("piston_sides"))
    if "piston_coefficients" not in vals or str(vals.get("aero_method", "auto")).lower() != "piston":
        return
    if not _piston_order_3(pc, vals):
        rep.add("CFG-THICK-005", Severity.WARNING, f"piston_coefficients {vals['piston_coefficients']}: piston_order "
                f"{vals.get('piston_order', 2)} ignores it (piston_order 3 reads it).", field_name="piston_coefficients",
                location=pc.location("piston_coefficients"), hint="piston_order 3", promote_in_strict=True)


# routes / modes whose solution aero_method strip can supply: they read the GAF table Q(k), and for loads the box
# pressures that carry the section loads (flaap.aero.strip.strip_pressure_bases)
STRIP_ROUTES = {"flutter": None, "trim": None, "gust": None, "transient": None, "ase": None, "maneuver": None,
                "freeplay": None}


def _strip_rules(pc, vals, rep):
    """aero_method strip: flutter, static aeroelasticity and the response routes (CFG-STRIP-001)."""
    if str(vals.get("aero_method", "")).lower() != "strip":
        return
    model, mode = str(vals.get("model")), str(vals.get("mode", ""))
    if model not in STRIP_ROUTES or (STRIP_ROUTES[model] is not None and mode not in STRIP_ROUTES[model]):
        rep.add("CFG-STRIP-001", Severity.ERROR, "aero_method strip (strip theory) is available for flutter, "
                f"trim, gust, transient, ase, maneuver and freeplay, not for model {model} mode {mode}.",
                field_name="aero_method", location=pc.location("aero_method"), hint="aero_method dlm")


COMMON_VALIDATORS = (
    _needs_demo,
    _export_rules,
    _choice("symmetry"),
    _choice("struct_mirror"),
    _transform_rules,
    _choice("spline"),
    _choice("spline_scope"),
    _choice("spline_parts"),
    _choice("align_wakes"),
    _choice("mode_symmetry"),
    _choice("aero_method"),
    _choice("thickness_sweep"),
    _thickness_rules,
    _choice("piston_coefficients"),
    _piston_coefficient_rules,
    _choice("strip_theodorsen"),
    _strip_rules,
    _choice("gust_shape"),   # uvlm: sharp | 1-cos (gust_spec)
    _choice("material"),
    _choice("fe_type"),
    _choice("element"),
    _choice("mesh_order"),
    _choice("mesh_dim"),
    _choice("nonlinearity"),
    _positive(("nmodes", "kmax", "nk", "bref", "density", "velocity", "nlag", "thickness", "young",
               "material_density", "mesh_size", "length_scale", "mass_scale", "t_end", "dt", "machbox_nx",
               "wake_chords", "spline_tol", "spline_nodes", "reduced_frequency", "ncycles", "gust_length",
               "body_n_axial", "body_n_circ",
               "wake_length", "chord_steps")),
    _range3(("velocities", "gust_gradients", "alphas")),
    _structure_rules, _indexed_rules, _symmetry_rules, _flight_rules, _tsd_rules, _jig_rules,
    _range_rules, _clamp_plate_rules, _surface_rules, _bref_rules, _numerics_rules, _uvlm_mesh_rules,
)
from .aero_db_spec import aero_db_rules as _aero_db_rules  # noqa: E402
COMMON_VALIDATORS = COMMON_VALIDATORS + (_aero_db_rules, _time_steps_rule)
from .measured_spec import measured_rules as _measured_rules  # noqa: E402 - CFG-AERODB-021..024 (aero_derivativeN)
COMMON_VALIDATORS = COMMON_VALIDATORS + (_measured_rules,)
from .spline_spec import spline_rules as _spline_rules  # noqa: E402 - CFG-SPLINE-00x (non-coplanar surfaces)
COMMON_VALIDATORS = COMMON_VALIDATORS + (_spline_rules,)
from .node_rules import node_rules as _node_rules  # noqa: E402 - CFG-NODE-001 (node ids the model does not have)
COMMON_VALIDATORS = COMMON_VALIDATORS + (_node_rules,)
from .aero_geometry_spec import geometry_rules as _geometry_rules  # noqa: E402 - CFG-GEOM-00x, body tables
COMMON_VALIDATORS = COMMON_VALIDATORS + (_geometry_rules,)
from .nonlinear_spec import NL_RESPONSE_KEYS, response_rules as _response_rules  # noqa: E402 - nonlinearN in time responses
COMMON_VALIDATORS = COMMON_VALIDATORS + (_response_rules,)

ROUTES: dict[str, RouteSpec] = {}


def _route(name, description, modes, groups, defaults=None, required=None, validators=(), base=None,
           structures=STRUCTURES, mode_keys=None, essential=None):
    base = BASE_DEFAULTS if base is None else base
    ROUTES[name] = RouteSpec(name, description, modes, groups, {**base, **(defaults or {})},
                             required or {}, (_choice("structure", structures),) + COMMON_VALIDATORS
                             + tuple(validators), tuple(structures), dict(mode_keys or {}), dict(essential or {}))


def _trim_loads_rules(pc, vals, rep):
    if vals.get("mode") != "loads":
        return
    L = W.label
    if "lift_mass" not in pc.values and "alpha" not in pc.values:
        rep.add("CFG-REQ-002", Severity.ERROR, f"{L('lift_mass')} is required for a clamped model unless "
                f"{L('alpha')} is set: the load case needs the lift to carry (n_z g times that mass) or a fixed "
                "incidence.", field_name="lift_mass",
                hint="lift_mass 1200   # kg; on a symmetric half model this is half the aircraft mass "
                     "(or alpha 2.0 for a fixed incidence in deg)")
    elif "lift_mass" in pc.values and "alpha" in pc.values:
        rep.add("CFG-VALUE-005", Severity.ERROR, f"Give the {L('lift_mass').lower()} or the {L('alpha').lower()}, "
                "not both: one sets the lift to carry, the other sets the incidence.",
                field_name="alpha", location=pc.location("alpha"),
                hint="Remove one of the two.")
    elif "lift_mass" in pc.values and not (_is_float(vals.get("lift_mass")) and float(vals["lift_mass"]) > 0):
        rep.add("CFG-VALUE-001", Severity.ERROR, f"{L('lift_mass')} must be a positive mass [kg].",
                field_name="lift_mass", location=pc.location("lift_mass"), hint="lift_mass 1200")
    if vals.get("structure") in ("demo_aircraft", "legacy"):
        rep.add("CFG-ROUTE-003", Severity.ERROR, "trim/loads needs a structural node set splined to the aero mesh "
                "(modal-file structure, plate, goland, gmsh, ...), not demo_aircraft / legacy.",
                field_name="structure", location=pc.location("structure"))
    if _body_axes(vals):
        rep.add("CFG-ROUTE-003", Severity.ERROR, "trim/loads is the load case of a restrained (clamped) wing; "
                "rigid_body_axes makes a free aircraft (use trim / mode static).", field_name="rigid_body_axes",
                location=pc.location("rigid_body_axes"))


_TRIM_STATES = {"symmetric": ("alpha", "pitch_rate"), "antisymmetric": ("beta", "roll_rate", "yaw_rate")}
_TRIM_ACCEL = {"ny": "lateral", "nx": "surge", "roll_accel": "roll", "pitch_accel": "pitch", "yaw_accel": "yaw"}


@lru_cache(maxsize=8)
def _trim_cards_cached(path: str, mtime: float, ls: float, ms: float, V, path_eq: bool) -> tuple:
    from ..io.nastran_aero import read_aero_deck, trim_equivalents
    deck = read_aero_deck(path)
    return tuple((int(t["trim"]), dict(t["keys"]), tuple(t.get("unmapped") or ()))
                 for t in trim_equivalents(deck, ls, ms, velocity=V, path=path_eq))


def deck_trim_cards(vals, path) -> list | None:
    """The TRIM cards of the aero deck ``path`` as the run reads them (flaap.io.nastran_aero.trim_equivalents):
    ``[(id, keys, unmapped)]`` (keys with ``mach`` and ``q_pa``), None when the deck cannot be read here (its own
    diagnostics or the run report that).  Cached on the file's time stamp."""
    from .measured_spec import path_equation
    try:
        p = Path(str(path))
        V = vals.get("velocity")
        return list(_trim_cards_cached(str(p), p.stat().st_mtime, float(vals.get("length_scale", 1.0) or 1.0),
                                       float(vals.get("mass_scale", 1.0) or 1.0),
                                       float(V) if _is_float(V) else None, bool(path_equation(vals))))
    except Exception:                                   # noqa: BLE001 - the build reports an unreadable deck
        return None


def trim_card_conditions(t_keys: dict, vals: dict) -> list[str]:
    """The ways the flight condition of a TRIM card (Mach, q) differs from the config's: one sentence each.  The run
    solves at the config's velocity, density and Mach number (trim_routes._deck_trim)."""
    out = []
    mach = vals.get("mach")
    if "mach" in t_keys and _is_float(mach) and abs(float(t_keys["mach"]) - float(mach)) > 1e-6:
        out.append(f"Mach {float(t_keys['mach']):g} (the case has {float(mach):g})")
    V = vals.get("velocity")
    if "q_pa" in t_keys and _is_float(V):
        try:
            from .builder import density
            q = 0.5 * density(vals) * float(V) ** 2
        except Exception:                               # noqa: BLE001 - an altitude out of the atmosphere table
            q = None
        qc = float(t_keys["q_pa"])
        if q is not None and abs(qc - q) > 1e-3 * max(qc, 1e-12):
            out.append(f"q {qc:.6g} Pa (the case's velocity and density give {q:.6g} Pa)")
    return out


def _deck_trim_rules(pc, vals, rep, path):
    """aero_deck_trim: the TRIM card exists in the deck (CFG-TRIM-017), and its Mach number and dynamic pressure are
    those of the case (CFG-TRIM-018: the run solves at the case's, so a different card value is said before it)."""
    tid = vals.get("aero_deck_trim")
    if not _is_float(tid):
        return                                          # the type check reports text in the field
    cards = deck_trim_cards(vals, path)
    if cards is None:
        return
    loc = pc.location("aero_deck_trim")
    ids = [c[0] for c in cards]
    name = Path(str(path)).name
    t = next((c for c in cards if c[0] == int(float(tid))), None)
    if t is None:
        rep.add("CFG-TRIM-017", Severity.ERROR,
                f"{name} has no TRIM card {int(float(tid))}; " + (f"its TRIM cards are {', '.join(map(str, ids))}."
                                                                   if ids else "it has no TRIM card."),
                field_name="aero_deck_trim", location=loc,
                hint=f"aero_deck_trim {ids[0]}" if ids else "remove the aero_deck_trim line")
        return
    if vals.get("mode") != "static":                    # mode derivatives takes the card's variables only
        return
    diff = trim_card_conditions(t[1], vals)
    if diff:
        fix = [f"mach {float(t[1]['mach']):g}"] if diff[0].startswith("Mach") else []
        if diff[-1].startswith("q "):
            from .builder import density
            fix.append(f"velocity {math.sqrt(2.0 * float(t[1]['q_pa']) / density(vals)):.6g}   # q "
                       f"{float(t[1]['q_pa']):.6g} Pa at the case's density")
        rep.add("CFG-TRIM-018", Severity.WARNING,
                f"TRIM card {t[0]} of {name} is for {' and '.join(diff)}; the trim is solved at the case's velocity, "
                "density and Mach number.", field_name="aero_deck_trim", location=loc, hint="\n".join(fix) or None)


def _aero_deck_rules(pc, vals, rep):
    """aero_deck: a Nastran deck structure (the spline SET1 grids are its GRIDs); surfaceN, the spline keys,
    symmetry and the structure moves are replaced or not allowed."""
    if "aero_deck" not in pc.values:
        return
    loc = pc.location("aero_deck")
    if vals.get("structure") != "nastran":
        rep.add("CFG-VALUE-001", Severity.ERROR, "aero_deck needs structure nastran with the bulk / run deck "
                "(.bdf / .dat / .nas) or the .f06 of its eigenvalue run as structure_file: the SET1 grids of its "
                "splines are the deck's GRIDs.", field_name="aero_deck", location=loc)
    for k in ("struct_mirror", "struct_rotate", "struct_translate"):
        if k in pc.values:
            rep.add("CFG-CONFLICT-001", Severity.ERROR, f"{k} moves the structure away from the aero panels of "
                    "aero_deck.", field_name=k, location=pc.location(k))
    info = _deck_info(pc, vals, "aero_deck")
    if info and vals.get("model") != "modal" and not any(c.startswith("CAERO") for c in info.get("cards") or {}):
        from ..io.nastran_fe import scan_card_names
        gone = scan_card_names(info["file"])[2]
        name = Path(info["file"]).name
        rep.add("CFG-NASTRAN-007", Severity.ERROR, f"{name}: INCLUDE file(s) not found: {', '.join(gone)}." if gone else
                f"{name} has no aerodynamic panels (CAERO cards), so it is not an aero deck.", field_name="aero_deck",
                location=loc, hint=None if gone else "aero_deck wing_aero.bdf   # the deck with the CAERO1 / CAERO7 cards")
        return
    zaero = bool(info.get("zaero"))
    # a half model (AEROZ XZSYM, AERO / AEROS SYMXZ): the config may choose symmetric or antisymmetric motion
    choice = zaero or (info.get("half") and vals.get("symmetry") in ("symmetric", "antisymmetric"))
    if vals.get("model") == "trim" and vals.get("mode") in ("static", "derivatives") \
            and vals.get("aero_deck_trim") not in (None, "", "none") and info:
        _deck_trim_rules(pc, vals, rep, info["file"])
    used = [k for k in pc.values if INDEXED_PATTERNS["surface"][0].match(k) or k in _SPLINE_KEYS
            or k in (("align_controls", "align_wakes") if choice else ("symmetry", "align_controls", "align_wakes"))]
    if used:
        rep.add("CFG-CONFLICT-002", Severity.WARNING, f"{', '.join(sorted(used))}: not used with aero_deck (the "
                + ("deck's CAERO7 panels and spline cards define the aero model)." if zaero else
                   "deck's CAERO panels, SPLINE1 .. SPLINE7 cards and AERO / AEROS SYMXZ define the aero "
                   "model)."),
                field_name=used[0], location=pc.location(used[0]))


def _trim_general_rules(pc, vals, rep):
    """trim static: shapes of trim_fixed / control_limits / trim_weights / trim_load_weights, the rigid-body
    equation each load factor or acceleration needs, and the trim variables the symmetry allows."""
    if vals.get("mode") not in ("static", "survey"):
        return

    def lst(key):
        x = vals.get(key)
        if x is None or (isinstance(x, str) and x.strip().lower() in ("", "none")):
            return []
        return list(x) if isinstance(x, (list, tuple)) else [x]

    for key, n, what in (("trim_fixed", 2, "pairs: variable, value, ... (deg, deg/s)"),
                         ("control_limits", 3, "triples: variable, min, max, ... (deg, deg/s)"),
                         ("trim_weights", 2, "pairs: variable, weight, ..."),
                         ("trim_load_weights", 2, "pairs: load, scale, ... (e.g. root.Mx, 1e4)")):
        x = lst(key)
        groups = [x[i:i + n] for i in range(0, len(x), n)]
        if len(x) % n or not all(_is_float(y) for g in groups for y in g[1:]):
            rep.add("CFG-VALUE-005", Severity.ERROR, f"{key} needs {what}; got {', '.join(map(str, x))}.",
                    field_name=key, location=pc.location(key))
            continue
        for g in groups:
            bad = None
            if key == "control_limits" and float(g[1]) > float(g[2]):
                bad = f"control_limits {g[0]}: min {g[1]} is above max {g[2]}."
            elif key == "trim_weights" and float(g[1]) < 0:
                bad = f"trim_weights {g[0]}: the weight must be >= 0."
            elif key == "trim_load_weights" and float(g[1]) <= 0:
                bad = (f"trim_load_weights {g[0]}: the scale must be > 0 (a load equal to the scale counts like "
                       f"1 deg of a control with weight 1).")
            if bad:
                rep.add("CFG-VALUE-001", Severity.ERROR, bad, field_name=key, location=pc.location(key))
    objective_rules(pc, vals, rep)
    drag_rules(pc, vals, rep)
    axes = set(_body_axes(vals)) or ({"plunge", "pitch"} if vals.get("structure") == "demo_aircraft" else set())
    for key, mode in _TRIM_ACCEL.items():
        if key in pc.values and mode not in axes:
            rep.add("CFG-ROUTE-003", Severity.ERROR,
                    f"{key} needs the {mode} rigid-body equation, which this model does not have.",
                    field_name=key, location=pc.location(key),
                    hint=f"Add {mode} to rigid_body_axes (free-free modal model), or remove {key}.")
    sym = vals.get("symmetry", "none")
    if sym in _TRIM_STATES:
        fx = lst("trim_fixed")
        for key, names in (("trim_free", lst("trim_free")), ("trim_fixed", fx[::2] if len(fx) % 2 == 0 else [])):
            off = [str(nm) for nm in names if any(str(nm) in s for s in _TRIM_STATES.values())
                   and str(nm) not in _TRIM_STATES[sym]]
            if off:
                rep.add("CFG-VALUE-001", Severity.ERROR,
                        f"{key}: {', '.join(off)} not available with symmetry {sym}.",
                        field_name=key, location=pc.location(key),
                        hint="A symmetric half model has angle of attack and pitch rate, an antisymmetric one sideslip, roll "
                             "rate and yaw rate; a full-span model has all of them.")


def _only(modes, *keys):
    """mode_keys entries: every key used by the given modes only."""
    return {k: tuple(modes) for k in keys}


_ELASTICA_ORDER = ("elastica_ei", "elastica_gj", "elastica_ea", "elastica_alpha_cl", "elastica_polar", "elastica_mass",
                   "elastica_inertia", "elastica_duration", "elastica_steps", "elastica_damping", "elastica_lag")
_ELASTICA_EXAMPLE = {k: f"{k} {v}" for k, v in {
    "velocity": "20", "elastica_ei": "2e4", "elastica_gj": "1e4", "elastica_ea": "0.35", "elastica_mass": "0.75",
    "elastica_inertia": "0.1", "elastica_duration": "2.0", "elastica_steps": "100", "elastica_damping": "0",
    "elastica_lag": "0.01", "elastica_polar": "-1, -0.9, 0, 0, 1, 0.9",
    "elastica_alpha_cl": "-10, -0.9, 0, 0, 10, 0.9"}.items()}


def _elastica_options(pc, vals, rep):
    keys = {k for k in pc.values if k.startswith("elastica_")}
    if not keys:
        return
    required = {"elastica_ei","velocity"}
    if keys-{"elastica_ei"}:
        required.update(("elastica_gj","elastica_ea"))
    if keys-{"elastica_ei","elastica_gj","elastica_ea","elastica_polar","elastica_alpha_cl"}:
        required.update(("elastica_mass","elastica_inertia","elastica_duration"))
    if "elastica_alpha_cl" in keys and keys & {"elastica_polar","elastica_lag"}:
        rep.add("CFG-ELASTICA-005",Severity.ERROR,f"{W.label('elastica_alpha_cl')} cannot be used together with "
                f"{W.label('elastica_polar')} or {W.label('elastica_lag')}: give one form of the measured section lift.",
                field_name="elastica_alpha_cl", hint="remove the elastica_alpha_cl line")
    if "elastica_lag" in keys:
        required.add("elastica_polar")
    for key in sorted(required):
        if key not in vals:
            asks = next((k for k in reversed(_ELASTICA_ORDER) if k in keys and k != key), "elastica_ei")
            rep.add("CFG-ELASTICA-001",Severity.ERROR,f"{W.label(key)} is missing; it is needed with {W.label(asks)}.",
                    field_name=key,hint=_ELASTICA_EXAMPLE[key])
    for key in sorted(keys|{"velocity"}):
        if key not in vals:
            continue
        x = vals[key]
        if key=="elastica_alpha_cl":
            from ..structures.flexible import angle_curve
            try:
                angle_curve(x)
            except (TypeError,ValueError):
                rep.add("CFG-ELASTICA-006",Severity.ERROR,f"{W.label(key)} needs at least three pairs of angle [deg] and "
                        "CL, with the angles rising.",field_name=key,hint=_ELASTICA_EXAMPLE[key])
            continue
        if key=="elastica_polar":
            from ..structures.flexible import section_ratio
            try:
                section_ratio(0.,x)
            except (TypeError,ValueError):
                rep.add("CFG-ELASTICA-002",Severity.ERROR,f"{W.label(key)} needs at least three pairs of attached CL and "
                        "measured CL, with the attached CL rising from below 0 to above 0 and the pair 0, 0 among them.",
                        field_name=key,hint=_ELASTICA_EXAMPLE[key])
            continue
        valid = (0<=x<=1 if key=="elastica_ea" else x>=2 if key=="elastica_steps" else
                 x>=0 if key in ("elastica_damping","elastica_lag") else x>0)
        if not valid:
            rep.add("CFG-ELASTICA-003",Severity.ERROR,f"{W.label(key)} must be "
                    + ("between 0 (leading edge) and 1 (trailing edge)" if key=="elastica_ea" else "2 or more" if key=="elastica_steps"
                       else "0 or more" if key in ("elastica_damping","elastica_lag") else "above 0") + f" (got {x}).",
                    field_name=key,hint=_ELASTICA_EXAMPLE.get(key))
    rows = [k for k in pc.values if INDEXED_PATTERNS["surface"][0].match(k)]
    row = vals.get(rows[0]) if rows else None
    flat = not isinstance(row, (list, tuple)) or len(row) < 9 or not all(isinstance(x, (int, float)) for x in row[1:9]) or (
        row[7] == row[3] and row[6] > row[2])
    if len(rows) > 1 or not flat:
        rep.add("CFG-ELASTICA-007",Severity.ERROR,"A flexible wing is one surface that starts out level and runs to +y; "
                + (f"this model has {len(rows)} surfaces." if len(rows) > 1 else f"{W.row_label(rows[0])} does not "
                   f"(root y {row[2]:g}, z {row[3]:g}; tip y {row[6]:g}, z {row[7]:g})."),field_name=rows[-1] if len(rows) > 1 else rows[0])
    if "alphas" in vals:
        rep.add("CFG-ELASTICA-004",Severity.ERROR,f"A flexible wing is solved at one {W.label('alpha').lower()}; "
                f"{W.label('alphas')} gives several.",field_name="alphas",hint="remove the alphas line   # and give alpha 2.0")


def _aero_planform(pc, vals, rep):
    """Static VLM: the planform comes from surfaceN or from a structure the user chose -- never a silent default."""
    if any(INDEXED_PATTERNS["surface"][0].match(k) for k in pc.values) or "structure" in pc.values:
        return
    if vals.get("mode") == "heating" and any(re.match(r"body\d+$", k) for k in pc.values):
        return                                              # heating of a body alone
    rep.add("CFG-REQ-002", Severity.ERROR,
            "There is no lifting surface: draw one, or choose a structure whose planform is taken.",
            field_name="surface1",
            hint="Only the planform of a structure is used here, the wing stays rigid   (config line: surface1 "
                 "name, x_le, y_root, z_root, chord_root, x_tip_le, y_tip, z_tip, chord_tip, nchord, nspan   # or: "
                 "structure goland)")


_STRUCT_ESS = ("structure", "structure_file", "nmodes", "symmetry")
_route("modal", "Structural modal model (presets, plate FE, Nastran/ANSYS/OpenRadioss import, STL/STEP -> FE).",
       {"analysis": "frequencies, generalized masses and mode shapes"},
       (*STRUCT_AERO, {"grid_force_balance": ("native Nastran bulk only: write grid forces and reactions for elastic modes in original deck units", "bool")}),
       essential={"analysis": _STRUCT_ESS})
_route("aero", "Static aerodynamics of the rigid planform with the steady vortex-lattice method (VLM): load case "
       "alpha + control deflections (+ camber) -> CL, CDi (Trefftz plane), CD, Cm, roll, lift / drag / moments, "
       "span load, dCp; derivatives per degree; optional incidence sweep and drag polar.",
       {"steady": "steady VLM: load case (alpha, deflections), CL / CDi / CD / Cm / roll, forces, span load, "
                  "derivatives, alpha sweep (alphas)"},
       (PLANFORM_STRUCTURE_KEYS, VLM_AERO_KEYS, AERO_LOAD_KEYS), {"alpha": 0.0}, validators=(_aero_planform, _elastica_options),
       base={k: d for k, d in BASE_DEFAULTS.items() if k != "structure"},   # no structure unless chosen
       essential={"steady": ("mach", "alpha", "deflections", "velocity", "altitude", "airfoil", "cd0", "alphas",
                             "symmetry", "nchord", "nspan")})
# spline / mode keys: only the modes that put elastic modes on the aero mesh read them
_SPLINE_KEYS = ("spline", "spline_scope", "spline_parts", "spline_tol", "spline_nodes", "spline_bulk", "mode_symmetry")
_FL_UNSTEADY = ("pk", "k", "p", "g", "all")
# keys of other aerodynamic methods: the TSD and UVLM routes fix their method, so these are never read there
_BODY_KEYS = ("body_auto", "body_n_axial", "body_n_circ", "body_caps", "body_carry", "body_method", "body_carry_load",
              "body_wake", "body_thickness")
_NOT_TSD = ("aero_method", "ground_height", "machbox_nx", "piston_sides", "piston_order", "wake_chords", "control_hinge_axis", "align_controls", "align_wakes",
            "zona7_control", "thickness_section", "thickness_alpha", "thickness_sweep", "piston_coefficients",
            # options of the panel and strip methods (a TSD correction needs one of those as its base)
            "tsd_increment", "tsd_beta", "tsd_interaction", "tsd_interaction_rank", "strip_theodorsen", *_BODY_KEYS)
_NOT_UVLM = ("aero_method", "ground_height", "machbox_nx", "piston_sides", "piston_order", "zona7_control", "tsd_thickness", "tsd_camber", "tsd_alpha",
             "tsd_sections", "tsd_mean_file", *TSD_MEAN_PLACE,
             "thickness_section", "thickness_alpha", "thickness_sweep", "piston_coefficients",
             "control_hinge_axis", "align_controls", *_BODY_KEYS, *TSD_NUMERICS,
             # method keys of other aero methods whose AERO_METHOD_KEYS rule is dropped on this route (it has no aero_method key)
             "tsd_panel_loads", "tsd_increment", "tsd_beta", "tsd_interaction", "tsd_interaction_rank", "strip_theodorsen")
from .flutter_spec import (FLUTTER_INDEXED, FLUTTER_PARAM_KEYS, FLUTTER_MODE_KEYS, MODE_USE_KEYS, flutter_param_rules,  # noqa: E402
                           mode_use_rules)
from .flutter_asym_spec import ASYM_INDEXED, ASYM_KEYS, asym_rules  # noqa: E402
INDEXED_PATTERNS.update(FLUTTER_INDEXED)                     # variationN
INDEXED_PATTERNS.update(ASYM_INDEXED)                        # asym_massN
_route("flutter", "Flutter: PK, K (V-g), p (state-space) and g (damping perturbation) methods with automatic "
       "identification; mode gaf writes "
       "the unsteady aerodynamics (DLM / ZONA6 / ZONA7 / TSD / Mach box / piston GAF table Q(k)) without a "
       "solution.",
       {"pk": "PK method", "k": "K method (V-g)", "p": "p method on a Roger RFA state space",
        "g": "g method (damping perturbation, Chen 2000): first-order-accurate damping, also finds aerodynamic "
             "lag roots (divergence)",
        "all": "run the methods listed in 'methods'",
        "gaf": "GAF table Q(k), gust column and dCp per mode only (the aerodynamics the flutter solution uses)"},
       STRUCT_AERO + FLIGHT + (HINGE_KEYS, ANIM_KEYS, FLUTTER_PARAM_KEYS, ASYM_KEYS, RFA_FLUTTER_KEYS,
                               {"aero_deck": TRIM_KEYS["aero_deck"]}, DECK_FLUTTER_KEYS),
       {"velocities": [10.0, 300.0, 146], "methods": ["pk", "k", "p"], "animation": True},
       validators=(_hinge_rules, flutter_param_rules, asym_rules, _aero_deck_rules),
       mode_keys={**FLUTTER_MODE_KEYS, **_only(("all",), "methods"), **_only(("p", "all"), "nlag", "rfa_lag_opt"),
                  **_only(_FL_UNSTEADY, "velocities", "density", "altitude", "weak_crossing_g", "animation",
                          "damping", "hinge_frequency", "hinge_stiffness", "hinge_damping"),
                  **_only(("pk", "p", "g", "all"), "velocities", "damping", "hinge_damping"),
                  **_only(_FL_UNSTEADY, _DECK_FLUTTER),
                  # a GAF table has no flight speed: the measured speed of sound only relates speed and Mach
                  **_only(("pk", "k", "p", "g", "all", "uq"), "speed_of_sound"),
                  **_only((), "velocity")},
       essential={**{m: ("mach", "aero_method", "velocities", "altitude", "nmodes", "damping", "symmetry")
                     for m in ("pk", "p", "g")},
                  "k": ("mach", "aero_method", "kmax", "nk", "altitude", "nmodes", "symmetry"),
                  "all": ("mach", "aero_method", "methods", "velocities", "altitude", "nmodes", "damping",
                          "symmetry"),
                  "gaf": ("mach", "aero_method", "k_list", "kmax", "nk", "nmodes", "symmetry")})
def _gust_fg_rules(pc, vals, rep):
    """gust_weights -> sea-level F_g of 14 CFR 25.341(a)(6) needs Z_mo (F_gz) and MLW, MZFW <= MTOW (audit A3/U5)."""
    w = vals.get("gust_weights")
    if w in (None, "", []):
        return
    loc = pc.location("gust_weights")
    x = [_fnum(a) for a in (w if isinstance(w, list) else [w])]
    if len(x) != 3 or any(a is None or a <= 0 for a in x):
        rep.add("CFG-GUST-001", Severity.ERROR, "gust_weights needs three positive weights: MLW, MTOW, MZFW.",
                field_name="gust_weights", location=loc)
        return
    if x[0] > x[1] or x[2] > x[1]:
        rep.add("CFG-GUST-002", Severity.ERROR, "gust_weights: MLW and MZFW must not exceed MTOW (R1, R2 <= 1).",
                field_name="gust_weights", location=loc)
    if vals.get("zmo") is None:
        rep.add("CFG-GUST-003", Severity.ERROR, "gust_weights needs zmo [m]: F_gz = 1 - Z_mo / 250000 ft and F_g "
                "rises to 1.0 at Z_mo (14 CFR 25.341(a)(6)).", field_name="zmo", location=loc)
    if "fg" in pc.values:
        rep.add("CFG-GUST-004", Severity.WARNING, "fg is ignored: gust_weights gives the sea-level F_g.",
                field_name="fg", location=pc.location("fg"))


_GUST_FG = ("fg", "zmo", "gust_weights")
_GUST_D = ("gust_gradients", "gust_velocity", "gust_refine")
_GUST_C = ("turbulence_length", "turbulence_intensity", "turbulence_duration", "turbulence_seed")
_route("gust", "Gust loads on the Roger-RFA state space (CS-25 1-cos, von Karman turbulence).",
       {"discrete": "1-cos gust envelope over gradient lengths, spanwise load envelope, deformation animation",
        "continuous": "von Karman PSD, A-bar, N0, spanwise design loads A-bar U_sigma, animation of a random "
                      "turbulence realisation",
        "matched_filter": "worst gust of each load by matched filter theory: the gust history of design turbulence energy that "
                          "gives the largest load, its peak U_sigma A-bar and the loads that act at that time"},
       STRUCT_AERO + FLIGHT + (GUST_KEYS, MODE_USE_KEYS, HINGE_KEYS, NL_RESPONSE_KEYS, RESPONSE_KEYS, {"aero_deck": TRIM_KEYS["aero_deck"]},
                               DECK_GLOADS_KEYS),
       {"fg": 1.0, "gust_refine": 3, "turbulence_length": 762.0, "turbulence_duration": 10.0,
        "turbulence_seed": 1, "span_stations": 10, "animation": True},
       {"discrete": ("velocity",), "continuous": ("velocity",), "matched_filter": ("velocity",)},
       validators=(_hinge_rules, mode_use_rules, _gust_fg_rules, _aero_deck_rules),
       mode_keys={**_only(("discrete",), *_GUST_D), **_only(("continuous", "matched_filter"), *_GUST_C[:2]),
                  **_only(("continuous",), *_GUST_C[2:], _DECK_GLOADS), **_only(("discrete", "continuous"), "animation"),
                  **_only(("discrete",), *NL_RESPONSE_KEYS),
                  **_only(("discrete", "continuous", "matched_filter"), *_GUST_FG),
                  **_only((), "velocities", "methods", "weak_crossing_g")},
       essential={"discrete": ("velocity", "mach", "altitude", "gust_gradients", "gust_velocity", "fg",
                               "span_stations", "damping", "nmodes"),
                  "continuous": ("velocity", "mach", "altitude", "turbulence_intensity", "turbulence_length",
                                 "turbulence_duration", "span_stations", "damping", "nmodes"),
                  "matched_filter": ("velocity", "mach", "altitude", "turbulence_intensity", "turbulence_length",
                                     "matched_loads", "damping", "nmodes")})
from .trim_ext_spec import (objective_rules, drag_rules, TRIM_EXT_INDEXED, TRIM_EXT_KEYS, DYNAMIC_KEYS, SURVEY_KEYS, STRESS_KEYS,  # noqa: E402
                            trim_ext_rules, dynamic_rules, stress_rules)
from .trim_halves_spec import HALVES_KEYS, halves_rules  # noqa: E402
INDEXED_PATTERNS.update(MEASURED_INDEXED)                    # aero_derivativeN
INDEXED_PATTERNS.update(TRIM_EXT_INDEXED)                    # applied_forceN, control_scheduleN, flight_caseN
_TRIM_KEYS = {k: TRIM_KEYS[k] for k in ("nz", "trim_free", "control", "deflections", "amplitude_deg",
                                         "effectiveness_output", "lift_mass", "alpha", "flexible", "cload_file",
                                         *_TRIM_GENERAL, "x_ref", "aero_deck", "aero_deck_trim")}
_route("trim", "Static aeroelasticity: trim of a free aircraft (1-g longitudinal, or any set of rigid-body "
       "equations: roll, yaw, side force, redundant controls with limits), stability and control derivatives "
       "(rigid, flexible restrained / unrestrained, neutral point), divergence, the response of a restrained "
       "wing to a control deflection (control effectiveness, reversal, deformed wing, span load), the n_z "
       "load case of a restrained wing as structural nodal loads (CalculiX *CLOAD), and the load survey over a V-n "
       "diagram.",
       {"static": "trim of a free-flying aircraft (demo_aircraft or rigid_body_axes): n_z trim with the incidence "
                  "and one control, or in general trim_free / trim_fixed over alpha, beta, the rates and the "
                  "controls with load factors (nz, ny) and angular accelerations; redundant controls -> minimum "
                  "weighted deflection inside control_limits (trim.txt, spanload_trim.txt)",
        "derivatives": "stability and control derivatives of C_L, C_m, C_Y, C_l, C_n with respect to alpha, beta, "
                       "the rates and the controls: rigid, flexible restrained and unrestrained (inertia relief), "
                       "neutral point / static margin, divergence; optional velocity sweep (derivatives.txt)",
        "divergence": "divergence dynamic pressure",
        "control": "control deflection on the restrained (clamped) wing: effectiveness vs speed, reversal and "
                   "divergence speeds, static deformation / pressures / span load at 'velocity'",
        "loads": "n_z load case of the restrained (clamped) wing: incidence for the lift n_z g lift_mass (or a "
                 "fixed alpha) with the elastic deformation, box pressures -> structural nodal loads by the spline "
                 "transpose (nodal_loads.txt) -> CalculiX *CLOAD card or, structure nastran, FORCE/MOMENT cards "
                 "(cload_file)",
        "survey": "load survey: the static trim of many flight cases - the corner points of the maneuver and gust V-n "
                  "diagram (vn_*) and / or flight_caseN rows - and the envelope of the station, span and hinge loads with "
                  "the critical case of each (survey_cases.txt, survey_loads.txt, cases/<name>/)"},
       STRUCT_AERO + FLIGHT + (_TRIM_KEYS, TRIM_EXT_KEYS, HALVES_KEYS, DYNAMIC_KEYS, SURVEY_KEYS, STRESS_KEYS, RESPONSE_KEYS),
       {"nz": 1.0, "span_stations": 10, "animation": True, "cload_file": "cload.inp", "dynamic_derivatives": False,
        "element_stress": False, "vn_gusts": True, "vn_pull_up_rate": True, "survey_mach": "flight", "survey_mach_step": 0.05},
       {"static": ("velocity",), "loads": ("velocity",), "derivatives": ("velocity",)},
       validators=(_trim_loads_rules, _trim_general_rules, _aero_deck_rules, trim_ext_rules, dynamic_rules,
                  stress_rules, halves_rules),
       mode_keys={**_only(("static", "loads"), "nz"),
                  **_only(("static", "loads", "survey"), "deflections"),
                  # aero_deck: every trim mode builds its case from the deck (build_case: divergence, control and
                  # loads too), so it has no mode restriction (validation 116: divergence 502.08 m/s with it, 476.64 without)
                  **_only(("static", "survey"), *TRIM_EXT_KEYS),
                  **_only(("static", "loads", "survey"), *STRESS_KEYS),
                  **_only(("derivatives",), *DYNAMIC_KEYS),
                  **_only(("survey",), *SURVEY_KEYS),
                  **_only(("static", "derivatives"), "aero_deck_trim"), **_only(("static",), *HALVES_KEYS),
                  **_only(("static",), "animation", "ny", "nx", "roll_accel", "pitch_accel", "yaw_accel"),
                  **_only(("static", "survey"), "trim_free", "span_stations", "trim_fixed", "control_limits",
                          "trim_weights", "trim_load_weights", "trim_objective", "trim_drag"),
                  **_only(("static", "control", "loads", "derivatives"), "velocity"),
                  **_only(("static", "control", "survey"), "control"),
                  **_only(("loads",), "lift_mass", "alpha", "flexible", "cload_file"),
                  **_only(("control",), "amplitude_deg", "effectiveness_output"),
                  **_only(("control", "derivatives"), "velocities"),
                  **_only(("derivatives",), "x_ref"),
                  # static aeroelasticity uses only the k = 0 GAF: no reduced-frequency grid
                  **_only((), "methods", "weak_crossing_g", "nlag", "kmax", "nk", "k_list", "damping")},
       essential={"static": ("structure", "rigid_body_axes", "velocity", "nz", "control", "deflections", "mach",
                             "altitude", "span_stations"),
                  "derivatives": ("structure", "rigid_body_axes", "velocity", "velocities", "x_ref", "mach",
                                  "altitude", "nmodes", "symmetry"),
                  "survey": ("structure", "rigid_body_axes", "control", "survey_source", "vn_vc", "vn_vd", "vn_cl_max",
                             "vn_altitudes", "vn_gusts", "vn_mass", "vn_wing_area", "survey_mach", "span_stations"),
                  "divergence": ("mach", "altitude", "nmodes", "symmetry"),
                  "control": ("control", "amplitude_deg", "velocity", "velocities", "effectiveness_output",
                              "mach", "altitude", "nmodes", "symmetry"),
                  "loads": ("structure", "structure_file", "velocity", "nz", "lift_mass", "alpha", "mach",
                            "altitude", "nmodes", "symmetry", "cload_file")})
_MAN_KEYS = {k: TRIM_KEYS[k] for k in ("control", "nz_limit", "amplitude_deg", "command_table", "actuator", "t_end",
                                       "dt")}
_MAN_KEYS.update({
    "v_a": ("maneuver checked: design maneuvering speed V_A [m/s] of 25.331(c)(2)(i), same convention as velocity "
            "(true airspeed at the analysis density; from EAS: V_A,EAS sqrt(rho0 / rho)). The input frequency is "
            "max(short-period frequency, pi V / (2 V_A)); without v_a this bound is not applied (warning)", "float"),
    "checked_direction": ("maneuver checked: nose_up (to nz_limit), nose_down (to 0 g) or both (default; the "
                          "nose-down case is written as *_maneuver_nose_down.txt and under nose_down in "
                          "results.txt)", "str"),
    "maneuver_method": ("maneuver abrupt / command: rfa (default; time integration of the state space with the rational "
                        "fit of the aerodynamic forces) | direct (discrete Fourier transform on the tabulated GAFs, "
                        "interpolated with gaf_interp; no fit, the aircraft must be stable at this speed)", "str"),
    "gaf_interp": ("maneuver_method direct: interpolation of Q(k) between the tabulated k: cubic (default) | linear",
                   "str"),
    "control_limits": ("maneuver checked: maximum available deflection of the pitch control: name, min, max [deg] "
                       "(the control's entry is used). delta_1 is the limit in the initial direction, the other "
                       "truncates the reverse direction; the input is scaled down from delta_1 (25.331(c)(2)(ii)) "
                       "or, if the limit load factor is not reached at delta_1, delta_1 is held up to 5 s ((iii)). "
                       "Without it the input is scaled up or down to the limit and delta_1 is not checked (warning)",
                       "list"),
})


from .maneuver_spec import (CONTROL_HINT, MANEUVER_INDEXED, ase_command_rules, command_keys, command_rules,  # noqa: E402 - commandN
                            transient_command_rules)
INDEXED_PATTERNS.update(MANEUVER_INDEXED)


def _maneuver_rules(pc, vals, rep):
    """maneuver checked: v_a > 0, checked_direction, control_limits triples for the pitch control; the other modes:
    maneuver_method and gaf_interp; mode command: the commandN rows."""
    command_rules(pc, vals, rep)
    if vals.get("mode") in ("abrupt", "command"):
        for key, default in (("maneuver_method", "rfa"), ("gaf_interp", "cubic")):
            x = str(vals.get(key, default)).strip().lower()
            if key in pc.values and x not in W.values(key):
                rep.add("CFG-VALUE-001", Severity.ERROR, W.choice_message(key, x), field_name=key,
                        location=pc.location(key), hint=f"{key} {default}")
        if "gaf_interp" in pc.values and str(vals.get("maneuver_method", "rfa")).strip().lower() != "direct":
            rep.add("CFG-KEY-003", Severity.WARNING, "The GAF interpolation is only used by the frequency-domain solution "
                    "of the maneuver.", field_name="gaf_interp", location=pc.location("gaf_interp"),
                    hint="maneuver_method direct")
    if vals.get("mode") != "checked":
        return
    va = vals.get("v_a")
    if va is not None and _is_float(va) and float(va) <= 0:
        rep.add("CFG-VALUE-001", Severity.ERROR, f"v_a must be > 0 (got {va}).", field_name="v_a",
                location=pc.location("v_a"))
    elif va is not None and _is_float(va) and _is_float(vals.get("velocity")) \
            and float(vals["velocity"]) < float(va) * (1 - 1e-9):
        rep.add("CFG-VALUE-001", Severity.WARNING,
                f"The flight speed {vals['velocity']} m/s is below the design maneuvering speed V_A = {va} m/s: "
                "CS-25.331(c)(2) covers speeds between V_A and V_D.",
                field_name="velocity", location=pc.location("velocity"))
    elif va is None or (isinstance(va, str) and va.strip().lower() in ("", "none")):
        rep.add("CFG-REQ-002", Severity.WARNING, "Without the design maneuvering speed V_A the control moves at "
                "the short-period frequency of the aircraft; the lowest frequency allowed by CS-25.331(c)(2)(i), "
                "π V / (2 V_A), is not checked.", field_name="v_a")
    cd = str(vals.get("checked_direction", "both")).strip().lower()
    if cd not in W.values("checked_direction"):
        rep.add("CFG-VALUE-001", Severity.ERROR, W.choice_message("checked_direction", cd),
                field_name="checked_direction", location=pc.location("checked_direction"),
                hint="checked_direction both")
    x = vals.get("control_limits")
    if x is None or (isinstance(x, str) and x.strip().lower() in ("", "none")):
        rep.add("CFG-REQ-002", Severity.WARNING, "Without the deflection limits of the pitch control the input is "
                "only scaled to reach the limit load factor: the largest deflection the control can reach and the "
                "held input of CS-25.331(c)(2) are not checked.", field_name="control_limits")
        return
    x = list(x) if isinstance(x, (list, tuple)) else [x]
    groups = [x[i:i + 3] for i in range(0, len(x), 3)]
    if len(x) % 3 or not all(_is_float(y) for g in groups for y in g[1:]):
        rep.add("CFG-VALUE-005", Severity.ERROR, f"control_limits needs triples: control, min, max, ... (deg); "
                f"got {', '.join(map(str, x))}.", field_name="control_limits", location=pc.location("control_limits"))
        return
    ctrl = str(vals.get("control") or "elevator")
    mine = [g for g in groups if str(g[0]) == ctrl]
    if not mine:
        rep.add("CFG-VALUE-001", Severity.WARNING, f"control_limits has no entry for the pitch control {ctrl!r}: "
                "the largest deflection it can reach (CS-25.331(c)(2)) is not checked.", field_name="control_limits",
                location=pc.location("control_limits"))
    for g in mine:
        if float(g[1]) > float(g[2]):
            rep.add("CFG-VALUE-001", Severity.ERROR, f"control_limits {g[0]}: min {g[1]} is above max {g[2]}.",
                    field_name="control_limits", location=pc.location("control_limits"))


_route("maneuver", "Maneuvers in the time domain: checked pitch maneuver (CS-25.331(c)) of a free-flying aircraft, "
       "abrupt control step and commanded control input of a free aircraft (alpha, q, n_z) or of a restrained "
       "wing (deformation, station loads).",
       {"checked": "checked pitch maneuver scaled to nz_limit (free aircraft: demo_aircraft or rigid_body_axes "
                   "plunge, pitch)",
        "abrupt": "abrupt control step of amplitude_deg (free aircraft or restrained wing)",
        "command": "control time histories (control + command_table and / or commandN rows for several controls at "
                   "once, through an optional actuator): alpha, q, n_z, roll, yaw and sideslip of a free aircraft or "
                   "the deformation / station loads of a restrained wing"},
       STRUCT_AERO + FLIGHT + (_MAN_KEYS, MODE_USE_KEYS, RESPONSE_KEYS, {"aero_deck": TRIM_KEYS["aero_deck"]}),
       {"nz_limit": 2.5, "structure": "demo_aircraft", "span_stations": 10, "animation": True},
       {"checked": ("velocity",), "abrupt": ("velocity",), "command": ("velocity", "command_table")},
       validators=(_maneuver_rules, mode_use_rules, _aero_deck_rules),
       mode_keys={**_only(("checked",), "nz_limit", "v_a", "checked_direction", "control_limits"),
                  **_only(("abrupt",), "amplitude_deg"),
                  **_only(("command",), "command_table", "actuator"), **_only(("abrupt", "command"), "t_end", "maneuver_method", "gaf_interp"),
                  **_only((), "velocities", "methods", "weak_crossing_g")},
       essential={"checked": ("structure", "rigid_body_axes", "velocity", "v_a", "nz_limit", "control",
                              "control_limits", "checked_direction", "mach", "altitude", "span_stations"),
                  "abrupt": ("velocity", "control", "amplitude_deg", "mach", "altitude", "t_end", "span_stations"),
                  "command": ("velocity", "control", "command_table", "actuator", "mach", "altitude", "t_end",
                              "span_stations")})
_route("tsd", "Transonic small-disturbance solver (nonlinear steady flow with thickness, camber and incidence; "
       "harmonic GAFs about it).",
       {"steady": "nonlinear steady mean flow: upper / lower Cp, CL, shock positions (incidence sweep with alphas)",
        "gaf": "time-linearised TSD GAF table",
        "flutter": "TSD GAFs + PK flutter"},
       STRUCT_AERO + FLIGHT + (TSD_KEYS, ANIM_KEYS, {"isa_delta_temp": FLUTTER_PARAM_KEYS["isa_delta_temp"]}),
       {"tsd_thickness": "naca65a004", "mach": 0.9, "aero_method": "tsd", "velocities": [10.0, 300.0, 146],
        "symmetry": "symmetric"},          # the TSD solver always solves a half model
       mode_keys={**_only(("steady",), "alphas", *_TSD_PITCH),
                  **_only(("gaf", "flutter"), "kmax", "nk", "k_list", "tsd_alpha", "tsd_panel_loads"),
                  **_only(("flutter",), "velocities", "weak_crossing_g", "density", "altitude", "damping", "animation",
                          "isa_delta_temp"),
                  # nmodes and the spline keys: steady reads them with tsd_static_q (_tsd_static_rules)
                  # the route is TSD whatever aero_method says; no controls, bodies or other-method options
                  **_only((), "velocity", "nlag", "methods", *_NOT_TSD)},
       essential={"steady": ("mach", "tsd_thickness", "tsd_sections", "tsd_mean_file", "alpha", "alphas", "tsd_reynolds",
                             "tsd_static_q", "tsd_nx", "tsd_ny"),
                  "gaf": ("mach", "tsd_thickness", "tsd_sections", "tsd_mean_file", "alpha", "tsd_reynolds", "tsd_static_q", "kmax",
                          "nk", "nmodes"),
                  "flutter": ("mach", "tsd_thickness", "tsd_sections", "tsd_mean_file", "alpha", "tsd_reynolds", "tsd_static_q",
                              "velocities", "altitude", "nmodes", "damping")})
_route("uvlm", "Vortex-lattice aerodynamics: steady VLM and nonlinear time-domain UVLM (lift, drag, moment).",
       {"steady": "VLM incidence sweep: CL, CDi (Trefftz plane), Cm, span load, aerodynamic centre",
        "impulsive": "UVLM impulsive start at 'alpha': CL(t), CD(t), Cm(t) (Wagner-type build-up)",
        "harmonic": "UVLM harmonic pitch / plunge: CL, CD (thrust), Cm histories and first harmonic",
        "gust": "UVLM response to a sharp-edged or 1-cos gust (Kuessner-type)",
        "flutter": "linearised UVLM: GAFs + PK and discrete-time state-space eigenvalue sweep"},
       STRUCT_AERO + FLIGHT + (UVLM_KEYS, ANIM_KEYS),
       {"alpha": 0.0, "alphas": [-4.0, 10.0, 8], "pitch_amplitude_deg": 0.0, "plunge_amplitude": 0.0,
        "phase_deg": 90.0, "ncycles": 4.0, "gust_shape": "1-cos", "free_wake": False, "wake_chords": 30.0,
        "aero_method": "uvlm", "velocities": [60.0, 260.0, 41], "chord_steps": 1},
       {"impulsive": ("velocity", "alpha"), "harmonic": ("velocity", "reduced_frequency"),
        "gust": ("velocity", "gust_velocity")},
       validators=(_uvlm_rules,),
       mode_keys={**_only(("steady",), "alphas"),
                  **_only(("harmonic",), "pitch_amplitude_deg", "plunge_amplitude", "reduced_frequency",
                          "phase_deg", "ncycles"),
                  **_only(("gust",), "gust_shape", "gust_velocity", "gust_length"),
                  **_only(("impulsive", "harmonic", "gust"), "free_wake", "wake_length", "t_end", "dt",
                          "velocity", "alpha", "chord_steps"),
                  **_only(("flutter",), "velocities", "weak_crossing_g", "kmax", "nk", "k_list", "wake_chords",
                          "nmodes", "damping", "animation", *_SPLINE_KEYS),
                  **_only(("impulsive", "harmonic", "gust", "flutter"), "density", "altitude"),
                  # incompressible time-marching UVLM: Mach only enters the steady VLM (Prandtl-Glauert)
                  **_only(("steady",), "mach"),
                  **_only((), "nlag", "methods", *_NOT_UVLM)},
       essential={"steady": ("mach", "alphas", "nchord", "nspan", "symmetry"),
                  "impulsive": ("velocity", "alpha", "nchord", "nspan", "t_end", "free_wake"),
                  "harmonic": ("velocity", "reduced_frequency", "pitch_amplitude_deg", "plunge_amplitude",
                               "phase_deg", "ncycles", "x_ref"),
                  "gust": ("velocity", "gust_shape", "gust_velocity", "gust_length", "t_end"),
                  "flutter": ("velocities", "altitude", "nmodes", "damping", "nchord", "nspan")})
NL_BASE = {"plots": True, "verbose": True, "structure": "section", "nmodes": 4}
from .nonlinear_spec import (NL_FE_KEYS, NL_INDEXED, SECTION_FREEPLAY_KEYS, nonlinear_rules,  # noqa: E402
                             section_freeplay_rules)
INDEXED_PATTERNS.update(NL_INDEXED)                          # nonlinearN (any-structure nonlinear elements)
_route("freeplay", "Control-surface freeplay limit-cycle oscillation (piecewise-linear hinge, exact switching).",
       {"describing_function": "LCO amplitude/frequency vs speed (describing function, or harmonic balance with "
                               "several harmonics: lco_harmonics) + time-marching check",
        "time": "time marching at 'velocity' (time history, phase plane, LCO detection)",
        "bifurcation": "time-marching continuation up and down the 'velocities' sweep (hysteresis)"},
       STRUCT_AERO + FLIGHT + (NL_PLANT_KEYS, SECTION_KEYS, SECTION_FREEPLAY_KEYS, NONLINEAR_KEYS, ANIM_KEYS,
                               HINGE_KEYS, NL_FE_KEYS),
       {"nonlinearity": "freeplay", "damping": 0.01, "animation": True},
       {"time": ("velocity",)}, validators=(_section_rules, nonlinear_rules, section_freeplay_rules,
                                            _hinge_rules_general), base=NL_BASE,
       structures=NL_PLANTS + STRUCTURES,
       mode_keys={**_only(("time",), "velocity"), **_only(("describing_function",), "tm_velocities", "lco_harmonics"),
                  **_only(("describing_function", "bifurcation"), "velocities"),
                  **_only(("time", "bifurcation"), "probe_node", "probe_comp"),
                  **_only((), "methods", "weak_crossing_g")},          # no flutter solution in this route
       essential={"describing_function": ("structure", "nonlinearity", "freeplay_deg", "velocities",
                                          "tm_velocities"),
                  "time": ("structure", "nonlinearity", "freeplay_deg", "velocity", "initial_deflection_deg",
                           "t_end"),
                  "bifurcation": ("structure", "nonlinearity", "freeplay_deg", "velocities", "t_end")})
from .transient_spec import (TRANSIENT_DESCRIPTION, TRANSIENT_MODES, TRANSIENT_INDEXED,  # noqa: E402
                             TRANSIENT_LOAD_KEYS, TRANSIENT_STORE_KEYS, TRANSIENT_DEFAULTS, TRANSIENT_REQUIRED,
                             TRANSIENT_MODE_KEYS, TRANSIENT_ESSENTIAL, transient_rules)
INDEXED_PATTERNS.update(TRANSIENT_INDEXED)                   # loadN, storeN
from .gust_spec import GUST_METHOD_KEYS                       # noqa: E402
from .ase_spec import (ASE_DESCRIPTION, ASE_MODES, ASE_INDEXED, ASE_GENERAL_KEYS, ASE_MODE_KEYS,  # noqa: E402
                       ASE_ESSENTIAL, ase_general_rules)
INDEXED_PATTERNS.update(ASE_INDEXED)                         # actuatorN, sensorN, elementN, scheduleN
_route("ase", ASE_DESCRIPTION, ASE_MODES,
       STRUCT_AERO + FLIGHT + (NL_PLANT_KEYS, SECTION_KEYS, ASE_KEYS, MODE_USE_KEYS,
                               {"gust_gradients": GUST_KEYS["gust_gradients"], "t_end": NONLINEAR_KEYS["t_end"],
                                "dt": NONLINEAR_KEYS["dt"],
                                "turbulence_length": GUST_KEYS["turbulence_length"],
                                "turbulence_intensity": GUST_KEYS["turbulence_intensity"],
                                "matched_loads": GUST_METHOD_KEYS["matched_loads"]},
                               ANIM_KEYS, TRANSIENT_LOAD_KEYS, TRANSIENT_STORE_KEYS, HINGE_KEYS, NL_RESPONSE_KEYS,
                               ASE_GENERAL_KEYS, {"aero_deck": TRIM_KEYS["aero_deck"]}, DECK_ASE_KEYS),
       {"actuator_damping": 0.7, "animation": True},      # nmodes 4 / damping 0.02: built-in plants only (route_ase)
       validators=(_section_rules, mode_use_rules, ase_general_rules, ase_command_rules, _hinge_rules_general,
                   _aero_deck_rules), base={k: d for k, d in NL_BASE.items() if k != "nmodes"},
       structures=NL_PLANTS + STRUCTURES,
       mode_keys={**_only(("gla",), "gust_amplitude", "gust_gradients", "t_end", "dt"),
                  **_only(("margins", "gla"), "velocity"), **ASE_MODE_KEYS},
       essential=ASE_ESSENTIAL)
from .whirl_spec import (WHIRL_DESCRIPTION, WHIRL_MODES, WHIRL_KEYS, WHIRL_DEFAULTS, WHIRL_REQUIRED,  # noqa: E402
                         WHIRL_MODE_KEYS, WHIRL_ESSENTIAL, whirl_rules, ROTOR_INDEXED, AIRFRAME_KEYS,
                         WING_INDEXED)
WHIRL_ROTOR_KEYS = {k: d for k, d in WHIRL_KEYS.items() if k.startswith("rotor_") or k == "collective_deg"}
WHIRL_PYLON_KEYS = {k: d for k, d in WHIRL_KEYS.items() if k.startswith("pylon_") or k == "pivot_distance"}
WHIRL_WING_KEYS = {k: d for k, d in WHIRL_KEYS.items() if k.startswith("wing_") or k == "support"}
WHIRL_FLIGHT_KEYS = {k: d for k, d in WHIRL_KEYS.items()
                     if k not in WHIRL_ROTOR_KEYS and k not in WHIRL_PYLON_KEYS and k not in WHIRL_WING_KEYS}
INDEXED_PATTERNS.update(ROTOR_INDEXED)                       # rotorN (whirl airframe)
INDEXED_PATTERNS.update(WING_INDEXED)                        # wing_modeN (whirl forward, support wing_modes)
# mode airframe reads the structure / aero / flight keys (defaults applied by the route: base stays {})
# Read by no whirl mode (checked against whirl_fe_routes / runner.gaf_table / builder): the RFA lag count (the whirl
# airframe solves on the tabulated GAFs, no rational approximation) and the flutter method list.
_WHIRL_UNREAD = ("nlag", "methods")
_WHIRL_AF = {k: ("airframe",) for g in STRUCT_AERO + FLIGHT for k in g
             if k not in WHIRL_KEYS and k not in COMMON_KEYS and k not in _WHIRL_UNREAD}
_route("whirl", WHIRL_DESCRIPTION, WHIRL_MODES,
       STRUCT_AERO + FLIGHT + (WHIRL_ROTOR_KEYS, WHIRL_PYLON_KEYS, WHIRL_WING_KEYS, WHIRL_FLIGHT_KEYS,
                               AIRFRAME_KEYS),
       WHIRL_DEFAULTS, WHIRL_REQUIRED, validators=(whirl_rules,), base={},
       mode_keys={**_WHIRL_AF, **_only((), *_WHIRL_UNREAD), **WHIRL_MODE_KEYS}, essential=WHIRL_ESSENTIAL)
_route("transient", TRANSIENT_DESCRIPTION, TRANSIENT_MODES,
       STRUCT_AERO + FLIGHT + (TRANSIENT_LOAD_KEYS, MODE_USE_KEYS, TRANSIENT_STORE_KEYS, HINGE_KEYS, NL_RESPONSE_KEYS,
                               {"actuator": TRIM_KEYS["actuator"]}, {"aero_deck": TRIM_KEYS["aero_deck"]}),
       TRANSIENT_DEFAULTS, TRANSIENT_REQUIRED,
       validators=(transient_rules, mode_use_rules, transient_command_rules, _hinge_rules, _aero_deck_rules), mode_keys=TRANSIENT_MODE_KEYS, essential=TRANSIENT_ESSENTIAL)


# ----------------------------------------------------------------- tasks
# What the user wants to know (task) vs how it is computed (method = model / mode).  Studio shows one card per
# task and a method picker inside it; --list-models prints the same table.
TASKS: dict[str, dict] = {
    "modal": {"title": "Modal", "description": "natural frequencies, generalized masses and mode shapes",
              "methods": [("modal", "analysis", "structural modal analysis / import"),
                          ("modal", "correlation", "ground vibration test against the model (MAC)"),
                          ("modal", "update", "model updating to measured frequencies"),
                          ("modal", "static", "static solution of the deck loads with element stresses")]},
    "flutter": {"title": "Flutter", "description": "flutter speed and frequency (V-g, V-f), flutter mode; "
                                                  "freeplay limit-cycle oscillation",
                "methods": [("flutter", "pk", "PK method"),
                            ("flutter", "k", "K method (V-g)"),
                            ("flutter", "p", "p method (Roger RFA state space)"),
                            ("flutter", "g", "g method (damping perturbation)"),
                            ("flutter", "all", "PK + K + p compared"),
                            ("flutter", "uq", "Monte-Carlo flutter speed scatter (random stiffness / frequency)"),
                            ("tsd", "flutter", "transonic TSD + PK"),
                            ("uvlm", "flutter", "linearised UVLM + PK / discrete-time eigenvalues"),
                            ("freeplay", "describing_function", "freeplay LCO: describing function / harmonic balance"),
                            ("freeplay", "time", "freeplay LCO: time marching"),
                            ("freeplay", "bifurcation", "freeplay LCO: bifurcation sweep")]},
    "aero": {"title": "Static aero", "description": "steady VLM loads: alpha + control deflections -> dCp, CL, "
                                                    "Cm, roll, span load",
             "methods": [("aero", "steady", "steady VLM load case and derivatives"),
                         ("uvlm", "steady", "VLM incidence sweep (CL, CDi, Cm, x_ac)"),
                         ("tsd", "steady", "transonic TSD steady flow (shocks)")]},
    "heating": {"title": "Aerodynamic heating", "description": "heat flux and wall temperature of wings, fins and bodies "
                                                               "in supersonic and hypersonic flow",
                "methods": [("aero", "heating", "boundary-layer heating along surface streamlines")]},
    "gust": {"title": "Gust", "description": "gust loads with the deformed-structure animation",
             "methods": [("gust", "discrete", "Discrete gust"),
                         ("gust", "continuous", "von Karman continuous turbulence"),
                         ("gust", "matched_filter", "worst gust of each load (matched filter)"),
                         ("uvlm", "gust", "time-domain UVLM gust on a rigid wing")]},
    "trim": {"title": "Trim / static aeroelastic", "description": "1-g and general trim, stability derivatives, "
                                                                  "load survey over the V-n diagram, divergence, control effectiveness / reversal, "
                                                                  "n_z wing loads",
             "methods": [("trim", "static", "trim of a free aircraft (1-g, roll / yaw / side force, redundant "
                                            "controls)"),
                         ("trim", "survey", "Load survey over the flight envelope (V-n diagram, critical load cases)"),
                         ("trim", "derivatives", "stability / control derivatives, rigid and flexible"),
                         ("trim", "divergence", "divergence dynamic pressure"),
                         ("trim", "control", "Control effectiveness"),
                         ("trim", "loads", "Load-factor (n_z) case turned into nodal loads")]},
    "maneuver": {"title": "Maneuver", "description": "time-domain maneuver / control-input response",
                 "methods": [("maneuver", "checked", "CS-25.331(c) checked pitch maneuver"),
                             ("maneuver", "abrupt", "abrupt control step"),
                             ("maneuver", "command", "commanded control time history")]},
    "ase": {"title": "ASE", "description": "aeroservoelastic loop: flutter suppression, margins, gust load "
                                           "alleviation",
            "methods": [("ase", "flutter_suppression", "open / closed-loop flutter"),
                        ("ase", "margins", "gain / phase margins"),
                        ("ase", "gla", "gust load alleviation"),
                        ("ase", "mimo_margins", "multivariable margins sigma_min(I + L)"),
                        ("ase", "turbulence", "closed-loop continuous turbulence RMS"),
                        ("ase", "response", "closed-loop step / table command response"),
                        ("ase", "force", "closed-loop response to applied forces / store ejection"),
                        ("ase", "matched_filter", "worst gust of each load with the control law"),
                        ("ase", "statespace", "open / closed-loop A, B, C, D export"),
                        ("ase", "flutter_freq", "closed-loop p-k on the tabulated GAFs (no RFA)"),
                        ("ase", "synthesis", "LQR / LQG / H-infinity controller design")]},
    "whirl": {"title": "Whirl flutter", "description": "propeller / rotor whirl flutter of a nacelle on its "
                                                       "pylon",
              "methods": [("whirl", "forward", "rotor axis forward (propeller, airplane mode)"),
                          ("whirl", "upward", "rotor axis upward (rotor, helicopter mode / tilt-rotor)"),
                          ("whirl", "airframe", "rotors on the elastic airframe (wing modes + GAF + rotor "
                                                "gyroscopics / hub derivatives)")]},
    "transient": {"title": "Transient loads (applied forces, store ejection)",
                  "description": "response of the flexible vehicle in flight to force / moment time histories at "
                                 "structural nodes; ejector pulses with the sudden release of a store",
                  "methods": [("transient", "force", "prescribed nodal force / moment time histories"),
                              ("transient", "eject", "store ejection: ejector reaction + mass / weight release")]},
    "frequency": {"title": "Frequency response",
                  "description": "Harmonic force or control input, amplitude and phase",
                  "methods": [("transient", "frequency", "harmonic force / control rotation / prescribed "
                                                          "motion")]},
    "unsteady": {"title": "Unsteady aero", "description": "aerodynamic forces of a prescribed motion, no structural "
                                                          "feedback: GAF table Q(k), indicial and harmonic response",
                 "methods": [("flutter", "gaf", "unsteady GAF table Q(k)"),
                             ("tsd", "gaf", "transonic TSD GAF table"),
                             ("uvlm", "impulsive", "UVLM impulsive start (Wagner)"),
                             ("uvlm", "harmonic", "UVLM harmonic pitch / plunge (lift, thrust)")]},
}


def method_words(model: str, mode: str) -> str:
    """The method as the Job page words it ('Control effectiveness'), never 'trim/control'."""
    for d in TASKS.values():
        for m, md, lab in d["methods"]:
            if m == model and md == mode:
                return lab[:1].upper() + lab[1:]
    return f"The {mode} method of the {model} task"


def task_of(model: str, mode: str) -> str | None:
    for t, d in TASKS.items():
        if any(m == model and md == mode for m, md, _ in d["methods"]):
            return t
    return None


def tasks_payload() -> list[dict]:
    """TASKS with only the methods whose route is registered."""
    out = []
    for t, d in TASKS.items():
        ms = [{"model": m, "mode": md, "label": lab, "needs_free_flying": needs_free_flying(m, md)}
              for m, md, lab in d["methods"]
              if m in ROUTES and md in ROUTES[m].modes]
        if ms:
            out.append({"task": t, "title": d["title"], "description": d["description"], "methods": ms})
    return out


# ----------------------------------------------------------------- resolve
def _edit_distance(a: str, b: str) -> int:
    """Optimal-string-alignment distance (insert, delete, substitute, swap of two neighbours)."""
    d = [[i + j if i * j == 0 else 0 for j in range(len(b) + 1)] for i in range(len(a) + 1)]
    for i in range(1, len(a) + 1):
        for j in range(1, len(b) + 1):
            c = a[i - 1] != b[j - 1]
            d[i][j] = min(d[i - 1][j] + 1, d[i][j - 1] + 1, d[i - 1][j - 1] + c)
            if i > 1 and j > 1 and a[i - 1] == b[j - 2] and a[i - 2] == b[j - 1]:
                d[i][j] = min(d[i][j], d[i - 2][j - 2] + 1)
    return d[-1][-1]


def _typo_of(k: str, known: dict, defaults: dict):
    """(message, hint) when the unknown key ``k`` is a near-miss of a key of this route, else None.

    Near-miss: edit distance 1 for keys of up to 5 characters, 2 for longer ones (one or two typed
    characters wrong / missing / swapped).  A key that some other route knows is not a typo (e.g.
    ``nz`` of the maneuver route in a flutter config): it stays an "unknown key" warning.
    """
    if any(k in r.known_keys for r in ROUTES.values()):
        return None
    lim = 1 if len(k) <= 5 else 2
    best = min(((_edit_distance(k, c), c) for c in known), default=(99, ""))
    stem = k.rstrip("0123456789")
    if stem != k:                                   # indexed key: surfce1 -> surface1
        for name in INDEXED_PATTERNS:
            dd = _edit_distance(stem, name)
            if dd <= (1 if len(stem) <= 5 else 2) and dd < best[0]:
                best = (dd, name + k[len(stem):])
    if best[0] > lim:
        return None
    cand = best[1]
    dv = defaults.get(cand)
    msg = (f"Unknown key {k!r}: did you mean {cand!r}? A misspelt key is never read, so "
           + (f"{cand} would silently keep its default ({dv!r})." if dv is not None
              else f"{cand} would silently be missing."))
    return msg, f"rename the line to: {cand} <value>"


def _choice_rules(pc, vals, spec, mode, rep) -> None:
    """A key with a fixed set of choices that holds something else, when no other check has spoken about it."""
    said = {d.field for d in rep.diagnostics}
    for k, v in pc.values.items():
        if k not in W.CHOICE_DESC or k in W.OPEN_VALUES or k in said or k not in spec.known_keys \
                or k in ("model", "mode", "structure") or not key_is_read(spec, mode, k, vals):
            continue
        ch = tuple(str(x).lower() for x in W.values(k))
        text = str(v).strip().lower()
        if not ch or text in ch or text in W.SAME_CHOICE.get(k, {}) \
                or ({"true", "false"} & set(ch) and text in ("yes", "no", "on", "off", "0", "1")):
            continue
        rep.add("CFG-VALUE-008", Severity.ERROR, W.choice_message(k, v), field_name=k, location=pc.location(k),
                hint=f"{k} {ch[0]}")


def reads_zona7(vals: dict) -> bool:
    """``aero_method auto`` takes zona7 somewhere in this case: a Mach number of ``mach`` or ``mach_list`` above 1, or a
    load survey, whose Mach numbers follow from the speeds of its flight cases."""
    if str(vals.get("aero_method") or "auto").lower() != "auto":
        return False
    ml = vals.get("mach_list")
    machs = [vals.get("mach", 0.0), *(ml if isinstance(ml, (list, tuple)) else [ml])]
    return any(_is_float(m) and float(m) > 1.0 for m in machs) or (
        vals.get("mode") == "survey" and str(vals.get("survey_mach") or "flight").lower() == "flight")


def key_is_read(spec: RouteSpec, mode: str, k: str, vals: dict) -> bool:
    """Whether the route / mode / structure / aero method reads the key (an unread key keeps its default in the
    resolved values, but nothing uses it)."""
    known = spec.known_keys
    used = spec.mode_keys.get(k)
    if used is not None and mode not in used:
        return False
    only = KEY_STRUCTURES.get(k)
    if only and "structure" in known and str(vals.get("structure") or spec.defaults.get("structure")
                                             or "goland").lower() not in only:
        return False
    need = AERO_METHOD_KEYS.get(k)
    if need and "aero_method" in known:
        am = str(vals.get("aero_method", spec.defaults.get("aero_method", "auto"))).lower()
        if am not in need and am != "auto":
            return False
    return True


def resolve(pc: ParsedConfig, report: DiagnosticReport | None = None) -> tuple[dict, DiagnosticReport]:
    """Validate a parsed config against its route; returns (values with defaults, report).  With ``study_key`` the
    values are those of the base case plus ``_study``, and the report covers the cases of the study."""
    if _study.is_study(pc.values):
        return _study.resolve_study(pc, report, _resolve_one)
    return _resolve_one(pc, report)


# path keys that name something the run writes, or that take a name as well as a file
_NOT_INPUT_FILES = {"aero_cache", "gaf_save", "mesh_save", "output_dir", "log_file",
                    "tsd_thickness", "tsd_camber", "tsd_sections"}


def _one_word_rules(pc, vals, known, rep) -> None:
    """A key with a fixed set of choices takes one of them, not a list.  The first one goes on into ``vals`` so that
    the other checks still say something useful."""
    for k in (*W.choice_keys(), "structure", "control"):
        v = vals.get(k)
        if k in W.OPEN_VALUES or known.get(k, ("", ""))[1] != "str" or not isinstance(v, (list, tuple)):
            continue
        first = str(v[0]) if v else ""
        rep.add("CFG-TYPE-001", Severity.ERROR, f"{W.label(k)} takes one choice (got {', '.join(map(str, v))}).",
                field_name=k, location=pc.location(k), hint=f"{k} {first}" + (
                    "   # several that move together: control_link1 name, control, gain, control, gain"
                    if k == "control" else ""))
        vals[k] = first
    # a list of numbers that is 'none' is a list that is not given (a hinge row with 'none' has its own rules)
    from .value_rules import LIST_SHAPES
    for k in LIST_SHAPES:
        if k in vals and not k.startswith("hinge_") and k != "nonlinear_scan" \
                and isinstance(vals[k], str) and vals[k].strip().lower() == "none":
            del vals[k]


def _file_rules(pc, vals, spec, mode, rep) -> None:
    """Every file the run reads exists (a rule of its own of a key has the word first)."""
    named = {d.field for d in rep.diagnostics if d.severity is Severity.ERROR}
    named |= {d.field for d in rep.diagnostics if d.code in ("CFG-KEY-002", "CFG-KEY-003")}      # not read
    named |= set(_lacking(vals, spec.known_keys))
    for k, v in pc.values.items():
        if (spec.known_keys.get(k, ("", ""))[1] != "path" or k in _NOT_INPUT_FILES or k in named
                or not isinstance(v, str) or not key_is_read(spec, mode, k, vals)
                or W.why_unused(k, vals, vals.get("model"))):
            continue
        p = Path(v)
        p = p if p.is_absolute() else pc.base_dir / p
        if not v or not p.exists():
            rep.add("CFG-PATH-001", Severity.ERROR, f"{W.label(k)} not found: {p}.", field_name=k, location=pc.location(k),
                    hint=f"{k} path/to/file   # relative to the config")


_BOOL_WORDS = {"yes": True, "on": True, "1": True, "no": False, "off": False, "0": False}


def _resolve_one(pc: ParsedConfig, report: DiagnosticReport | None = None) -> tuple[dict, DiagnosticReport]:
    """``resolve`` of one case, its altitudes in the atmosphere of the config (key ``atmosphere_file``)."""
    return _atmos.check(_resolve_case, pc, report)


def _resolve_case(pc: ParsedConfig, report: DiagnosticReport | None = None) -> tuple[dict, DiagnosticReport]:
    rep = report or DiagnosticReport()
    rep.extend(pc.diagnostics.diagnostics)
    vals = dict(pc.values)
    model = vals.get("model")
    if model is None:
        rep.add("CFG-REQ-001", Severity.ERROR, "Missing required key 'model'.", field_name="model",
                hint="model flutter   # one of " + ", ".join(ROUTES))
        return vals, rep
    if not isinstance(model, str) or model not in ROUTES:
        rep.add("CFG-ROUTE-001", Severity.ERROR, f"Unknown model {model!r}.", field_name="model",
                location=pc.location("model"), hint="Known: " + ", ".join(ROUTES))
        return vals, rep
    spec = ROUTES[model]
    mode = vals.get("mode")
    if mode is None:
        mode = next(iter(spec.modes))
        vals["mode"] = mode
        rep.add("CFG-DEFAULT-001", Severity.NOTICE, f"mode not given; using default {mode!r}.", field_name="mode")
    if not isinstance(mode, str) or mode not in spec.modes:
        rep.add("CFG-ROUTE-002", Severity.ERROR, f"model {model} has no mode {mode!r}.", field_name="mode",
                location=pc.location("mode"), hint="Modes: " + ", ".join(spec.modes))
        return vals, rep
    known = spec.known_keys
    _one_word_rules(pc, vals, known, rep)
    for k, v in pc.values.items():                  # yes / no / on / off / 1 / 0 say the same as true / false
        if known.get(k, ("", ""))[1] == "bool" and not isinstance(v, bool) and str(v).lower() in _BOOL_WORDS:
            pc.values[k] = vals[k] = _BOOL_WORDS[str(v).lower()]
    for k in pc.values:
        if k in known or any(rx.match(k) for rx, _ in INDEXED_PATTERNS.values()):
            continue
        typo = _typo_of(k, known, spec.defaults)
        if typo:
            rep.add("CFG-KEY-004", Severity.ERROR, typo[0], field_name=k, location=pc.location(k), hint=typo[1])
            continue
        import difflib
        sug = difflib.get_close_matches(k, list(known), n=1)
        rep.add("CFG-KEY-001", Severity.WARNING, f"Unknown key {k!r} for model {model}; it is ignored.",
                field_name=k, location=pc.location(k), hint=f"Did you mean {sug[0]!r}?" if sug else None,
                promote_in_strict=True)
    for k in pc.values:
        used = spec.mode_keys.get(k)
        if used is not None and k in known and mode not in used:
            rep.add("CFG-KEY-003", Severity.WARNING,
                    f"{W.label(k)} is not used by the method '{method_words(model, mode).split(' (')[0]}'; it is ignored"
                    + (f" (the methods that read it: {', '.join(method_words(model, m_).split(' (')[0] for m_ in used)})."
                       if used else "."),
                    field_name=k, location=pc.location(k), hint=f"remove the {k} line")
    used_am = spec.mode_keys.get("aero_method")
    if "aero_method" in known and (used_am is None or mode in used_am):
        am = str(pc.values.get("aero_method", spec.defaults.get("aero_method", "auto"))).lower()
        am_x = "zona7" if reads_zona7(vals) else am            # auto above M 1 = zona7
        for k in pc.values:
            need = AERO_METHOD_KEYS.get(k)
            if vals.get("tsd_increment") and k.startswith("tsd_") and k != "tsd_panel_loads":
                continue
            if need and k in known and am not in need and am_x not in need:
                rep.add("CFG-KEY-003", Severity.WARNING,
                        f"{W.label(k)} is only read with the {W.label('aero_method').lower()} "
                        f"{' / '.join(need)} (here {am}); it is ignored.",
                        field_name=k, location=pc.location(k), hint=f"remove the {k} line")
    deck_failed = None                              # a deck card that could not be read: its keys are missing too
    for key, route in ((_DECK_ASE, "ase"), (_DECK_GLOADS, "gust")):      # ZAERO ASE / GLOADS cards (flaap.io.deck_ase)
        if model == route and vals.get(key) not in (None, "", "none") and key in known \
                and mode in spec.mode_keys.get(key, (mode,)):
            n0 = len(rep.diagnostics)
            _deck_ase(pc, vals, rep, key)
            deck_failed = next((d.code for d in rep.diagnostics[n0:] if d.severity == Severity.ERROR), None)
    from ..io.deck_ase import GROUPS as _DECK_GROUPS
    if "velocity" in spec.required_by_mode.get(mode, ()) and "velocity" not in vals:
        _velocity_from_mach(pc, vals, rep)
    for k in spec.required_by_mode.get(mode, ()):
        if k not in vals and not (k == "command_table" and command_keys(vals)):
            rep.add("CFG-REQ-001", Severity.ERROR, W.required_message(k, known.get(k, ("", ""))[0]),
                    field_name=k, hint=f"{k} <value>   # {known.get(k, ('', ''))[0]}",
                    caused_by=deck_failed if deck_failed and any(k in g for g in _DECK_GROUPS) else None)
    if "units" in vals and unit_system(vals["units"]) in UNIT_SYSTEMS:
        vals["units"] = unit_system(vals["units"])
        for k, x in zip(("length_scale", "mass_scale"), UNIT_SYSTEMS[vals["units"]]):
            if k not in pc.values:
                vals[k] = x
            elif _is_float(pc.values[k]) and abs(float(pc.values[k]) - x) > 1e-6 * x:
                rep.add("CFG-CONFLICT-002", Severity.WARNING,
                        f"{k} {pc.values[k]} overrides units {vals['units']} ({k} {x:g}).",
                        field_name=k, location=pc.location(k), hint=f"remove the {k} line or the units line")
    if vals.get(_DECK_FLUTTER) not in (None, "", "none") and model == "flutter" and mode in _FL_UNSTEADY:
        _deck_flutter(pc, vals, rep)
    at_start = dict(vals)                           # the choices decide which defaults are worth a notice
    for k, d in spec.defaults.items():
        if k not in vals and k in known:
            vals[k] = d
            if key_is_read(spec, mode, k, at_start) \
                    and not ("aero_deck" in pc.values and (k in _SPLINE_KEYS or k == "symmetry")) \
                    and not (k in W.HIDDEN_WHEN_SET and any(o in pc.values for o in W.HIDDEN_WHEN_SET[k])):   # the deck's SYMXZ / SPLINEs; k_list replaces kmax / nk
                rep.add("CFG-DEFAULT-001", Severity.NOTICE, f"{W.label(k)} not given; the default {d!r} is used.",
                        field_name=k)
    if "structure" in known:
        s_eff = str(vals.get("structure") or "goland").lower()
        for k in pc.values:
            only = KEY_STRUCTURES.get(k)
            if only and k in known and s_eff not in only:
                rep.add("CFG-KEY-002", Severity.WARNING,
                        f"{k} is only used by structure {' / '.join(only)}; it is ignored for structure {s_eff}.",
                        field_name=k, location=pc.location(k), hint=f"remove the {k} line")
    # type checks
    for k, v in pc.values.items():
        typ = known.get(k, ("", "any"))[1]
        bad = ((typ == "int" and not (isinstance(v, int) and not isinstance(v, bool)))
               or (typ == "float" and not (isinstance(v, (int, float)) and not isinstance(v, bool)))
               or (typ == "bool" and not isinstance(v, bool))
               or (typ == "vec" and not (isinstance(v, list) and len(v) in (2, 3)))
               or (typ == "path" and not isinstance(v, str)))
        if bad:
            rep.add("CFG-TYPE-001", Severity.ERROR, f"{W.label(k)} should be a {W.TYPE_WORDS.get(typ, typ)} (got {v!r}).",
                    field_name=k, location=pc.location(k), hint=W.type_hint(k, typ))
    from . import value_rules                       # numeric lists, row fields, vectors, signs of list elements
    value_rules.check(pc, known, rep)
    for vfun in spec.validators:
        try:
            vfun(pc, vals, rep)
        except Exception:                           # noqa: BLE001
            # a validator that meets text where it needs a number is a consequence of the type error already
            # reported at that field; any other crash is a defect and stays loud
            if not any(d.code in ("CFG-TYPE-001", "CFG-TYPE-002") for d in rep.diagnostics):
                raise
    _choice_rules(pc, vals, spec, mode, rep)
    _file_rules(pc, vals, spec, mode, rep)
    _name_rules(pc, vals, spec, mode, rep)
    _unused_rules(pc, vals, spec, mode, rep)
    if "output_dir" not in vals:
        stem = pc.source_path.stem if pc.source_path else "run"
        vals["output_dir"] = str(Path("output") / stem)
        rep.add("CFG-DEFAULT-001", Severity.NOTICE, f"{W.label('output_dir')} not given; using {vals['output_dir']}.",
                field_name="output_dir")
    _leave_out_ignored(pc, spec, vals, rep)
    rep.mark_consequences()
    return vals, rep


@lru_cache(maxsize=16)
def _deck_items_missing(path: str, stamp, spc, factors: tuple):
    """What ``spc_set`` / ``fe_factors`` name and the Nastran deck does not have: (key, message, hint) or None.
    Only the answer is kept, not the deck."""
    from ..errors import InputError
    from ..gvt import apply_deck_factors
    from ..io.nastran_fe import _select_set, read_fe_deck
    try:
        deck = read_fe_deck(path)
    except (ValueError, OSError, KeyError, IndexError):          # an unreadable deck has its own messages
        return None
    try:
        if spc is not None:
            _select_set("SPC", spc, deck, deck.spc, deck.spcadd)
        apply_deck_factors(deck, {n: 1.0 for n in factors})
    except InputError as exc:
        return exc.field_name, exc.message, exc.hint
    return None


# the Nastran AESTAT names of the trim variables (flaap.io.nastran_aero._AESTAT_FLAAP), for the advice of a misnamed one
_NASTRAN_TRIM_NAMES = {"ANGLEA": "alpha", "SIDES": "beta", "ROLL": "roll_rate", "PITCH": "pitch_rate",
                       "YAW": "yaw_rate", "URDD3": "nz", "URDD2": "ny", "URDD1": "nx", "URDD4": "roll_accel",
                       "URDD5": "pitch_accel", "URDD6": "yaw_accel"}


def _trim_name_rules(vals, given, add, structure) -> None:
    """trim_free / trim_fixed names that no trim of this case has (CFG-VALUE-011), before the model is built.  The
    controls are known here only from controlN rows (no aero_deck, no preset that brings its own): with them unknown,
    only a Nastran AESTAT name (ANGLEA ...) is reported, with the FLAAP name it stands for."""
    from ..maneuver import BODY_MOTIONS
    from ..trim import STATE_VARIABLES
    from .ase_spec import PRESET_CONTROLS, control_names
    from .trim_ext_spec import force_specs
    try:
        forces = [f["name"] for f in force_specs(vals)]
    except (ValueError, TypeError, KeyError, IndexError):        # the applied_forceN rows have their own messages
        return
    controls = control_names(vals)
    sure = not vals.get("aero_deck") and structure not in PRESET_CONTROLS
    free_accel = ("nz", "ny", "nx", "pitch_accel", "roll_accel", "yaw_accel")      # trim_routes.FREE_ACCEL
    known = [*STATE_VARIABLES, *free_accel, *BODY_MOTIONS, "sway", *forces, *controls]
    for key in ("trim_free", "trim_fixed"):
        if not given(key):
            continue
        x = vals.get(key)
        x = x if isinstance(x, list) else [x]
        names = [str(n) for n in (x[0::2] if key == "trim_fixed" else x) if str(n).strip()]
        low = {k.lower(): k for k in known}
        for n in names:
            if n.lower() in low:
                continue
            nas = _NASTRAN_TRIM_NAMES.get(n.upper())
            if nas:
                add("CFG-VALUE-011", key, f"{W.label(key)}: {n.upper()} is the Nastran name of {nas}; FLAAP calls it {nas}.",
                    f"{key} " + ", ".join(nas if m == n else m for m in (names if key == "trim_free" else [n])))
            elif sure:
                ctl = f"; controls: {', '.join(controls)}" if controls else "; this case has no control surface"
                add("CFG-VALUE-011", key, f"{W.label(key)}: {n!r} is not a trim variable (alpha, beta, the rates "
                    f"roll_rate / pitch_rate / yaw_rate, the load factors nz / ny / nx and the angular accelerations"
                    f"{ctl}).", f"{key} alpha, {controls[0]}" if controls and key == "trim_free" else None)
            break


def _name_rules(pc, vals, spec, mode, rep) -> None:
    """Settings that name something the model does not have, and a wing-body method without a body: found here
    instead of after the model is built."""
    from ..errors import InputError
    from . import builder as B
    from .ase_spec import PRESET_CONTROLS, control_names
    failed = {d.field for d in rep.diagnostics if d.severity is Severity.ERROR}

    def given(k):
        return k in pc.values and k in spec.known_keys and k not in failed and key_is_read(spec, mode, k, vals)

    def add(code, key, msg, hint=None):
        rep.add(code, Severity.ERROR, msg, field_name=key, location=pc.location(key), hint=hint)

    s = str(vals.get("structure") or "none").lower()
    d = vals.get("deflections")
    if given("deflections") and d not in ("none", "", []) and not vals.get("aero_deck") and s not in PRESET_CONTROLS:
        d = d if isinstance(d, list) else [d]
        have = control_names(vals)
        lost = [str(n) for n in d[0::2] if str(n) not in have]
        if len(d) % 2:
            add("CFG-VALUE-011", "deflections", f"{W.label('deflections')}: give pairs of a control name and an angle "
                "in degrees.", f"deflections {have[0] if have else 'flap'}, 2")
        elif lost:
            add("CFG-VALUE-011", "deflections", f"{W.label('deflections')}: there is no control surface {lost[0]!r} "
                f"(controls: {', '.join(have) or 'none'}).",
                f"deflections {have[0]}, 2" if have else "control1 flap, <surface name>, 0.75, 0.5, 0.8   # defines it")
    if str(vals.get("model")) == "trim":
        _trim_name_rules(vals, given, add, s)
    if given("aero_method") and str(vals.get("aero_method")).lower() == "zona6" and "body_method" in spec.known_keys \
            and "body_method" in _lacking(vals, spec.known_keys):
        add("CFG-BODY-017", "body1", f"{W.label('aero_method')} zona6 needs a body, and this model has none.",
            "body1 fuselage, 0, 0, 0, 10, 0.5   # nose, length, radius; or  aero_method dlm  for wings alone")
    if s == "nastran" and (given("spc_set") or given("fe_factors")) and B.nastran_fe_deck(vals, pc.base_dir) \
            and isinstance(vals.get("structure_file"), str) and "structure_file" not in failed:
        p = Path(vals["structure_file"])
        p = p if p.is_absolute() else pc.base_dir / p
        try:
            names = tuple(B.fe_factors(vals)) if given("fe_factors") else ()
            spc = int(vals["spc_set"]) if given("spc_set") else None
            st = p.stat()
        except (InputError, OSError, TypeError, ValueError):
            return
        bad = _deck_items_missing(str(p), (st.st_mtime_ns, st.st_size), spc, names)
        if bad and bad[0] in ("spc_set", "fe_factors"):
            add("CFG-VALUE-011", *bad)


def _unused_rules(pc, vals, spec, mode, rep) -> None:
    """CFG-KEY-003 for a given key that this case does not read although its mode, structure and aerodynamic method
    would: the conditions by which Studio hides a field (:func:`words_spec.why_unused`), and what the model lacks.
    A key with a message of its own is left to that message."""
    known = spec.known_keys
    model = vals.get("model")
    told = [d for d in rep.diagnostics if d.severity is not Severity.NOTICE]
    named = {d.field for d in told}
    text = "\n".join(d.message for d in told)

    def add(k, why):
        rep.add("CFG-KEY-003", Severity.WARNING, f"{W.label(k)}: {why}; it is ignored.", field_name=k,
                location=pc.location(k), hint=f"remove the {k} line")

    lacks = _lacking(vals, known)
    for k in pc.values:
        if (k not in known or k in named or k in ("model", "mode", "structure") or k.startswith("aero_deck")
                or not key_is_read(spec, mode, k, vals)
                or re.search(rf"(?<![A-Za-z_]){re.escape(k)}(?![A-Za-z_])", text)):
            continue
        if k in lacks:
            add(k, lacks[k])
            continue
        if k == "piston_coefficients" and _piston_order_3(pc, vals):
            continue                        # the CAERO5 cards set piston_order 3 when the key is not given
        why = W.why_unused(k, vals, model)
        if why is None or why[1] in ("aero_method", "plots"):       # a rule of its own; a switch that is only turned off
            continue
        if k == "kmax" and "nchord" not in lacks and vals.get("nchord") is None \
                and str(vals.get("structure")).lower() in _file_structures():
            continue                                                # sizes the boxes of the automatic wing
        other = W.label(why[1])
        if why[0] == "needs":
            add(k, f"only read together with {other} ({why[1]}), which is not given")
        elif why[0] == "replaced":
            add(k, f"not used, because {other} ({why[1]}) is given")
        else:
            allowed = [str(x).lower() for x in why[2]]
            add(k, f"not used with {why[1]} {str(why[3]).lower()}" if len(allowed) > 4 else
                f"only read with {why[1]} {' / '.join(allowed)}")


def _file_structures() -> tuple:
    from .builder import _AUTO_SURFACE_STRUCTURES
    return _AUTO_SURFACE_STRUCTURES


def _lacking(vals: dict, known: dict) -> dict[str, str]:
    """{key: reason} of the keys that need something this model does not have: a structure read from a file, a body,
    or a wing whose boxes are not already given by surface rows or an aero deck."""
    from .builder import _AUTO_SURFACE_STRUCTURES, _FILE_READERS
    out = {}
    if vals.get("model") == "transient" and vals.get("mode") != "frequency" \
            and str(vals.get("hinge_dof") or "none").lower() == "none" \
            and not any(INDEXED_PATTERNS["command"][0].match(k) for k in vals):
        for k in ("control_mass", "hinge_inertia", "hinge_static_moment"):
            out[k] = "only read when a control moves (a command row, or hinge_dof)"
    if "structure" not in known:
        return out
    s = str(vals.get("structure") or "none").lower()
    rows = any(INDEXED_PATTERNS["surface"][0].match(k) for k in vals)
    if s not in _FILE_READERS:
        out["structure_file"] = f"structure {s} reads no file"
    if rows or vals.get("aero_deck"):
        for k in ("nchord", "nspan"):
            out[k] = f"the boxes come from {'the surface rows' if rows else 'the aero deck'}"
    if not (vals.get("aero_deck") or any(INDEXED_PATTERNS["body"][0].match(k) for k in vals)
            or (s in _AUTO_SURFACE_STRUCTURES and not rows)):
        for k in _BODY_KEYS:
            out[k] = "the model has no body (a body row, or a fuselage made from the nodes of the structure)"
    return out


def _leave_out_ignored(pc, spec, vals, rep) -> None:
    """A key that the check calls ignored (CFG-KEY-002 / -003) does not reach the run: it has its default, or is not
    there.  Several routes look only at whether a key is given, so without this the message could be wrong.  Of
    numbered rows (loadN) the check names the first; it speaks of all of them."""
    for d in rep.diagnostics:
        k = d.field
        if d.code not in ("CFG-KEY-002", "CFG-KEY-003") or d.severity is not Severity.WARNING \
                or k not in pc.values or k in ("model", "mode"):
            continue
        stem = None if k in spec.known_keys else re.fullmatch(r"([a-z_]+?)\d+", k)
        rows = [x for x in pc.values if re.fullmatch(stem[1] + r"\d+", x)] if stem else [k]
        if k == "units":                                       # and the scales that came from it
            rows += [x for x in ("length_scale", "mass_scale") if x not in pc.values]
        for key in rows:
            vals.pop(key, None)
            if key in spec.defaults:
                vals[key] = spec.defaults[key]


def describe(model: str) -> str:
    spec = ROUTES[model]
    lines = [f"model {model}: {spec.description}", "", "modes:"]
    lines += [f"  {m:<22s}{d}" for m, d in spec.modes.items()]
    req = {m: r for m, r in spec.required_by_mode.items() if r}
    if req:
        lines += ["", "required keys:"] + [f"  mode {m}: {', '.join(r)}" for m, r in req.items()]
    if spec.essential:
        lines += ["", "essential keys:"] + [f"  mode {m}: {', '.join(r)}" for m, r in spec.essential.items()]
    lines += ["", "keys:"]
    for k, (d, t) in spec.known_keys.items():
        dv = spec.defaults.get(k)
        only = spec.mode_keys.get(k)
        lines.append(f"  {k:<26s}{t:<6s}{d}" + (f"  [default {dv}]" if dv is not None else "")
                     + (f"  [modes: {', '.join(only) or 'none'}]" if only is not None else ""))
    lines += ["", "indexed keys:"] + [f"  {n}N  {fmt}" for n, (_, fmt) in INDEXED_PATTERNS.items()]
    return "\n".join(lines)


from .aero_db_spec import register_mode_keys as _aero_db_mode_keys  # noqa: E402
_aero_db_mode_keys(ROUTES)          # (model, mode) use of the GAF-database / AIC-correction keys
from .measured_spec import register as _measured_register  # noqa: E402
_measured_register(ROUTES)          # (model, mode) use of the reference values of aero_derivativeN
from .loads_spec import register as _loads_register  # noqa: E402
_loads_register(ROUTES)             # loads_output / loads_method / critical_load_sets (flaap.loads_net)
from .initial_trim_spec import register as _initial_trim_register  # noqa: E402
_initial_trim_register(ROUTES)      # initial_trim: total loads = trimmed flight + response
from .import_spec import register as _import_register  # noqa: E402
_import_register(ROUTES)            # mass matrix and mode stresses of imported modes: the routes with structural loads
from .stress_spec import register as _stress_register  # noqa: E402
_stress_register(ROUTES)            # element_stress of gust, maneuver, transient and ase / force (flaap.stress_history)
from .gust_spec import register as _gust_register  # noqa: E402
_gust_register(ROUTES)              # gust_shape / gust_ncycles / gust_profile_file / gust_psd / gust_direction
from .uq_spec import register as _uq_register  # noqa: E402
_uq_register(ROUTES)                # flutter mode uq: Monte-Carlo flutter scatter (flaap.uq)
from .synthesis_spec import register as _synthesis_register  # noqa: E402
from .gvt_spec import register as _gvt_register  # noqa: E402
_gvt_register(ROUTES)               # modal modes correlation / update: test modes against the FE model (flaap.gvt)
from .static_spec import register as _static_register  # noqa: E402
_static_register(ROUTES)            # modal mode static: static solution of a Nastran deck's own loads, element stresses
from .heating_spec import register as _heating_register  # noqa: E402
_heating_register(ROUTES)           # aero mode heating: aerodynamic heating (flaap.aero.heating)
_synthesis_register(ROUTES)         # ase mode synthesis: LQR / LQG / H-infinity design (flaap.control_synthesis)
from .freq_spec import register as _freq_register  # noqa: E402
_freq_register(ROUTES)              # transient mode frequency: frequency response to harmonic loads / control / motion
from . import atmosphere_spec as _atmos  # noqa: E402
_atmos.register(ROUTES)             # atmosphere_file: every route with an altitude (flaap.atmosphere_table)

# Plain-language help texts (one source: words_spec.KEY_HELP), applied to every catalogue dict in place.
import sys as _sys  # noqa: E402
from . import uq_spec as _m_uq  # noqa: E402
from . import synthesis_spec as _m_synthesis  # noqa: E402
from . import gvt_spec as _m_gvt  # noqa: E402
from . import (aero_db_spec as _m_aero_db, ase_spec as _m_ase, flutter_spec as _m_flutter,  # noqa: E402
               gust_spec as _m_gust, import_spec as _m_import, loads_spec as _m_loads,
               nonlinear_spec as _m_nl, spline_spec as _m_spline, transient_spec as _m_transient,
               whirl_spec as _m_whirl)
WORDS_CHANGED = W.apply_words(
    [_study, _m_flutter, _m_uq, _m_synthesis, _m_gvt, _m_gust, _m_loads, _m_ase, _m_transient, _m_nl, _m_spline, _m_import,
     _m_aero_db, _m_whirl, _atmos,
     _sys.modules[__name__]],
    [g for _r in ROUTES.values() for g in _r.key_groups])

# Every "path"-typed key of every route is a path key of the parser (one string, case kept, never
# split on commas).  parser.PATH_KEYS is a set shared with Studio, so it is updated in place.
from .parser import PATH_KEYS as _PARSER_PATH_KEYS  # noqa: E402

_PARSER_PATH_KEYS.update(k for _r in ROUTES.values() for k, (_d, _t) in _r.known_keys.items() if _t == "path")
# TSD section keys take names or file paths: one string, case kept (the builders lower-case the names)
_PARSER_PATH_KEYS.update(("tsd_thickness", "tsd_camber", "tsd_sections"))
