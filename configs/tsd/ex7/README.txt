configs/tsd/ex7 - real wing sections in the TSD mean flow
=========================================================

What it shows
  A swept, tapered wing (root chord 1.2 m, tip chord 0.6 m, semi-span 4 m) at M 0.8, alpha 1 deg, run with the
  lifting TSD solver.  The section is not one analytic name for the whole span: tsd_sections gives it at three
  span stations (eta = 0 root, 0.4, 1 tip; z_u and z_l are blended linearly in eta in between):

      tsd_sections  0 root.dat  0.4 mid.dat  1 tip.dat

  root.dat  NACA 2412 (thick, cambered)  - one loop: trailing edge, upper surface, leading edge, lower surface
  mid.dat   NACA 1410                    - two blocks: upper surface leading edge -> trailing edge, then lower
                                           surface, with a name line and a "80. 80." point-count line
  tip.dat   NACA 0008 (thin, symmetric)  - one loop

Where the files come from
  make_sections.py writes the three files from FLAAP's own analytic NACA 4-digit formulas
  (flaap.aero.tsd.naca4_thickness and flaap.aero.tsd_lifting.naca4_camber), 80 points per side, cosine spacing.
  No data from outside this repository is used.  Run it again to regenerate them:
      python make_sections.py

Configs
  config_wing_sections.txt        the section files (the example)
  config_wing_sections_names.txt  the same wing with the section names naca2412 / naca1410 / naca0008 instead
                                  of the files (reference; validation/benchmarks.txt compares the two, level
                                  consistency: same formulas, so the difference is only the interpolation of
                                  the 80-point files)

Section file layouts accepted (decided from the data, not from the file name)
  loop   : trailing edge -> upper -> leading edge -> lower -> trailing edge ("Selig")
  blocks : upper leading edge -> trailing edge, lower leading edge -> trailing edge ("Lednicer")
  An optional first name line and an optional point-count line are skipped.  The leading edge is the point
  farthest from the trailing-edge midpoint.  A chord line that is not along x is rotated back and the removed
  angle is reported (log line and result key tsd_section_removed_incidence_deg, positive nose up): enter that
  angle as twist / incidence of the surface, it is not applied to the mean flow.
  Paths in tsd_sections / tsd_thickness / tsd_camber are relative to the folder of the config.

Limits
  Small-disturbance, inviscid: the section enters only through the thin-wing wall slopes (thickness and camber
  slope at each wing node); the blunt leading edge is not resolved (slope evaluated at the solver's wing nodes,
  chord fraction >= about 0.05); no boundary layer, so supercritical sections are not represented as designed.
