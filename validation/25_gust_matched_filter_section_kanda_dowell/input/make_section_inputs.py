"""Writes the modal file and the config files of the 2-D typical section (Kanda & Dowell, JAXA-RR-04-012, sec 4.1).

The section of the report is a uniform plate: m = 35.21 kg/m, I_alpha = b^2 m/3, S_alpha = 0 (elastic axis and centre
of gravity at mid-chord), flap hinge at a = 0.5 (3/4 chord), flap I_beta = b^2 m/48 and S_beta = b m/16, i.e. a uniform
flap of 1/4 of the chord and 1/4 of the mass (m/4; it gives both S_beta and I_beta).  FLAAP models it as a rectangular wing of
large aspect ratio AR (full span / chord) with spanwise-uniform plunge and pitch modes (modal file), a hinged flap over
the whole span (hinge_dof) and DLM aerodynamics; the half wing is modelled (symmetric).

usage: python -X utf8 make_section_inputs.py        (writes next to this script)
"""
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

b, m = 1.143, 35.21
c = 2 * b
Ia = b * b * m / 3
wh, wa, wb = 29.09, 80.00, 60.0
rho, U = 1.2256, 28.6
L_src, sig_src = 762.0, 1.0


def write_modes(AR, path, ny=10):
    s = AR * c / 2                                   # half span [m]
    ys = np.linspace(0, s, ny + 1)
    xs = [0.0, b, c]                                 # leading edge, mid-chord (elastic axis, e = 0), trailing edge
    nodes = [(x, y) for y in ys for x in xs]
    lines = ["units           si", f"# 2-D section as a half wing: AR (full span / chord) = {AR:g}, half span {s:.4f} m",
             "# mode 1 plunge (uz = 1), mode 2 pitch about mid-chord (uz = -(x - b) theta, nose-up positive); flap locked",
             "# generalized mass of the half wing: m s and I_alpha s; frequencies omega_h / 2 pi, omega_alpha / 2 pi",
             "table modes", "  mode  label  freq_hz  gen_mass",
             f"  1  \"plunge\"  {wh / (2 * np.pi):.10f}  {m * s:.8g}",
             f"  2  \"pitch\"  {wa / (2 * np.pi):.10f}  {Ia * s:.8g}", "end", "table nodes", "  node  x  y  z  id"]
    for i, (x, y) in enumerate(nodes, 1):
        lines.append(f"  {i}  {x:.6f}  {y:.6f}  0.0  {i}")
    lines.append("end")
    for k in (1, 2):
        lines += [f"table shape.{k}", "  node  ux  uy  uz  rx  ry  rz"]
        for i, (x, y) in enumerate(nodes, 1):
            uz = 1.0 if k == 1 else -(x - b)
            ry = 0.0 if k == 1 else 1.0
            lines.append(f"  {i}  0  0  {uz:.8f}  0  {ry:.1f}  0")
        lines.append("end")
    open(path, "w", encoding="utf-8").write("\n".join(lines) + "\n")
    return s, nodes


def write_check_config(AR, nspan, nchord, name):
    """Config that only builds the DLM GAF table of the section (k list as below) and saves it (2-D check)."""
    s = AR * c / 2
    kl = "0, 0.05, 0.1, 0.2, 0.4, 0.7, 1.0, 1.5, 2.0, 3.0, 4.5, 6.0, 8.0"
    t = [f"% FLAAP config - 2-D check of the DLM section model (GAF table): AR {AR}, {nchord} x {nspan} boxes",
         "model                 gust", "mode                  matched_filter", f"title                 DLM section AR {AR}, {nchord} x {nspan}",
         "structure             modal_txt", f"structure_file        section_modes_AR{AR}.txt", "nmodes                2",
         "symmetry              symmetric", "mach                  0.0", "aero_method           dlm",
         f"surface1              wing, 0.0, 0.0, 0.0, 2.286, 0.0, {s:.4f}, 0.0, 2.286, {nchord}, {nspan}",
         "control1              flap, wing, 0.75, 0.0, 1.0", "hinge_dof             flap", "hinge_frequency       9.549296586",
         f"control_mass          {m / 4 * s:.5f}", "bref                  1.143", "density               1.2256", "velocity              28.6",
         f"k_list                {kl}", "turbulence_method     direct", "turbulence_length     1.2170694630544279",
         "turbulence_intensity  2.8221816584134385", "response_nodes        2", "response_dofs         uz", "matched_loads         node2.uz",
         "plots                 false", f"gaf_save              ../output/gaf_{name}.txt", f"output_dir            ../output/gafcheck_{name}"]
    open(os.path.join(HERE, f"config_gafcheck_{name}.txt"), "w", encoding="utf-8").write("\n".join(t) + "\n")


if __name__ == "__main__":
    for AR, ny, nx, name in ((50, 25, 12, "AR50"), (200, 100, 12, "AR200"), (100, 100, 12, "AR100_ny100"), (100, 50, 20, "AR100_nx20"), (100, 50, 12, "AR100_k13")):
        write_check_config(AR, ny, nx, name)
    for AR in (25, 50, 100, 200):
        s, nodes = write_modes(AR, os.path.join(HERE, f"section_modes_AR{AR}.txt"))
        print(AR, "half span", s, "nodes", len(nodes))
