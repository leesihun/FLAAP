"""Write bact_modes.txt: the rigid BACT wing on the pitch-and-plunge apparatus as a two-mode modal model.

Source: Waszak, AIAA 96-3437, Table 1 (page 7 of the PDF) and Scott et al., AIAA 97 (NTRS 20040105534) Fig. 2 / text
(chord 16 in, span 32 in).  Nothing here is tuned.

Mode 1 = plunge (z = 1 m everywhere), mode 2 = pitch about the mid-chord shear centre (z = -(x - x_ea) per rad,
nose-up positive).  The coupling s_h_theta = 0.0142 slug ft of Table 1 (c.g. 0.7 mm behind the pitch axis) is not
represented: a diagonal generalized mass is used (plunge 6.08 slug, pitch 2.80 slug ft^2).

Run:  python make_bact_modes.py   (writes bact_modes.txt next to this file)
"""
import math
from pathlib import Path

SLUG = 14.5939029          # kg per slug
FT = 0.3048                # m
IN = 0.0254

chord = 16 * IN            # 0.4064 m
span = 32 * IN             # 0.8128 m
x_ea = 0.5 * chord         # shear centre = mid-chord (Waszak p. 7: "located at the mid-chord point")

m = 6.08 * SLUG                    # Table 1: plunge generalized mass
I_theta = 2.80 * SLUG * FT ** 2    # Table 1: pitch generalized mass (slug ft^2)
w_h, w_t = 21.01, 32.72            # Table 1: in-vacuo plunge / pitch frequency [rad/s]

xs = [0.0, 0.5 * chord, chord]
ys = [0.0, 0.5 * span, span]
nodes = [(x, y) for y in ys for x in xs]

L = ["kind            modes", "title           BACT rigid wing on PAPA: plunge and pitch", "name            bact_papa",
     "structure       modal_txt", "n_modes         2", f"n_nodes         {len(nodes)}",
     "node_numbering  1-based", "", "table modes", "  mode label freq_hz omega_rad_s gen_mass",
     f'     1 "plunge" {w_h / 2 / math.pi:.10g} {w_h:.10g} {m:.10g}',
     f'     2 "pitch" {w_t / 2 / math.pi:.10g} {w_t:.10g} {I_theta:.10g}', "end", "", "table nodes",
     "  node x y z id"]
for i, (x, y) in enumerate(nodes, 1):
    L.append(f"  {i} {x:.10g} {y:.10g} 0 {i}")
L += ["end", "", "table shape.1", "  node ux uy uz"]
for i, (x, y) in enumerate(nodes, 1):
    L.append(f"  {i} 0 0 1")
L += ["end", "", "table shape.2", "  node ux uy uz"]
for i, (x, y) in enumerate(nodes, 1):
    L.append(f"  {i} 0 0 {-(x - x_ea):.10g}")
L += ["end", ""]
out = Path(__file__).with_name("bact_modes.txt")
out.write_text("\n".join(L), encoding="utf-8")
print("wrote", out, f"m={m:.5f} kg  I={I_theta:.5f} kg m^2")
