"""Write the input files of case 52 (NACA TN 1680 flat-plate forward-swept wings, static divergence).

python validation/52_divergence_static_tn1680/build_inputs.py

Writes into input/:
  config_beam_s1_L*.txt, config_beam_s2_L*.txt   Series 1/2: beam on the elastic axis (Table I EI, GJ) + DLM, root perpendicular to the axis
  config_plate_s1_L*.txt, config_plate_s2_L*.txt Series 1/2: tilted rectangular plate (Nastran CQUAD4 deck in input/decks/), same aero
  config_rootA_s3_L*.txt, config_rootB_s3_L*.txt Series 3: beam clamped at the report's Root A / Root B + DLM on the parallelogram
  config_wall_s3_L*.txt                          Series 3: plate FE, the whole wall line clamped (structure plate)
  config_part5_s3_L*.txt                         Series 3: plate FE, only 5 in of the wall line clamped (clamp_range)
Material: E and G are back-calculated from the (EI)r and (GJ)r printed in Table I (report p. 22), not looked up.
"""
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
INP = os.path.join(HERE, "input")
DECKS = os.path.join(INP, "decks")
IN = 0.0254
PSI = 6894.757
LBIN2 = 4.4482216 * IN * IN       # lb in^2 -> N m^2
RHO_AL = 2768.0                   # kg/m^3 (2024 aluminium, assumed: not stated in the report)
SERIES = {1: dict(b=5.0, L=30.0, t=0.126, GJ=13330.0, EI=8830.0),
          2: dict(b=4.0, L=24.0, t=0.0977, GJ=4980.0, EI=3300.0),
          3: dict(b=5.0, L=30.0, t=0.125, GJ=13050.0, EI=8560.0)}
POINTS = {1: [5.0, 14.7, 30.0, 45.0, 55.9, 63.2], 2: [5.0, 14.7, 30.0, 45.0, 60.0, 69.6], 3: [5.6, 15.5, 30.1, 45.2, 59.7, 74.6]}
EXP = {1: [83.20, 44.21, 26.50, 24.41, 24.84, 26.65], 2: [76.99, 43.10, 26.51, 22.44, 23.36, 23.74],
       3: [79.87, 41.80, 31.72, 28.90, 38.18, 54.62]}


def material(s):
    """E [Pa], nu from (EI)r = E b t^3/12 and (GJ)r = G b t^3/3 (plate-strip definitions)."""
    t3 = s["t"] ** 3
    G = s["GJ"] / (s["b"] * t3 / 3.0)
    E = s["EI"] / (s["b"] * t3 / 12.0)
    return E * PSI, E / (2 * G) - 1.0


def f8(x):
    if isinstance(x, int):
        return str(x).rjust(8)
    if x == 0:
        return "0.".rjust(8)
    if 1e-2 <= abs(x) < 1e4:
        for dec in range(6, -1, -1):
            st = f"{x:.{dec}f}"
            if len(st) <= 8:
                return st.rjust(8)
    for dig in range(5, -1, -1):
        m, e = f"{x:.{dig}E}".split("E")
        st = f"{m}E{int(e)}"
        if len(st) <= 8:
            return st.rjust(8)
    raise ValueError(x)


def _w(name, text):
    os.makedirs(INP, exist_ok=True)
    with open(os.path.join(INP, name), "w", newline="\n") as f:
        f.write(text)


def tilted_surfaces(s, lam, nchord, nspan_tot):
    """Three streamwise-strip surfaces that tile the tilted rectangle (LE root corner on the wall)."""
    lr = math.radians(lam)
    ca, sa = math.cos(lr), math.sin(lr)
    c, L = s["b"] * IN, s["L"] * IN
    cd, ad = (ca, sa), (-sa, ca)
    y1, y2, cr = c * sa, L * ca, c / ca
    D = (L * ad[0], L * ad[1])
    Cc = (D[0] + c * cd[0], D[1] + c * cd[1])
    tot = y1 + (y2 - y1) + y1
    n1 = max(3, round(nspan_tot * y1 / tot))
    n2 = max(4, round(nspan_tot * (y2 - y1) / tot))
    return [f"surface1 root_tri, 0.0, 0.0, 0.0, 0.0, {-y1 * sa / ca:.6f}, {y1:.6f}, 0.0, {cr:.6f}, {nchord}, {n1}",
            f"surface2 body, {-y1 * sa / ca:.6f}, {y1:.6f}, 0.0, {cr:.6f}, {D[0]:.6f}, {y2:.6f}, 0.0, {cr:.6f}, {nchord}, {n2}",
            f"surface3 tip_tri, {D[0]:.6f}, {y2:.6f}, 0.0, {cr:.6f}, {Cc[0]:.6f}, {Cc[1]:.6f}, 0.0, 0.0, {nchord}, {n1}"]


def write_beam12(ser, lam):
    s = SERIES[ser]
    lr = math.radians(lam)
    ca, sa = math.cos(lr), math.sin(lr)
    c = s["b"] * IN
    t = s["t"] * IN
    cs = c / ca
    m = RHO_AL * c * t
    Ip = RHO_AL * (c ** 3 * t + c * t ** 3) / 12
    root = (c / 2 * ca, c / 2 * sa)          # root-edge midpoint = beam root (EA at mid-chord)
    dx, dy = root[0] - 0.5 * cs, root[1]
    surf = tilted_surfaces(s, lam, 16, 64)
    name = f"beam_s{ser}_L{lam:05.1f}"
    txt = (f"% NACA TN 1680 Series {ser}, -Lambda {lam} deg: beam on the elastic axis (Table I (EI)r, (GJ)r) + DLM, k = 0, Mach 0;\n"
           f"% root edge perpendicular to the axis, root-edge midpoint = beam root; aero on the tilted rectangle (3 streamwise strips)\n"
           f"% Reference: input/reference_tn1680.txt (TN 1680 Table I, report p. 22).\n"
           f"model trim\nmode divergence\ntitle TN1680 S{ser} -{lam} beam+DLM\n"
           f"structure beam\nbeam_span {s['L'] * IN:.6f}\nbeam_chord {cs:.6f}\nbeam_ea 0.5\n"
           f"beam_ei {s['EI'] * LBIN2:.6e}\nbeam_gj {s['GJ'] * LBIN2:.6e}\nbeam_mass {m:.6e}\nbeam_inertia {Ip:.6e}\n"
           f"beam_sweep {-lam}\nnelem 40\nnmodes 12\nstruct_translate {dx:.6f}, {dy:.6f}, 0.0\n"
           f"symmetry symmetric\n" + "\n".join(surf) + f"\nbref {c / 2:.6f}\nmach 0\ndensity 1.225\nplots false\n"
           f"output_dir ../output/{name}\n")
    _w(f"config_{name}.txt", txt)


def write_plate12(ser, lam, nc=8, na=48):
    s = SERIES[ser]
    lr = math.radians(lam)
    c, L = s["b"] * IN, s["L"] * IN
    E, nu = material(s)
    ca, sa = math.cos(lr), math.sin(lr)
    cd, ad = (ca, sa), (-sa, ca)
    name = f"plate_s{ser}_L{lam:05.1f}"
    nid = lambda i, j: 1 + j * (nc + 1) + i
    lines = [f"$ TN1680 series {ser} -Lambda {lam} deg forward; tilted rectangle {s['b']:g} x {s['L']:g} x {s['t']:g} in",
             "SOL 103", "CEND", "SPC = 1", "METHOD = 1", "BEGIN BULK"]
    for j in range(na + 1):
        for i in range(nc + 1):
            u, v = i / nc * c, j / na * L
            lines.append("GRID    " + f8(nid(i, j)) + "        " + f8(u * cd[0] + v * ad[0]) + f8(u * cd[1] + v * ad[1]) + f8(0.0))
    k = 1
    for j in range(na):
        for i in range(nc):
            lines.append("CQUAD4  " + f8(k) + f8(1) + f8(nid(i, j)) + f8(nid(i + 1, j)) + f8(nid(i + 1, j + 1)) + f8(nid(i, j + 1)))
            k += 1
    lines.append("SPC1    " + f8(1) + f8(123456) + f8(nid(0, 0)) + "THRU    " + f8(nid(nc, 0)))
    lines += ["PSHELL  " + f8(1) + f8(1) + f8(s["t"] * IN) + f8(1),
              "MAT1    " + f8(1) + f8(E) + "        " + f8(nu) + f8(RHO_AL),
              "EIGRL   " + f8(1) + "        " + "        " + f8(16), "ENDDATA"]
    os.makedirs(DECKS, exist_ok=True)
    with open(os.path.join(DECKS, name + ".bdf"), "w", newline="\n") as f:
        f.write("\n".join(lines) + "\n")
    surf = tilted_surfaces(s, lam, 16, 64)
    txt = (f"% NACA TN 1680 Series {ser}, -Lambda {lam} deg: tilted rectangular plate (CQUAD4 {nc} x {na}), root edge clamped perpendicular to the axis, + DLM\n"
           f"% E, nu from Table I (EI)r, (GJ)r; density {RHO_AL} kg/m^3 assumed (not in the report; no effect on q_D).\n"
           f"model trim\nmode divergence\ntitle TN1680 S{ser} -{lam} plate+DLM\n"
           f"structure nastran\nstructure_file decks/{name}.bdf\nunits si\nsymmetry symmetric\n" + "\n".join(surf) +
           f"\nbref {c / 2:.6f}\nnmodes 16\nmach 0\ndensity 1.225\nplots false\noutput_dir ../output/{name}\n")
    _w(f"config_{name}.txt", txt)


def write_s3_beam(lam, root):
    s = SERIES[3]
    lr = math.radians(lam)
    c = s["b"] * IN
    t = s["t"] * IN
    cs = c / math.cos(lr)
    xt, yt = -s["L"] * IN * math.sin(lr), s["L"] * IN * math.cos(lr)
    if root == "A":                    # perpendicular to the axis through the EA / wall point: full length L = 30 in
        span, tr = s["L"], (0.0, 0.0)
    else:                              # Root B: perpendicular through the innermost leading-edge point, L_B = L - (b/2) tan(lam)
        d = s["b"] / 2 * math.tan(lr)
        span, tr = s["L"] - d, (-d * IN * math.sin(lr), d * IN * math.cos(lr))
    m = RHO_AL * c * t
    Ip = RHO_AL * (c ** 3 * t + c * t ** 3) / 12
    name = f"root{root}_s3_L{lam:05.1f}"
    txt = (f"% NACA TN 1680 Series 3, -Lambda {lam} deg: beam on the elastic axis (Table I (EI)r, (GJ)r) clamped at the report's Root {root} + DLM\n"
           f"% on the parallelogram wing (root on the wall, tip streamwise). Reference: input/reference_tn1680.txt (Table I, report p. 22).\n"
           f"model trim\nmode divergence\ntitle TN1680 S3 -{lam} Root {root}\n"
           f"structure beam\nbeam_span {span * IN:.6f}\nbeam_chord {cs:.6f}\nbeam_ea 0.5\n"
           f"beam_ei {s['EI'] * LBIN2:.6e}\nbeam_gj {s['GJ'] * LBIN2:.6e}\nbeam_mass {m:.6e}\nbeam_inertia {Ip:.6e}\n"
           f"beam_sweep {-lam}\nnelem 40\nnmodes 12\nstruct_translate {tr[0]:.6f}, {tr[1]:.6f}, 0.0\n"
           f"symmetry symmetric\nsurface1 wing, 0.0, 0.0, 0.0, {cs:.6f}, {xt:.6f}, {yt:.6f}, 0.0, {cs:.6f}, 24, 48\n"
           f"bref {c / 2:.6f}\nmach 0\ndensity 1.225\nplots false\noutput_dir ../output/{name}\n")
    _w(f"config_{name}.txt", txt)


def write_s3_plate(lam, part_in=None):
    s = SERIES[3]
    lr = math.radians(lam)
    c = s["b"] * IN
    cs = c / math.cos(lr)
    xt, yt = -s["L"] * IN * math.sin(lr), s["L"] * IN * math.cos(lr)
    E, nu = material(s)
    tag = "wall" if part_in is None else f"part{part_in:g}"
    name = f"{tag}_s3_L{lam:05.1f}"
    clamp = "clamp y, 0\n"
    note = "the whole wall line y = 0 is clamped"
    if part_in is not None:
        lo, hi = cs / 2 - part_in * IN / 2, cs / 2 + part_in * IN / 2
        clamp += f"clamp_range {lo:.6f}, {hi:.6f}\n"
        note = f"only {part_in:g} in of the wall line, centred on the elastic-axis point, is clamped (clamp_range; the length is an assumption, not in the report)"
    txt = (f"% NACA TN 1680 Series 3, -Lambda {lam} deg: parallelogram plate 5 x 30 x 0.125 in (FE 24 x 36), {note}; DLM Mach 0, k = 0.\n"
           f"% E, nu from Table I (EI)r, (GJ)r. Reference: input/reference_tn1680.txt (Table I, report p. 22).\n"
           f"model trim\nmode divergence\ntitle TN1680 S3 -{lam} {tag}\n"
           f"structure plate\nplate_root_le 0.0, 0.0, 0.0\nplate_root_chord {cs:.6f}\nplate_tip_le {xt:.6f}, {yt:.6f}, 0.0\n"
           f"plate_tip_chord {cs:.6f}\nplate_nchord 24\nplate_nspan 36\nthickness {s['t'] * IN:.6f}\nmaterial custom\n"
           f"young {E:.6e}\npoisson {nu:.5f}\nmaterial_density {RHO_AL}\n{clamp}nmodes 16\n"
           f"symmetry symmetric\nsurface1 wing, 0.0, 0.0, 0.0, {cs:.6f}, {xt:.6f}, {yt:.6f}, 0.0, {cs:.6f}, 24, 48\n"
           f"bref {c / 2:.6f}\nmach 0\ndensity 1.225\nplots false\noutput_dir ../output/{name}\n")
    _w(f"config_{name}.txt", txt)


def main():
    for ser in (1, 2):
        for lam in POINTS[ser]:
            write_beam12(ser, lam)
            write_plate12(ser, lam)
    for lam in POINTS[3]:
        write_s3_beam(lam, "A")
        write_s3_beam(lam, "B")
        write_s3_plate(lam)
        write_s3_plate(lam, 5.0)
    print(len([f for f in os.listdir(INP) if f.startswith("config_")]), "configs written to", INP)


if __name__ == "__main__":
    main()
