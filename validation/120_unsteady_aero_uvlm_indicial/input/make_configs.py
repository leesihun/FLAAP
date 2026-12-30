"""Write the FLAAP configs of case 120 (UVLM indicial lift of finite wings).

    python -I make_configs.py            (run from anywhere; files go next to this script)

Wings (unit: root chord c0 = 1 m, so that s = 2 U t / c0 is the distance in half root chords of the sources):
  rect4, rect6  rectangular, aspect ratio 4 and 6 (span = A c0)
  ell3,  ell6   elliptic planform, aspect ratio 3 and 6, straight quarter-chord line, made of NSEG trapezoids
                (chord at the break points = ellipse; break points cluster toward the tip)
Each wing in two runs: impulsive (angle step, alpha 1 deg) and gust (sharp-edged gust, alpha 0).
Extra runs for the consistency part: the same with other grids / time steps / wake lengths (see SENS).
"""
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
U = 10.0            # m/s (only scales time; incompressible)
RHO = 1.225
C0 = 1.0
NSEG = 12           # trapezoids of the elliptic half wing


def surfaces_rect(A, nchord, nspan):
    return [f"surface1     wing, 0.0, 0.0, 0.0, {C0}, 0.0, {A * C0 / 2}, 0.0, {C0}, {nchord}, {nspan}"]


def surfaces_ell(A, nchord, nspan_seg):
    # elliptic wing: area = pi b c0 / 4, A = b^2 / S = 4 b / (pi c0)  ->  b = pi A c0 / 4
    b = math.pi * A * C0 / 4.0
    th = [0.5 * math.pi * i / NSEG for i in range(NSEG + 1)]
    ys = [0.5 * b * math.sin(t) for t in th]
    cs = [C0 * math.cos(t) for t in th]
    cs[-1] = 1e-3 * C0                      # a tip chord of exactly 0 is a degenerate box
    xs = [0.25 * (C0 - c) for c in cs]      # quarter-chord line straight at x = c0 / 4
    lines = []
    for i in range(NSEG):
        lines.append(f"surface{i + 1}     seg{i + 1}, {xs[i]:.6f}, {ys[i]:.6f}, 0.0, {cs[i]:.6f}, "
                     f"{xs[i + 1]:.6f}, {ys[i + 1]:.6f}, 0.0, {cs[i + 1]:.6f}, {nchord}, {nspan_seg}")
    return lines


def write(name, planform, A, mode, nchord, nspan, ds, send, wake=None, gust=False, title=""):
    """ds = distance step in half root chords, send = run length in half root chords."""
    dt = ds * C0 / (2.0 * U)
    t_end = send * C0 / (2.0 * U)
    lines = [f"% FLAAP config - case 120: {title}",
             "% s = 2 U t / c0 (half root chords). Reference: see ../README.md",
             "model        uvlm",
             f"mode         {mode}",
             f"title        {title}",
             "symmetry     symmetric"]
    if planform == "rect":
        lines += surfaces_rect(A, nchord, nspan)
    else:
        lines += surfaces_ell(A, nchord, nspan)
    lines += [f"velocity     {U}", f"density      {RHO}"]
    if gust:
        lines += ["gust_shape   sharp", "gust_velocity 0.1", "alpha        0.0"]
    else:
        lines += ["alpha        1.0"]
    lines += [f"dt           {dt:.8g}", f"t_end        {t_end:.8g}"]
    if wake is not None:
        lines += [f"wake_length  {wake}"]
    lines += [f"output_dir   ../output/{name}"]
    with open(os.path.join(HERE, f"config_{name}.txt"), "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines) + "\n")


def write_steady(name, planform, A, nchord, nspan, title):
    lines = [f"% FLAAP config - case 120: {title}", "model        uvlm", "mode         steady", f"title        {title}",
             "symmetry     symmetric"]
    lines += surfaces_rect(A, nchord, nspan) if planform == "rect" else surfaces_ell(A, nchord, nspan)
    lines += ["mach         0.0", "alphas       0, 2, 3", f"output_dir   ../output/{name}"]
    with open(os.path.join(HERE, f"config_{name}.txt"), "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines) + "\n")


WINGS = {"rect4": ("rect", 4, 8, 16), "rect6": ("rect", 6, 8, 24),
         "ell3": ("ell", 3, 8, 2), "ell6": ("ell", 6, 8, 2)}
DS = 0.25        # half root chords per step (base)
SEND = 24.0      # half root chords run length

if __name__ == "__main__":
    for key, (pf, A, nc, ns) in WINGS.items():
        write(f"{key}_impulsive", pf, A, "impulsive", nc, ns, DS, SEND, title=f"{key} impulsive start alpha 1 deg")
        write(f"{key}_gust", pf, A, "gust", nc, ns, DS, SEND, gust=True, title=f"{key} sharp-edged gust", )
        write_steady(f"{key}_steady", pf, A, nc, ns, f"{key} steady VLM")
        write_steady(f"sens_{key}_steady_fine", pf, A, 16, ns * 2, f"{key} steady VLM, nchord 16, nspan x2")
    # consistency runs (impulsive; rect4 full set, ell3 the cheaper ones only - an ell run takes ~6 min at base settings)
    for key in ("rect4", "ell3"):
        pf, A, nc, ns = WINGS[key]
        full = key == "rect4"
        if full:
            write(f"sens_{key}_ds0125", pf, A, "impulsive", nc, ns, 0.125, SEND, title=f"{key} dt half")
            write(f"sens_{key}_nc12", pf, A, "impulsive", 12, ns, DS, SEND, title=f"{key} nchord 12")
            ns2 = ns * 3 // 2
            write(f"sens_{key}_span{ns2}", pf, A, "impulsive", nc, ns2, DS, SEND, title=f"{key} span grid x1.5")
        write(f"sens_{key}_ds05", pf, A, "impulsive", nc, ns, 0.5, SEND, title=f"{key} dt double")
        write(f"sens_{key}_nc4", pf, A, "impulsive", 4, ns, DS, SEND, title=f"{key} nchord 4")
        ns3 = max(ns // 2, 1)
        write(f"sens_{key}_span{ns3}", pf, A, "impulsive", nc, ns3, DS, SEND, title=f"{key} span grid x0.5")
        write(f"sens_{key}_wake5", pf, A, "impulsive", nc, ns, DS, SEND, wake=5, title=f"{key} wake 5 chords")
    # gust: finer chordwise grid with the matching time step (rect4 only), run length 12 half chords
    write("sens_rect4_gust_nc16", "rect", 4, "gust", 16, 16, 0.125, 12.0, gust=True, title="rect4 gust nchord 16")
    write("sens_rect4_gust_nc4", "rect", 4, "gust", 4, 16, 0.5, 12.0, gust=True, title="rect4 gust nchord 4")
    print("done")
