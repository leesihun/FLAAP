"""CROP wing-body (ZAERO example crop.inp) grid study of the subsonic flutter speed.

make_cfg() writes a zona6 config with the given wing grid (nc x ns), body grid (na axial x nb full-circle
panels) and the Mach list; run() starts it with the launcher; rows() reads V_f(M) (flutter speed at the
fixed density of the ZAERO example, boundary of mode 1) from curves_machlist_pk.txt.

Usage: python -X utf8 crop_convergence.py <name> <nc> <ns> <na> <nb> [mach,mach,...] [extra key=value ...]
"""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))                       # <case>/input
CASE = os.path.abspath(os.path.join(HERE, ".."))
REPO = os.path.abspath(os.path.join(CASE, "..", ".."))
OUT = os.environ.get("CROP_CONV_DIR", os.path.join(CASE, "output", "convergence_runs"))
IN = 0.0254
SEG_X = np.array([0, 20, 40, 60, 80, 100, 120, 140, 160, 180, 200], float) * IN
SEG_R = np.array([0, 17, 25, 28, 29.5, 30, 30, 30, 30, 30, 30], float) * IN


def profile(na):
    """SEGMESH 201 (crop.inp:70-82) is piecewise linear in x: sample it at the na+1 axial stations."""
    x = np.linspace(0, 5.08, na + 1)
    # the stations of the ZAERO SEGMESH are always kept (they are kinks of the profile)
    x = np.unique(np.round(np.concatenate([x, SEG_X]), 9))
    return x, np.interp(x, SEG_X, SEG_R)


def make_cfg(name, nc, ns, na, nb, machs, extra=None, carry="auto", spline="spline.bdf"):
    extra = extra or {}
    x, r = profile(na)
    rel = os.path.relpath(HERE, os.path.join(OUT, name)).replace("\\", "/")
    L = ["model flutter", "mode pk", "structure nastran", f"structure_file {rel}/zaero/crop.f06",
         "units in_lbf_s", "struct_mirror x", "struct_rotate z, -90", "symmetry symmetric", "nmodes 5",
         "damping 0", "mach 0.95",
         f"surface1 wing_101, 0.0, 0.762, 0.0, 2.54, 1.27, 2.54, 0.0, 1.27, {nc}, {ns}",
         f"spline_bulk {rel}/{spline}", "spline_scope surface", "bref 1.27", "aero_method zona6",
         "body1 body_201, -2.54, 0, 0, 5.08, 0.762, ellipsoid, 20000",
         "body_sections1 profile, " + ", ".join(f"{a:.9g}, {b:.9g}" for a, b in zip(x, r)),
         f"body_n_axial {na}", f"body_n_circ {nb}", "body_caps no", f"body_carry {carry}",
         "speed_of_sound 340.27872", "k_list 0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.5, 2.0, 2.5, 3.0",
         "density 1.2245400724849185", "velocities 175, 410, 45", "output_dir .", "plots false", "animation false",
         "sweep mach", "mach_list " + ",".join(f"{m:g}" for m in machs), "refine_matched_mach false"]
    for k, v in extra.items():
        L = [ln for ln in L if ln.split()[0] != k]
        L.append(f"{k} {v}")
    d = os.path.join(OUT, name)
    os.makedirs(d, exist_ok=True)
    p = os.path.join(d, "cfg.txt")
    open(p, "w", encoding="utf-8").write("\n".join(L) + "\n")
    return p


def run(name):
    d = os.path.join(OUT, name)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    with open(os.path.join(d, "run.log"), "w") as f:
        subprocess.run([sys.executable, "-X", "utf8", os.path.join(REPO, "FLAAP_main.py"), "--config",
                        os.path.join(d, "cfg.txt")], stdout=f, stderr=subprocess.STDOUT, cwd=REPO, env=env)
    return rows(name)


def rows(name):
    from flaap.io.results_txt import read_result
    p = os.path.join(OUT, name, "curves_machlist_pk.txt")
    if not os.path.exists(p):
        return None
    d = read_result(p)
    return {float(r["mach"]): (float(r["V_f"]), float(r["f_f"]), int(r["mode"]), r.get("matched_status")) for r in
            d["meta"]["rows"] if r.get("V_f") is not None}   # a Mach with no flutter in the speed range (kind unstable-at-start) has V_f nan -> left out


if __name__ == "__main__":
    sys.path.insert(0, REPO)
    name, nc, ns, na, nb = sys.argv[1], *(int(a) for a in sys.argv[2:6])
    machs = [float(m) for m in sys.argv[6].split(",")] if len(sys.argv) > 6 else [0.9, 0.92, 0.95, 0.98]
    extra = dict(a.split("=", 1) for a in sys.argv[7:])
    make_cfg(name, nc, ns, na, nb, machs, extra)
    print(name, run(name))
