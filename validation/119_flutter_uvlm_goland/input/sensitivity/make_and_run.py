"""Validation 119 - lattice / wake sensitivity of the Goland UVLM flutter (labelled sensitivity, not the result).

Writes config_<name>.txt next to this file from the two main configs (one key changed at a time) and runs them
one after another with one BLAS thread.  Usage (repo root):

    python -X utf8 validation/119_flutter_uvlm_goland/input/sensitivity/make_and_run.py [name ...]
"""
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
UVLM = os.path.join(HERE, "..", "config_goland_uvlm_flutter.txt")
DLM = os.path.join(HERE, "..", "config_goland_dlm_pk.txt")
SWEEP = "150, 185, 8"

VARIANTS = {   # name: (base, {key: value})
    "dlm_c8_s12": (DLM, {"nchord": "8", "nspan": "12"}),
    "dlm_c24_s24": (DLM, {"nchord": "24", "nspan": "24"}),
    "dlm_c32_s16": (DLM, {"nchord": "32", "nspan": "16"}),
    "uvlm_c8_s16_w10": (UVLM, {"nchord": "8", "velocities": SWEEP}),
    "uvlm_c24_s16_w10": (UVLM, {"nchord": "24", "velocities": SWEEP}),
    "uvlm_c32_s16_w10": (UVLM, {"nchord": "32", "velocities": SWEEP}),
    "uvlm_c16_s32_w10": (UVLM, {"nspan": "32", "velocities": SWEEP}),
    "uvlm_c16_s16_w30": (UVLM, {"wake_chords": "30", "velocities": SWEEP}),
}


def write(name, base, changes):
    lines = open(base, encoding="utf-8").read().splitlines()
    out = [f"% validation 119 sensitivity '{name}': {os.path.basename(base)} with "
           + ", ".join(f"{k} {v}" for k, v in changes.items()) + " (one change; not the case result)"]
    for ln in lines:
        m = re.match(r"^(\w+)(\s+)", ln)
        if m and m.group(1) in changes:
            ln = f"{m.group(1)}{m.group(2)}{changes[m.group(1)]}"
        elif m and m.group(1) == "output_dir":
            ln = f"output_dir   ../../output/sens_{name}"
        out.append(ln)
    path = os.path.join(HERE, f"config_{name}.txt")
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(out) + "\n")
    return path


def main(names):
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    todo = names or list(VARIANTS) + ["ex6_original"]
    for name in todo:
        cfg = os.path.join(HERE, "config_ex6_original.txt") if name == "ex6_original" else write(name, *VARIANTS[name])
        log = os.path.join(HERE, "..", "..", "output", f"run_sens_{name}.log")
        print("running", name, flush=True)
        with open(log, "w", encoding="utf-8") as f:
            subprocess.run([sys.executable, "-X", "utf8", os.path.join(ROOT, "FLAAP_main.py"), "--config", cfg],
                           cwd=ROOT, env=env, stdout=f, stderr=subprocess.STDOUT)
        print("done", name, flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
