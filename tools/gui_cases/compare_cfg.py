"""Compare the config Studio generated (studio_runs/<name>/config_*.txt) with the shipped validation config.

    python tools/gui_cases/compare_cfg.py [slug ...]
Prints keys that differ / are missing on either side (paths and output_dir ignored)."""
import glob
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
from common import parse_cfg  # noqa: E402
import cases  # noqa: E402

IGN = {"output_dir", "title", "plots", "verbose"}
FILE_KEYS = ("structure_file", "bulk_file", "frequency_file")   # paths differ (uploads/), but presence + extension must match


def norm(v):
    v = re.sub(r"\s+", "", str(v)).lower()
    try:
        return repr(round(float(v), 9))
    except ValueError:
        return ",".join(norm(x) if x.replace('.', '', 1).replace('-', '', 1).isdigit() else x for x in v.split(",")) if "," in v else v


def main(names):
    for n in names or cases.WALKS:
        w = cases.WALKS[n]
        run = re.sub(r"[^a-z0-9_]", "_", n.replace("/", "_").lower())
        fs = glob.glob(os.path.join(cases.ROOT, "studio_runs", run, "config_*.txt"))
        if not fs:
            print(f"{n}: no studio config")
            continue
        a, _ = parse_cfg(os.path.join(cases.ROOT, w["cfg"]))
        b, _ = parse_cfg(fs[0])
        diff = []
        for k in sorted(set(a) | set(b)):
            if k in IGN:
                continue
            if k in FILE_KEYS:
                ea = os.path.splitext(str(a.get(k, "")))[1].lower() if k in a else None
                eb = os.path.splitext(str(b.get(k, "")))[1].lower() if k in b else None
                if (k in a) != (k in b) or (ea and eb) and ea != eb:
                    diff.append(f"~{k}: {a.get(k)} -> {b.get(k)}")
                continue
            if k not in b:
                diff.append(f"-{k}={a[k]}")
            elif k not in a:
                diff.append(f"+{k}={b[k]}")
            elif norm(a[k]) != norm(b[k]):
                diff.append(f"~{k}: {a[k]} -> {b[k]}")
        print(f"{n}: {'identical' if not diff else ''}")
        for d in diff:
            print("    ", d)


if __name__ == "__main__":
    main(sys.argv[1:])
