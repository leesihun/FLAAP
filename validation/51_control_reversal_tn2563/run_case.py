"""Run the FLAAP configs of case 51 (3 at a time).  python validation/51_control_reversal_tn2563/run_case.py
[--filter text] [--force]"""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def run(cfg: Path, force: bool):
    txt = cfg.read_text()
    outdir = [l.split(None, 1)[1].strip() for l in txt.splitlines() if l.startswith("output_dir")][0]
    res = (cfg.parent / outdir).resolve() / "results.txt"
    if res.exists() and not force and "status        ok" in res.read_text(errors="ignore")[:800]:
        return cfg.name, "skipped (done)"
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    p = subprocess.run([sys.executable, "-X", "utf8", str(ROOT / "FLAAP_main.py"), "--config", str(cfg)],
                       capture_output=True, text=True, env=env, cwd=str(ROOT))
    last = [l for l in p.stdout.splitlines() if l.startswith("== ")][-1:] or p.stdout.splitlines()[-1:]
    return cfg.name, ("rc=%d " % p.returncode) + (last[0] if last else "")


if __name__ == "__main__":
    args = sys.argv[1:]
    force = "--force" in args
    flt = args[args.index("--filter") + 1] if "--filter" in args else ""
    cfgs = sorted(c for c in (HERE / "input").rglob("config_*.txt") if flt in c.name and ("sens" in c.name) == ("sens" in flt))
    with ThreadPoolExecutor(3) as ex:
        for name, msg in ex.map(lambda c: run(c, force), cfgs):
            print(name, "->", msg, flush=True)
