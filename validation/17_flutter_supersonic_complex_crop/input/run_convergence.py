"""Run the CROP grid study of case 17 (about 1.5 h on 3 workers).  Results: output/convergence_runs/<grid>/,
then  python -X utf8 summarize_convergence.py ../output/convergence.txt
Grid names: w<nc>x<ns>_b<na>x<nb> (wing boxes chordwise x spanwise, body panels axial x circumferential, full circle),
prefix v_ = Mach list 0.92 0.95 0.97 0.99, nb_ = exposed wing alone (DLM, no body, no carry-through boxes).
Usage: python -X utf8 run_convergence.py [name ...]   (no name = all)"""
import os
import sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "..")))
import crop_convergence as c

M1 = [0.90, 0.92, 0.95, 0.98]
M2 = [0.92, 0.95, 0.97, 0.99]
GRIDS = {}
for g in [(5, 5, 10, 8), (5, 5, 20, 16), (10, 5, 10, 8), (10, 5, 20, 16), (10, 10, 10, 8), (20, 10, 10, 8), (30, 10, 10, 8)]:
    GRIDS["w%dx%d_b%dx%d" % g] = (g, M1, {})
for g in [(20, 10, 20, 16), (20, 15, 20, 16), (20, 20, 20, 16), (20, 30, 20, 16), (20, 20, 10, 8), (20, 20, 30, 24),
          (20, 20, 40, 16), (20, 20, 20, 32)]:
    GRIDS["v_w%dx%d_b%dx%d" % g] = (g, M2, {})
for ns in (5, 10, 20, 30, 60):
    GRIDS[f"nb_w20x{ns}"] = ((20, ns, 10, 8), [0.95, 0.97], {"aero_method": "dlm"})


def go(name):
    g, machs, extra = GRIDS[name]
    p = c.make_cfg(name, *g, machs, extra)
    if name.startswith("nb_"):                       # exposed wing alone: drop the body lines
        L = [ln for ln in open(p, encoding="utf-8").read().splitlines() if not ln.startswith("body")]
        open(p, "w", encoding="utf-8").write("\n".join(L) + "\n")
    if not os.path.exists(os.path.join(c.OUT, name, "curves_machlist_pk.txt")):
        c.run(name)
    return name, c.rows(name)


if __name__ == "__main__":
    names = sys.argv[1:] or list(GRIDS)
    with ThreadPoolExecutor(3) as ex:
        for nm, r in ex.map(go, names):
            print(nm, r, flush=True)
