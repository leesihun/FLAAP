"""Compare the Isogai Case A runs with TM-87708 Table 1 (Vf_exact): hard crossing of mode 1 in flutter_pk.txt.
usage: python compare_isogai.py [output/isogai]"""
import re, sys
from pathlib import Path
here = Path(__file__).resolve().parent
out = Path(sys.argv[1]) if len(sys.argv) > 1 else here / "output/isogai"
NORM = 0.5 * 100.0 * 60.0 ** 0.5
ref = {}
for ln in (here / "input/isogai/reference_tm87708_table1.txt").read_text().split("table vf_exact")[1].split("end")[0].split("\n")[2:]:
    p = ln.split()
    if len(p) == 2:
        ref[p[0]] = float(p[1])
errs = []
print(f"{'Mach':>5} {'Vf ref':>7} {'Vf FLAAP':>9} {'diff %':>8} {'f [Hz]':>8}")
for m, vr in ref.items():
    f = out / f"M{m}" / "flutter_pk.txt"
    if not f.exists():
        print(m, "no result"); continue
    t = f.read_text(errors="replace")
    blk = re.search(r"table crossings records\n(.*?)\nend", t, re.S).group(1).splitlines()[1:]
    hard = [l.split() for l in blk if l.split()[3] == "flutter" and l.split()[6] == "1"]
    if not hard:
        print(m, "no hard crossing of mode 1"); continue
    v, fq = min((float(h[0]), float(h[1])) for h in hard)
    errs.append(100 * (v / NORM / vr - 1))
    print(f"{m:>5} {vr:7.2f} {v / NORM:9.4f} {errs[-1]:+8.1f} {fq:8.2f}")
