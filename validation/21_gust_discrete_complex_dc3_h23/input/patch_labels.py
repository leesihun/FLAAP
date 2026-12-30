import sys
from pathlib import Path
lk = Path(sys.argv[1])
p = lk / "gather_loads.py"; s = p.read_text(encoding="utf-8")
i = s.index("subcases_dyn2stat_string = f'"); j = s.index(":.3f}'", i) + len(":.3f}'")
s = s[:i] + 'subcases_dyn2stat_string = "{}_t={:.3f}".format(self.monstations[key][i_case]["subcase"], self.monstations[key][i_case]["t"][pos, 0])' + s[j:]
p.write_text(s, encoding="utf-8")
p = lk / "plotting_standard.py"; L = p.read_text(encoding="utf-8").split("\n")
for n, ln in enumerate(L):
    if "trimcase['desc']" in ln and "f'" in ln:
        L[n] = ln.replace("trimcase['desc']", 'trimcase["desc"]').replace("response['Vtas']", 'response["Vtas"]')
        print(n + 1, L[n], "|", L[n + 1])
        L[n + 1] = L[n + 1].replace("response['", 'response["').replace("']", '"]')
p.write_text("\n".join(L), encoding="utf-8")
