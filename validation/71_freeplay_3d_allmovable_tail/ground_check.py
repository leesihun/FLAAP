"""Ground-vibration frequencies of the three models against the paper (cantilever and root-spring ground test, Fig. 7d).
Writes output/ground_frequencies.txt."""
import os, sys, csv, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..", ".."))
import tail_deck as T
from flaap.io.nastran_fe import build_nastran_fe

def freqs(p, clamp, wphi=7.5):
    ih = T.I_TOTAL - p["I_theta"] * T.L
    txt = T.deck(p["m"], p["I_theta"], p["d"], ih, ks=T.KS * (wphi / 7.5) ** 2, clamp_root=clamp, nel=40,
                 J_scale=p["J_scale"], I_flap_scale=p["I_flap_scale"])
    f = os.path.join(tempfile.mkdtemp(), "d.bdf"); open(f, "w").write(txt)
    return np.asarray(build_nastran_fe(f).modes(4).omega) / (2 * np.pi)

rows = list(csv.DictReader(open(os.path.join(HERE, "input", "reference_tang2016_fig7d_digitized.csv"))))
def curve(s, w):
    a = sorted((float(r["omega_phi_hz"]), float(r["freq_hz"])) for r in rows if r["series"] == s)
    return float(np.interp(w, [x for x, _ in a], [y for _, y in a]))
test = {}
for r in rows:
    if r["series"] == "test":
        test.setdefault(round(float(r["omega_phi_hz"]), 1), []).append(float(r["freq_hz"]))
lines = ["% FLAAP ground-vibration frequencies [Hz] of the tail models vs the paper (Tang & Dowell 2016 p.16 text, Fig. 7d p.15)",
         "% test / theory curves of Fig. 7d read from the vector drawing (reading uncertainty about 0.1 Hz)", ""]
cant = {"measured": (4.0, 25.1, 27.75), "theory": (3.99, 23.1, 30.2)}
for name, p in T.MODELS.items():
    f = freqs(p, True)[:3]
    lines.append(f"{name} cantilever (root locked): FLAAP {f[0]:.2f} {f[1]:.2f} {f[2]:.2f} | measured {cant['measured']} | paper theory {cant['theory']}"
                 f" | diff to measured % {100*(f[0]/4.0-1):+.1f} {100*(f[1]/25.1-1):+.1f} {100*(f[2]/27.75-1):+.1f}")
    for w in (7.5, 11.5, 18.0, 22.7):
        f = freqs(p, False, w if w != 22.7 else 22.69)[:3]
        t = sorted(test[round(w, 1)]) if round(w, 1) in test else sorted(test[22.7])
        th = [curve(f"theory_mode{i}", w) for i in (1, 2, 3)]
        lines.append(f"{name} root freq {w:5.1f} Hz: FLAAP {f[0]:.2f} {f[1]:.2f} {f[2]:.2f} | test {t[0]:.2f} {t[1]:.2f} {t[2]:.2f} | theory {th[0]:.2f} {th[1]:.2f} {th[2]:.2f}"
                     f" | diff to test % {100*(f[0]/t[0]-1):+.1f} {100*(f[1]/t[1]-1):+.1f} {100*(f[2]/t[2]-1):+.1f}")
    lines.append("")
os.makedirs(os.path.join(HERE, "output"), exist_ok=True)
open(os.path.join(HERE, "output", "ground_frequencies.txt"), "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
