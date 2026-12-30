"""Sensitivity variants of case 51 (one change at a time): decks and configs in input/sensitivity/, runs in
output/sens_<tag>_<wing>_<aileron>.  python build_sensitivity.py  (then run_case.py --filter sens)"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import tn2563 as T
import build_inputs as B

HERE = Path(__file__).resolve().parent
SD = HERE / "input" / "sensitivity"
SD.mkdir(exist_ok=True)
cal = json.loads((B.INP / "calibration.json").read_text())
pf = json.loads((B.INP / "calibration_profile_fit.json").read_text())


def mult_profile(wing, kind):
    k = np.array(pf[wing]["knots"])
    p = np.array(pf[wing][f"log_mult_{kind}"])
    return lambda e: np.exp(np.interp(e, k, p))


def tip_scale(f, e0=0.7):
    return lambda e: f if e > e0 else 1.0


VARIANTS = {
    # tag: (description, kwargs for write_deck given wing, config overrides)
    "profilefit": ("EI(y), GJ(y) shape fitted to all of Table II (3 knots) instead of two constants", "pf", {}),
    "ea036": ("elastic axis at 0.36 c (e = 0.11)", dict(ea_frac=0.36), {}),
    "ea040": ("elastic axis at 0.40 c (e = 0.15)", dict(ea_frac=0.40), {}),
    "tip085": ("EI, GJ outboard of eta 0.7 x 0.85 (digitising uncertainty of the tail)", dict(mult_ei=tip_scale(0.85), mult_gj=tip_scale(0.85)), {}),
    "tip115": ("EI, GJ outboard of eta 0.7 x 1.15", dict(mult_ei=tip_scale(1.15), mult_gj=tip_scale(1.15)), {}),
    "gj090": ("GJ x 0.9 everywhere", dict(mult_gj=lambda e: 0.9), {}),
    "ei090": ("EI x 0.9 everywhere", dict(mult_ei=lambda e: 0.9), {}),
    "parallel": ("swept spar parallel to the quarter-chord line (45 deg)", dict(parallel_spar=True), {}),
    "fine": ("24 -> 32 modes, 10 x 40 -> 14 x 60 aero boxes", {}, dict(nmodes=32, nspan=60, nchord=14)),
}
CASES = {"straight": ("0.2", "0.4"), "swept": ("0.2", "0.4", "0.6")}


def main():
    for tag, (desc, kw, ov) in VARIANTS.items():
        for w, ails in CASES.items():
            if tag == "parallel" and w == "straight":
                continue
            kwd = dict(kw) if kw != "pf" else dict(mult_ei=mult_profile(w, "EI"), mult_gj=mult_profile(w, "GJ"))
            scales = (cal[w]["scale_EI"], cal[w]["scale_GJ"])
            if kw == "pf":
                scales = (1.0, 1.0)
            for tagd, full, clamp in (("", False, True), ("_free", True, False)):
                text, _ = T.write_deck(None, w, scales[0], scales[1], clamp=clamp, full=full, **kwd)
                (SD / f"spar_{tag}_{w}{tagd}.bdf").write_text(("SPC = 1\n" if clamp else "") + "BEGIN BULK\n" + text + "ENDDATA\n")
            for ail in ails:
                for mode in ("control", "derivatives"):
                    if mode == "derivatives" and ail != "0.4":
                        continue
                    src = (B.INP / f"config_{mode}_{w}_{ail}.txt").read_text().splitlines()
                    out = []
                    for l in src:
                        if l.startswith("structure_file"):
                            l = "structure_file  spar_%s_%s%s.bdf" % (tag, w, "" if mode == "control" else "_free")
                        elif l.startswith("output_dir"):
                            l = f"output_dir   ../../output/sens_{tag}_{mode}_{w}_{ail}"
                        elif l.startswith("title"):
                            l = f"title        sensitivity {tag}: {desc} - {w} {ail} {mode}"
                        else:
                            for k, v in ov.items():
                                if l.startswith(k + " "):
                                    l = f"{k:<12} {v}"
                        if l.startswith("surface") and ov and "nspan" in ov:
                            parts = l.rsplit(",", 2)
                            l = f"{parts[0]}, {ov['nchord']}, {ov['nspan']}"
                        out.append(l)
                    (B.INP / "sensitivity" / f"config_sens_{tag}_{mode}_{w}_{ail}.txt").write_text("\n".join(out) + "\n")
    print(len(list((SD).glob("config_*.txt"))), "sensitivity configs")


if __name__ == "__main__":
    main()
