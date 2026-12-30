"""One-at-a-time sensitivities of the case-A root-pivot LCO (time marching from 4 deg, describing function, linear flutter).
Writes output/sens/<name>/{deck,config} and output/sensitivity.json.  Run: python -X utf8 sens_run.py [name ...]"""
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", ".."))
import wing_deck as W                                   # noqa: E402
from flaap.launcher import run_config                   # noqa: E402

BASE = dict(pivot=0.45, axis="y", nchord=10, nspan=20, tscale=0.9943)       # structure (wing_deck.deck keywords)
CFG = dict(damping="0.005", symmetry="symmetric", nmodes="8", surface="8, 16", mach="0.678", initial="4.0", gap="0.5")
VARIANTS = {
    "base": {},
    "damping0": dict(cfg=dict(damping="0.0")),
    "damping002": dict(cfg=dict(damping="0.02")),
    "pivot50": dict(deck=dict(pivot=0.50)),
    "pivot40": dict(deck=dict(pivot=0.40)),
    "pivot55": dict(deck=dict(pivot=0.55)),
    "fe_8x16": dict(deck=dict(nchord=8, nspan=16)),
    "fe_16x32": dict(deck=dict(nchord=16, nspan=32)),
    "aero_12x24": dict(cfg=dict(surface="12, 24")),
    "aero_6x12": dict(cfg=dict(surface="6, 12")),
    "nmodes4": dict(cfg=dict(nmodes="4")),
    "nmodes6": dict(cfg=dict(nmodes="6")),
    "nmodes12": dict(cfg=dict(nmodes="12")),
    "nosym": dict(cfg=dict(symmetry="none")),
    "axis_x": dict(deck=dict(axis="x")),
    "matched_mach": dict(cfg=dict(mach="0.784")),
    "init10": dict(cfg=dict(initial="10.0")),
    "init30": dict(cfg=dict(initial="30.0")),
}

for _p in (42, 44, 46, 47, 48, 49, 51, 52, 53, 54, 56, 58, 60):
    VARIANTS[f"pv{_p}"] = dict(deck=dict(pivot=_p / 100.0))
# the same one-at-a-time changes around the other two pivot positions (pivot 55 and 50 %)
for _pv, _tag in ((0.55, "p55"), (0.50, "p50")):
    for _n in ("damping0", "damping002", "fe_8x16", "fe_16x32", "aero_12x24", "nmodes6", "nmodes12", "nosym"):
        _v = VARIANTS[_n]
        VARIANTS[f"{_tag}_{_n}"] = dict(deck=dict(_v.get("deck", {}), **({} if "pivot" in _v.get("deck", {}) else {"pivot": _pv})), cfg=_v.get("cfg", {}))


def make_cfg(template, name, deck_file, cfg, mode):
    t = open(template, encoding="utf8").read()
    sub = lambda key, val: re.sub(rf"(?m)^{key}\s+.*$", f"{key:<16s} {val}", t)
    t = sub("mode", mode)
    t = sub("structure_file", deck_file)
    t = sub("damping", cfg["damping"])
    t = sub("symmetry", cfg["symmetry"])
    t = sub("nmodes", cfg["nmodes"])
    t = sub("mach", cfg["mach"])
    t = re.sub(r"(?m)^surface1\s+(.*?),\s*\d+,\s*\d+\s*$", lambda m: f"surface1         {m.group(1)}, {cfg['surface']}", t)
    t = re.sub(r"initial=[\d.]+", f"initial={cfg['initial']}", t)
    t = re.sub(r"(?m)^output_dir.*$", f"output_dir        {name}_{mode}", t)
    return t


def main(names):
    outdir = os.path.join(HERE, "output", "sens")
    os.makedirs(outdir, exist_ok=True)
    res_path = os.path.join(HERE, "output", "sensitivity.json")
    res = json.load(open(res_path)) if os.path.exists(res_path) else {}
    for name in names:
        v = VARIANTS[name]
        dk = dict(BASE, **v.get("deck", {}))
        cfg = dict(CFG, **v.get("cfg", {}))
        deck_file = f"deck_{name}.bdf"
        open(os.path.join(outdir, deck_file), "w").write(W.deck(**dk))
        f, _ = W.freqs(W.deck(**dk), 4)
        row = dict(deck=dk, cfg=cfg, freq_hz=[round(float(x), 3) for x in f])
        for mode, tpl in (("time", "config_agard_rootpivot_time.txt"), ("describing_function", "config_agard_rootpivot_df.txt")):
            cp = os.path.join(outdir, f"config_{name}_{mode}.txt")
            open(cp, "w", encoding="utf8").write(make_cfg(os.path.join(HERE, "input", tpl), name, deck_file, cfg, mode))
            try:
                r = run_config(cp, verbose=False, overrides={"plots": False, "animation": False})
                s = r["summary"]
            except Exception as exc:                    # noqa: BLE001
                row[mode] = dict(error=str(exc)[:300])
                continue
            if mode == "time":
                l = s.get("lco", {})
                row["time"] = {k: l.get(k) for k in ("kind", "amplitude_deg", "amplitude_h1_deg", "mean_deg", "freq_hz", "growth", "rms_deg")}
            else:
                row["df"] = {k: s.get(k) for k in ("V_f_nominal", "f_f_nominal_hz", "V_f_gap", "f_f_gap_hz", "V_fold", "lco_ranges_note")}
                row["df"]["lco_ranges"] = s.get("lco_ranges")
        res[name] = row
        json.dump(res, open(res_path, "w"), indent=1, default=str)
        print(name, row.get("time"), (row.get("df") or {}).get("V_f_nominal"), flush=True)


if __name__ == "__main__":
    main(sys.argv[1:] or list(VARIANTS))
