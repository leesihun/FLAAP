"""FLAAP shell + beam FE modes of the Pazy wings against the ground vibration test (GVT) frequencies.

    python -X utf8 compare_gvt.py       (writes ../output/comparison_gvt.txt and ../output/comparison_gvt.png)

Reference numbers: reference_gvt.txt (copied from the papers / slide, sources in the file).
FLAAP numbers: ../output/<run>/results.txt and modes.txt (route modal / analysis).

Which FE mode belongs to which test mode?  Not the n-th frequency: the FE model also has chordwise (in-plane) modes
that the test does not list.  A mode is named by its shape: flaap.structures.wing_modes.section_modes looks at the 14
rib reference grids (the grids that carry the deck's FORCE cards) and takes the share of chordwise motion, vertical
bending and twist; a mode with >= 80 % of one of them is that family, its lobes are counted.  Test mode k is the FE mode
of the same family and the same order of appearance.  (A family label is not an experimental MAC: the repository does not
hold the measured GVT shapes, so FLAAP's correlation route cannot be run on this case.)
For the original Pazy deck (no rib grid set in the deck) the FE modes are paired to the f06 modes of case 01 by MAC; see
README.
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CASE = HERE.parent
ROOT = CASE.parents[1]
sys.path.insert(0, str(ROOT))
from flaap.io.nastran_fe import read_fe_deck  # noqa: E402
from flaap.io.results_txt import parse_txt, read_result  # noqa: E402
from flaap.structures.wing_modes import match_families, section_modes  # noqa: E402

FAMILY = {"first bending": ("bending", 1), "second bending": ("bending", 2), "third bending": ("bending", 3),
          "first torsion": ("torsion", 1), "second torsion": ("torsion", 2)}


def table(p, name):
    t = p["tables"][name]
    return [dict(zip(t["columns"], r)) for r in t["rows"]]


def freqs(out):
    d = read_result(str(out / "modes.txt"), "modes")
    return d, np.asarray(d["freq_hz"], float)


def identify(d, stations, chord_m, x_le=0.0):
    ids = np.asarray(d["node_ids"], int)
    lut = {int(g): i for i, g in enumerate(ids)}
    idx = [lut[int(g)] for g in stations]
    xyz = np.asarray(d["nodes"], float)[idx]
    shapes = np.concatenate([np.asarray(d["shapes"], float)[:, idx], np.asarray(d["rotations"], float)[:, idx]], axis=2)
    desc = section_modes(xyz, np.transpose(shapes, (1, 2, 0)), x_le=x_le, chord=chord_m)
    ranks, cand = {}, []
    for q in desc:
        key = q["family"]
        ranks[key] = ranks.get(key, 0) + 1
        cand.append(q if ranks[key] == q["order"] else dict(family="other", order=None))
    return desc, cand


def main():
    ref = parse_txt((HERE / "reference_gvt.txt").read_text(encoding="utf-8"))
    out = CASE / "output"
    deck = read_fe_deck(str(HERE / "delft_pazy" / "FEM_model.dat"))
    stations = [g for g, _, _ in deck.force[3]]
    rows = []
    for skin, run in (("with", "delft_pazy_skin"), ("without", "delft_pazy_noskin")):
        d, f = freqs(out / run)
        desc, cand = identify(d, stations, 0.1)
        targets = [r for r in table(ref, "delft_gvt") if r["skin"] == skin]
        sel = match_families(cand, [FAMILY[r["type"]] for r in targets])
        for r, j in zip(targets, sel):
            share = desc[j]["shares"][desc[j]["family"]]
            rows.append(("delft_pazy_" + skin + "_skin", r["mode"], r["type"], r["gvt_hz"], r["paper_fe_hz"], int(j) + 1,
                         float(f[j]), 100 * (f[j] / r["gvt_hz"] - 1), 100 * (r["paper_fe_hz"] / r["gvt_hz"] - 1),
                         r["paper_mac"], share, r["source"]))
    # original Pazy deck, GVT numbers of a lecture slide; FE modes 1-4 are bending, bending, torsion, bending
    # (the Nastran modes of the slide; FLAAP modes 1-4 have MAC >= 0.9997 with them, case 01 comparison_modal.txt)
    d, f = freqs(out / "pazy_flex_riso")
    for r in table(ref, "pazy_slide_gvt"):
        j = int(r["mode"]) - 1
        rows.append(("pazy_flex_riso_slide", r["mode"], r["type"], r["gvt_hz"], r["slide_fe_hz"], j + 1, float(f[j]),
                     100 * (f[j] / r["gvt_hz"] - 1), 100 * (r["slide_fe_hz"] / r["gvt_hz"] - 1), float("nan"), float("nan"),
                     r["source"]))
    lines = ["% FLAAP FE modes against the GVT (compare_gvt.py). diff_percent = 100 (FLAAP - GVT) / GVT; ref_fe_diff_percent = same for the",
             "% FE column of the paper / slide, for context. share = share of the family's motion in the FE mode (section_modes).",
             "", "table gvt", "  run  mode  type  gvt_hz  ref_fe_hz  flaap_mode  flaap_hz  diff_percent  ref_fe_diff_percent  ref_mac  share  source"]
    for r in rows:
        mac = "nan" if r[9] != r[9] else f"{r[9]:.2f}"
        sh = "nan" if r[10] != r[10] else f"{r[10]:.3f}"
        lines.append(f'  {r[0]}  {r[1]}  "{r[2]}"  {r[3]}  {r[4]}  {r[5]}  {r[6]:.5g}  {r[7]:+.2f}  {r[8]:+.2f}  {mac}  {sh}  "{r[11]}"')
    lines.append("end")
    (out / "comparison_gvt.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    figure(rows, out / "comparison_gvt.png")


def figure(rows, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    groups = [("delft_pazy_with_skin", "Delft-Pazy, with skin"), ("delft_pazy_without_skin", "Delft-Pazy, without skin"),
              ("pazy_flex_riso_slide", "original Pazy (GVT from a slide)")]
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.2), sharey=True)
    for ax, (g, title) in zip(axes, groups):
        rr = [r for r in rows if r[0] == g]
        x = np.arange(len(rr))
        ax.bar(x - 0.2, [r[8] for r in rr], 0.38, color="#9aa0a6", label="paper / slide FE vs GVT")
        ax.bar(x + 0.2, [r[7] for r in rr], 0.38, color="#2e9e5b", label="FLAAP vs GVT")
        ax.axhline(0, color="k", lw=0.8)
        ax.axhspan(-5, 5, color="#2e9e5b", alpha=0.08)
        ax.set_xticks(x)
        ax.set_xticklabels([f"{r[3]:g} Hz\n{r[2].replace(' ', chr(10))}" for r in rr], fontsize=7)
        ax.set_title(title, fontsize=10)
        ax.grid(axis="y", alpha=0.3)
    axes[0].set_ylabel("frequency difference to GVT [%]")
    axes[0].legend(fontsize=8, loc="lower left")
    fig.suptitle("Pazy wings: FE frequencies against ground vibration tests (green band: +-5 %)", fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=140)


if __name__ == "__main__":
    main()
