"""Re-drive FLAAP Studio from a case's input files and photograph every step (tutorial decks).

    python -X utf8 validation/_tutorial/walk_studio.py <case folder> <config file> [view, view, ...]

The screenshots land in validation/<case>/output/gui_steps/ (01_start.png, 02_job.png, ...), 1440 x 810 at 2x.
Default result views: Summary, Flutter, Modes 3D, Tables, Files (the ones the run offers are taken).
"""
import glob
import os
import re
import shutil
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "tools"))
sys.path.insert(0, os.path.join(ROOT, "tools", "gui_cases"))
sys.path.insert(0, ROOT)
import common  # noqa: E402
import gui_walk  # noqa: E402
from gui_walk import Browser, ensure_server  # noqa: E402

_W = gui_walk.Walk
_W.hide_toast = True                     # tutorial shots: no passing info toasts
common.Walk = lambda *a, **k: _W(*a, size=(1440, 810), **k)


def main(argv):
    case, cfg_name = argv[0], argv[1]
    views = [v.strip() for v in " ".join(argv[2:]).split(",") if v.strip()] or \
        ["Summary", "Flutter", "Modes 3D", "Tables", "Files"]
    cdir = os.path.join(ROOT, "validation", case)
    cfg = os.path.join(cdir, "input", cfg_name)
    slug = "tut_" + re.sub(r"[^a-z0-9]+", "_", (case + "_" + os.path.splitext(cfg_name)[0]).lower())[:60]
    run_name = slug[:40]
    ensure_server()
    b = Browser()
    nc = b.b.new_context
    b.b.new_context = lambda **k: nc(device_scale_factor=2, **k)
    try:
        r = common.replay(b, slug, case, cfg, run_name=run_name, views=views, nviews=len(views), timeout=3600)
        print("replay:", r)
    finally:
        b.close()
    src = os.path.join(gui_walk.OUT, slug)
    dst = os.path.join(cdir, "output", "gui_steps")
    os.makedirs(dst, exist_ok=True)
    for f in glob.glob(os.path.join(dst, "*.png")):
        os.remove(f)
    for f in sorted(glob.glob(os.path.join(src, "*.png"))):
        shutil.copy(f, dst)
    print("screenshots:", dst)
    print("\n".join(sorted(os.listdir(dst))))


if __name__ == "__main__":
    main(sys.argv[1:])
