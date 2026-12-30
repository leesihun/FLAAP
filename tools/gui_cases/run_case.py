"""Run one or more GUI walkthroughs:  python tools/gui_cases/run_case.py <case> [<case> ...]   (see cases.py)"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
from gui_walk import Browser, ensure_server  # noqa: E402
from common import replay  # noqa: E402
import cases  # noqa: E402


def main(argv):
    names = argv or list(cases.WALKS)
    ensure_server()
    b = Browser()
    try:
        for n in names:
            kw = dict(cases.WALKS[n])
            cfg = os.path.join(cases.ROOT, kw.pop("cfg"))
            print("=== walk", n)
            try:
                badge, errs, extras = replay(b, n, kw.pop("title"), cfg, **kw)
            except Exception as e:  # noqa: BLE001  one broken walk must not stop the batch
                print("   FAILED:", type(e).__name__, str(e)[:400])
                continue
            print("   run:", badge, "| js errors:", len(errs), "| extras:", extras)
            for e in errs[:5]:
                print("   !", e)
    finally:
        b.close()


if __name__ == "__main__":
    main(sys.argv[1:])
