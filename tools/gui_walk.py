"""Drive FLAAP Studio with a real browser (Playwright) and record a screenshot per step.

Used by ``validation/gui_walkthrough.py``-style scripts under ``tools/gui_cases/`` to rebuild every
validation case *through the GUI* (draw / import / type values / run / open results) and to produce
the step-by-step explanation material in ``docs/gui_walkthrough/``.

Every ``Walk`` writes ``docs/gui_walkthrough/<slug>/NN_<name>.png`` and ``steps.json``
(``[{n, file, title, text}]``); ``tools/gui_doc.py`` turns those into the Markdown / HTML guide.

Requires: ``pip install playwright`` + ``playwright install chromium`` and a running Studio
(``python studio/start_studio.py --no-browser``; the walker starts one itself if none answers).
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys
import time
import urllib.request

from playwright.sync_api import sync_playwright

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "docs", "gui_walkthrough")
URL = os.environ.get("FLAAP_STUDIO_URL", "http://127.0.0.1:8765/")


def ensure_server():
    """Start Studio if nothing answers on URL; returns the Popen (or None)."""
    try:
        urllib.request.urlopen(URL + "api/health", timeout=2)
        return None
    except Exception:
        pass
    port = URL.rstrip("/").rsplit(":", 1)[1]
    p = subprocess.Popen([sys.executable, os.path.join(ROOT, "studio", "start_studio.py"),
                          "--port", port, "--no-browser"], cwd=ROOT,
                         stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    for _ in range(40):
        time.sleep(0.5)
        try:
            urllib.request.urlopen(URL + "api/health", timeout=2)
            return p
        except Exception:
            continue
    raise RuntimeError("Studio did not start")


class Browser:
    """One shared Chromium for a whole batch of walks."""

    def __init__(self, headless=True):
        self._pw = sync_playwright().start()
        self.b = self._pw.chromium.launch(headless=headless)

    def close(self):
        self.b.close()
        self._pw.stop()


class Walk:
    hide_toast = False                           # hide info toasts (not errors) just before each screenshot

    def __init__(self, browser: Browser, slug: str, title: str, intro: str = "", size=(1600, 950)):
        self.slug, self.title, self.intro = slug, title, intro
        self.dir = os.path.join(OUT, slug)
        os.makedirs(self.dir, exist_ok=True)
        for f in os.listdir(self.dir):                      # a walk always starts clean
            if f.endswith(".png") or f == "steps.json":
                os.remove(os.path.join(self.dir, f))
        self.steps = []
        self.errors = []
        self.ctx = browser.b.new_context(viewport={"width": size[0], "height": size[1]})
        self.pg = self.ctx.new_page()
        self.pg.on("pageerror", lambda e: self.errors.append("PAGEERROR " + str(e)))
        self.pg.on("console", lambda m: self.errors.append("console." + m.type + ": " + m.text)
                   if m.type == "error" else None)
        self.pg.goto(URL)
        self.pg.wait_for_selector("#serverBadge", state="attached")
        self.wait(1200)

    # ------------------------------------------------------------------ recording
    _STEP_TITLE = re.compile(r"^\d\.\s+(Job|Structure|Aero geometry|DLM panels|Interpolation|Conditions|Run|Results)\b(.*)$",
                             re.S)
    _STEP_TAB = {"Job": "job", "Structure": "structure", "Aero geometry": "aero", "DLM panels": "dlm",
                 "Interpolation": "spline", "Conditions": "analysis", "Run": "run", "Results": "results"}

    def step_title(self, title: str) -> str:
        """'6. Conditions: ...' -> the number and name Studio shows for that step in this job ('3. Modal settings: ...').
        Studio hides the steps a job does not need and renumbers the rest, so fixed numbers would be wrong."""
        m = self._STEP_TITLE.match(title)
        if not m:
            return title
        try:
            txt = self.pg.locator(f'#mainTabs button[data-tab="{self._STEP_TAB[m.group(1)]}"]').inner_text(timeout=1000)
        except Exception:                                                     # noqa: BLE001
            return title
        mm = re.match(r"\s*(\d+)\s*(.+?)\s*$", txt, re.S)
        return f"{mm.group(1)}. {mm.group(2)}{m.group(2)}" if mm else title

    def shot(self, name: str, title: str, text: str = "", full=False):
        title = self.step_title(title)
        n = len(self.steps) + 1
        fn = f"{n:02d}_{re.sub(r'[^a-z0-9]+', '_', name.lower()).strip('_')}.png"
        self.pg.wait_for_timeout(900)
        self.wait_idle()
        try:                                     # park the pointer on the empty middle of the top bar: no hover look
            self.pg.mouse.move(self.pg.viewport_size["width"] * 0.42, 18)
            self.pg.wait_for_timeout(250)
        except Exception:                                                     # noqa: BLE001
            pass
        if self.hide_toast:                      # a passing info toast would cover the top right of the shot
            self.pg.evaluate("() => { const t = document.getElementById('toast'); if (t && !t.classList.contains('err')) t.hidden = true; "
                             "const h = document.getElementById('editorHint'); if (h && !/^step\\b/i.test(h.textContent)) h.classList.add('faded'); }")
            self.pg.wait_for_timeout(450)                                     # let the .35 s fade finish
        self.pg.screenshot(path=os.path.join(self.dir, fn), full_page=full)
        self.steps.append(dict(n=n, file=fn, title=title, text=text))
        print(f"  [{self.slug}] {n:02d} {title}")
        return fn

    def finish(self, summary: str = ""):
        with open(os.path.join(self.dir, "steps.json"), "w", encoding="utf-8") as f:
            json.dump(dict(slug=self.slug, title=self.title, intro=self.intro, summary=summary,
                           steps=self.steps, errors=self.errors[:20]), f, ensure_ascii=False, indent=1)
        self.ctx.close()
        return self.errors

    # ------------------------------------------------------------------ basic actions
    def wait(self, ms=500):
        self.pg.wait_for_timeout(ms)

    _BUSY = re.compile(r"Building the model|Reading the structure|loading Modes 3D|loading modes", re.I)

    def wait_idle(self, timeout_s=240):
        """Wait until no visible preview / 3-D view still says it is loading (so a shot is not of a spinner)."""
        t0 = time.time()
        loc = self.pg.locator("main:visible").get_by_text(self._BUSY)
        while time.time() - t0 < timeout_s:
            try:
                if not any(loc.nth(i).is_visible() for i in range(loc.count())):
                    return
            except Exception:                                                 # noqa: BLE001
                return
            self.pg.wait_for_timeout(1000)

    def tab(self, name: str, wait=1500):
        self.pg.click(f'#mainTabs button[data-tab="{name}"]')
        self.wait(wait)

    def next(self, wait=1500):
        self.pg.locator('.workspace:visible [data-go="next"]').first.click()
        self.wait(wait)

    def new_case(self):
        self.pg.click("#btnNew")
        self.wait(600)
        d = self.pg.locator("dialog[open] button:has-text('Discard'), dialog[open] button:has-text('New')")
        if d.count():
            d.first.click()
        self.wait(600)

    def source(self, kind: str):
        """'file' | 'plate' | 'preset' in the Structure step."""
        self.pg.click(f'button[data-source-kind="{kind}"]')
        self.wait(900)

    def structure_type(self, t: str):
        self.pg.select_option("#structureType", t)
        self.wait(1500)

    def key(self, name: str, value, scope=".workspace:visible, .page:visible"):
        """Set a config key through its form control (input or select named <key>)."""
        loc = self.pg.locator(f'main:visible [name="{name}"]').first
        if loc.count() == 0:
            raise RuntimeError(f"no form control for key {name!r}")
        det = loc.locator("xpath=ancestor::details[1]")
        for _ in range(4):                                  # open collapsed groups holding the control
            if loc.is_visible():
                break
            anc = loc.locator("xpath=ancestor::details[not(@open)]")
            if anc.count() == 0:
                break
            anc.last.evaluate("e => e.open = true")
        loc.scroll_into_view_if_needed()
        tag = loc.evaluate("e => e.tagName")
        if tag == "SELECT":
            loc.select_option(str(value))
        else:
            loc.fill(str(value))
            loc.press("Tab")
        self.wait(250)

    def seg(self, key: str, value: str):
        """Segmented choice buttons (data-key)."""
        self.pg.locator(f'main:visible [data-key="{key}"] button[value="{value}"]').first.click()
        self.wait(250)

    def labelled(self, label: str, value, root="#props"):
        """Type into a numeric field of the planform inspector by its aria-label (e.g. 'Span in m')."""
        loc = self.pg.locator(f'{root} input[aria-label="{label}"]').first
        loc.scroll_into_view_if_needed()
        loc.fill(str(value))
        loc.press("Tab")
        self.wait(250)

    def open_details(self, summary_text: str, root="main:visible"):
        d = self.pg.locator(f"{root} details:not([open]) > summary:has-text('{summary_text}')")
        if d.count():
            d.first.click()
            self.wait(300)

    def click(self, sel: str, wait=500):
        self.pg.locator(sel).first.click()
        self.wait(wait)

    def upload(self, paths, wait=3000):
        """Drop / browse FE files in the Structure step (the 'Browse...' file chooser of the 3D drop zone)."""
        paths = [paths] if isinstance(paths, str) else list(paths)
        inp = self.pg.locator("#viewDropPick, #formStructure input[type=file]")
        for i in range(inp.count()):
            try:
                inp.nth(i).set_input_files(paths)
                self.wait(wait)
                return
            except Exception:
                continue
        raise RuntimeError("no file input found")

    def set_config_text(self, text: str):
        """Replace the Config text of the Run step: open the Config text pane, Edit as text, fill, Apply."""
        seg = self.pg.locator('#bottomSeg button[data-pane="config"]')
        if seg.count():
            seg.first.click()
            self.wait(300)
        if self.pg.locator("#cfgText").evaluate("t => t.readOnly"):
            self.pg.locator('#cfgTextBar button:has-text("Edit as text")').click()
            self.wait(300)
        self.pg.fill("#cfgText", text)
        self.pg.locator("#cfgText").dispatch_event("input")
        self.wait(300)
        apply = self.pg.locator('#cfgTextBar button:has-text("Apply")')
        if apply.count() and apply.first.is_enabled():
            apply.first.click()
        else:
            done = self.pg.locator('#cfgTextBar button:has-text("Done")')
            if done.count():
                done.first.click()
        self.wait(600)

    # ------------------------------------------------------------------ canvas
    def _calib(self):
        box = self.pg.locator("#editorCanvas").bounding_box()
        pts = []
        for fx, fy in ((0.3, 0.7), (0.7, 0.3)):
            sx, sy = box["x"] + box["width"] * fx, box["y"] + box["height"] * fy
            self.pg.mouse.move(sx, sy)
            self.wait(120)
            t = self.pg.inner_text("#cursorPos")
            m = re.findall(r"-?\d+\.?\d*(?:e-?\d+)?", t)
            pts.append((sx, sy, float(m[0]), float(m[1])))
        (sx0, sy0, x0, y0), (sx1, sy1, x1, y1) = pts
        ax = (sx1 - sx0) / (x1 - x0)
        ay = (sy1 - sy0) / (y1 - y0)
        return lambda x, y: (sx0 + (x - x0) * ax, sy0 + (y - y0) * ay)

    def drag_world(self, p0, p1, steps=12):
        """Drag on the 2D planform from world (x, y) to (x, y) [m]; needs a calibration at the current zoom."""
        f = self._calib()
        (a, b), (c, d) = f(*p0), f(*p1)
        self.pg.mouse.move(a, b)
        self.pg.mouse.down()
        self.pg.mouse.move((a + c) / 2, (b + d) / 2, steps=steps)
        self.pg.mouse.move(c, d, steps=steps)
        self.pg.mouse.up()
        self.wait(500)

    def click_world(self, p):
        f = self._calib()
        a, b = f(*p)
        self.pg.mouse.click(a, b)
        self.wait(400)

    def tool(self, name: str):
        self.pg.click(f'#toolSeg button[data-tool="{name}"]')
        self.wait(300)

    def view2d(self):
        self.pg.click('#viewMode button[data-view="2d"]')
        self.wait(500)

    def view3d(self):
        self.pg.click('#viewMode button[data-view="3d"]')
        self.wait(700)

    def fit(self):
        self.pg.click("#btnFit")
        self.wait(400)

    # ------------------------------------------------------------------ run / results
    def run(self, name: str, timeout=900):
        """Run step: name the run, click Run, wait until the job ends. Returns the final job badge text."""
        self.tab("run")
        self.pg.fill("#runName", name)
        self.pg.locator("#runName").dispatch_event("change")
        self.pg.click("#btnRunBig")
        t0 = time.time()
        self.wait(800)
        rep = self.pg.locator('button:has-text("Replace “")')   # a re-walk meets its own earlier run: replace it
        if rep.count() and rep.first.is_visible():
            rep.first.click()
            self.wait(800)
        while time.time() - t0 < timeout:
            if rep.count() and rep.first.is_visible():      # the dialog can come after the pre-run check
                rep.first.click()
                self.wait(800)
                continue
            if self.pg.locator("#btnResultBig").is_visible():
                break
            if self.pg.locator("#btnRunBig").is_visible() and time.time() - t0 > 4:
                break
            self.wait(1000)
        while time.time() - t0 < timeout and "running" in self.pg.inner_text("#jobBadge").lower():
            self.wait(1000)                                 # the Run button re-appears a moment before the badge flips
        self.wait(600)
        return self.pg.inner_text("#jobBadge")

    def results(self, view=None):
        """Open the results of the last run; optionally select a view tab by its button text."""
        self.pg.locator("#btnResultBig").click()
        self.wait(2500)
        if view:
            self.result_view(view)

    def result_views(self):
        return [b.inner_text() for b in self.pg.locator("#viewSeg button").all()]

    def result_view(self, text: str, wait=2000):
        b = self.pg.locator(f'#viewSeg button:text-is("{text}")')
        if b.count():
            b.first.click()
            self.wait(wait)
            return True
        return False

    def diag(self):
        """Text of the diagnostics pane."""
        self.pg.click('#bottomSeg button[data-pane="diag"]')
        self.wait(300)
        return self.pg.inner_text("#diagView")
