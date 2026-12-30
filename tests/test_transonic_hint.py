"""CFG-RANGE-007 (transonic Mach with a linear method): its hint must work in the job it is shown in, and a TSD method
without a wing section says that it stays linear (CFG-TSD-020)."""
from pathlib import Path

import pytest

from flaap.launcher import parse_text, resolve
from flaap.launcher.specs import transonic_keys

ROOT = Path(__file__).resolve().parents[1]
CONFIGS = sorted((ROOT / "configs").glob("*/*/config_*.txt"))


def _run(text, path, extra):
    lines = [t for t in text.splitlines() if not t.split() or t.split()[0].rstrip("=") not in extra]
    vals, rep = resolve(parse_text("\n".join(lines + [f"{k} {v}" for k, v in extra.items()]), path))
    return vals, rep.diagnostics


def _errors(diags):
    return {d.code for d in diags if d.severity.name == "ERROR"}


def test_the_hint_is_accepted_by_every_shipped_example():
    seen, ways = 0, set()
    for path in CONFIGS:
        text = path.read_text(encoding="utf8")
        vals, before = _run(text, path, {"mach": 0.8})
        if not any(d.code == "CFG-RANGE-007" for d in before) or (vals["model"], vals.get("mode")) == ("aero", "steady"):
            continue
        keys = transonic_keys(vals)
        ways.add(next((k for k in ("tsd_increment", "aic_correction", "aero_method") if k in keys), None))
        _, after = _run(text, path, {"mach": 0.8, **keys})
        new = _errors(after) - _errors(before)
        if "aic_correction_file" in keys:
            new.discard("CFG-AERODB-002")                    # the user's own file, not there yet
        assert not new, (path.name, keys, new)
        ignored = [d.field for d in after if d.code in ("CFG-KEY-003", "CFG-TSD-020") and d.field in keys]
        assert not ignored, (path.name, ignored)
        seen += 1
    assert seen > 100 and ways == {"tsd_increment", "aic_correction", "aero_method", None}


BASE = "structure goland\nsymmetry symmetric\nmach 0.8\n"


@pytest.mark.parametrize("job, says, hint", [
    ("model flutter\nmode pk\nvelocities 50, 200, 20", "flutter speed", "aero_method tsd, tsd_thickness"),
    ("model gust\nmode discrete\nvelocity 100", "air loads", "tsd_thickness"),
    ("model trim\nmode divergence", "air loads", "aero_method tsd"),
])
def test_the_words_follow_the_job(job, says, hint):
    d = [d for d in _run(f"{job}\n{BASE}", ROOT / "x.txt", {})[1] if d.code == "CFG-RANGE-007"][0]
    assert says in d.message and hint in d.hint
    words = d.hint.split("(config line:")[0]                 # Studio shows this part: no config keys in it
    assert len(words) > 40 and "_" not in words
    assert ("flutter" in d.message) == (says == "flutter speed")


@pytest.mark.parametrize("way, flat, given", [
    ("aero_method tsd", True, "tsd_thickness naca0006"),
    ("aero_method dlm\ntsd_increment goland", True, "tsd_thickness naca0006"),
    ("aero_method dlm\ntsd_increment goland", True, "tsd_alpha 1"),
    ("aic_correction pressure\naic_correction_source tsd", True, "aic_correction_thickness naca0006"),
    ("aero_method dlm", False, ""),
])
def test_a_missing_section_is_reported(way, flat, given):
    text = f"model flutter\nmode pk\nvelocities 50, 200, 20\n{BASE}{way}\n"
    codes = lambda t: [d.code for d in _run(t, ROOT / "x.txt", {})[1]]
    assert ("CFG-TSD-020" in codes(text)) is flat
    assert "CFG-TSD-020" not in codes(text + given)
