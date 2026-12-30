"""Nastran aero deck: SPLINE4 (AELIST boxes + SET1 grids, METH IPS / TPS) and aero_deck on the flutter route.

The deck is a tiny synthetic one written here: a clamped aluminium plate (CQUAD4, 1.0 m x 0.3 m) with one
CAERO1 over it.  The same deck with SPLINE1 (BOX1..BOX2 = every box, surface spline) is a second spelling of the
same spline, so the two flutter runs must agree (consistency check, not a validation)."""
from pathlib import Path

import numpy as np
import pytest

from flaap.io.nastran_aero import STOP_CARDS, AeroDeckError, read_aero_deck
from flaap.io.results_txt import read_result
from flaap.launcher import parse_text, resolve, run_config


def _f(x):
    """One 8-character small-field entry."""
    if isinstance(x, str):
        return x.ljust(8)
    if isinstance(x, int):
        return str(x).ljust(8)
    for p in range(6, 0, -1):
        s = f"{x:.{p}f}".rstrip("0")
        if len(s) <= 8:
            return s.ljust(8)
    raise ValueError(x)


def _card(name, *fields):
    """A small-field card with continuation lines every 8 fields."""
    out, f = [], list(fields)
    out.append(name.ljust(8) + "".join(_f(x) for x in f[:8]))
    f = f[8:]
    while f:
        out.append(" " * 8 + "".join(_f(x) for x in f[:8]))
        f = f[8:]
    return out


def _deck(spline="SPLINE4", meth="IPS", dz="", more=()):
    xs, ys = [0.0, 0.15, 0.3], [0.0, 0.25, 0.5, 0.75, 1.0]
    gid = {(i, j): 100 + 10 * j + i for j in range(len(ys)) for i in range(len(xs))}
    L = ["SOL 103", "CEND", "SPC = 1", "METHOD = 10", "BEGIN BULK",
         *_card("EIGRL", 10, "", "", 6),
         *_card("MAT1", 1, "7.0+10", "", 0.33, 2700.0),
         *_card("PSHELL", 1, 1, 0.002, 1, "", 1)]
    for (i, j), g in gid.items():
        L += _card("GRID", g, "", xs[i], ys[j], 0.0)
    eid = 1
    for j in range(len(ys) - 1):
        for i in range(len(xs) - 1):
            L += _card("CQUAD4", eid, 1, gid[i, j], gid[i + 1, j], gid[i + 1, j + 1], gid[i, j + 1])
            eid += 1
    L += _card("SPC1", 1, 123456, *[gid[i, 0] for i in range(len(xs))])
    # aero: one CAERO1 over the plate, 4 span x 2 chord boxes (ids 1001..1008), AERO REFC = chord
    L += _card("AERO", 0, "", 0.3, 1.225)
    L += _card("PAERO1", 1000)
    L += _card("CAERO1", 1000, 1000, 0, 4, 2, "", "", 1, 0.0, 0.0, 0.0, 0.3, 0.0, 1.0, 0.0, 0.3)
    L += _card("SET1", 50, *[g for (i, j), g in gid.items() if j > 0])
    if spline == "SPLINE4":
        L += _card("AELIST", 60, 1000, "THRU", 1007)
        L += _card("SPLINE4", 70, 1000, 60, "", 50, dz, meth, "BOTH", *more)
    else:
        L += _card("SPLINE1", 70, 1000, 1000, 1007, 50, *([dz] if dz != "" else []))
    L += ["ENDDATA"]
    return "\n".join(L) + "\n"


def _write(tmp_path, name, text):
    p = tmp_path / name
    p.write_text(text, encoding="utf-8")
    return p


def test_spline4_parsing(tmp_path):
    assert "SPLINE4" not in STOP_CARDS
    d = read_aero_deck(str(_write(tmp_path, "s4.bdf", _deck())))
    assert not d.unsupported
    assert sum(c["nbox"] for c in d.caero) == 8
    (sp,) = d.splines
    assert sp["type"] == "SPLINE4" and sp["caero"] == 1000 and sp["method"] == "ips"
    assert sp["aelist"] == 60 and sp["setg"] == 50
    assert len(sp["boxes"]) == 8 and len(sp["grids"]) == 12
    d = read_aero_deck(str(_write(tmp_path, "s4t.bdf", _deck(meth="TPS"))))
    assert d.splines[0]["method"] == "tps"
    d = read_aero_deck(str(_write(tmp_path, "s4f.bdf", _deck(meth="FPS"))))
    assert not d.unsupported and d.splines[0]["method"] == "fps" and d.splines[0]["plate_mesh"] == (10, 10)
    d = read_aero_deck(str(_write(tmp_path, "s4g.bdf", _deck(meth="FPS", more=(6, 12)))))
    assert d.splines[0]["plate_mesh"] == (6, 12)
    with pytest.raises(AeroDeckError, match="NELEM"):
        read_aero_deck(str(_write(tmp_path, "s4h.bdf", _deck(meth="FPS", more=(-1, 12)))))
    d = read_aero_deck(str(_write(tmp_path, "s4r.bdf", _deck(meth="RIS", more=("", "", "", 0.8)))))
    assert not d.unsupported and d.splines[0]["method"] == "wf2" and d.splines[0]["rcore"] == 0.8
    d = read_aero_deck(str(_write(tmp_path, "s4w.bdf", _deck(meth="RIS", more=("", "", "WF0", 0.8)))))
    assert d.splines[0]["method"] == "wf0"
    with pytest.raises(AeroDeckError, match="RCORE"):
        read_aero_deck(str(_write(tmp_path, "s4n.bdf", _deck(meth="RIS"))))
    with pytest.raises(AeroDeckError, match="FTYPE"):
        read_aero_deck(str(_write(tmp_path, "s4x.bdf", _deck(meth="RIS", more=("", "", "WF4", 0.8)))))
    d = read_aero_deck(str(_write(tmp_path, "s4b.bdf", _deck(meth="BAD"))))
    assert "SPLINE4 METH BAD" in d.unsupported


def _cfg(deck, mode="pk", extra=""):
    return (f"model flutter\nmode {mode}\nstructure nastran\nstructure_file {deck.as_posix()}\n"
            f"aero_deck {deck.as_posix()}\nnmodes 4\nmach 0.0\ndensity 1.225\nvelocities 5, 120, 24\n"
            f"kmax 1.0\nnk 6\nplots false\n{extra}")


def test_flutter_preflight_accepts_aero_deck(tmp_path):
    deck = _write(tmp_path, "s4.bdf", _deck())
    for mode in ("pk", "k", "p"):
        _, rep = resolve(parse_text(_cfg(deck, mode)))
        assert not rep.has_errors(), [d.message for d in rep.diagnostics]
    # surfaceN alongside aero_deck: the deck's panels win, the preflight says so (as on the trim route)
    _, rep = resolve(parse_text(_cfg(deck, extra="surface1 w, 0, 0, 0, 0.3, 0, 1, 0, 0.3, 2, 4\n")))
    assert "CFG-CONFLICT-002" in {d.code for d in rep.diagnostics}


def test_flutter_run_spline4_equals_spline1(tmp_path):
    res = {}
    for kind in ("SPLINE4", "SPLINE1"):
        deck = _write(tmp_path, f"{kind}.bdf", _deck(kind))
        cfg = _write(tmp_path, f"config_{kind}.txt", _cfg(deck))
        out = tmp_path / kind
        run_config(cfg, output_dir=out, verbose=False)
        r = read_result(out / "results.txt")
        assert r["status"] == "ok", r.get("error")
        assert r["summary"]["n_boxes"] == 8
        res[kind] = (r["summary"]["flutter_pk"], read_result(out / "flutter_pk.txt"))
    (fa, a), (fb, b) = res["SPLINE4"], res["SPLINE1"]
    assert 5.0 < fa["velocity"] < 120.0                   # the plate flutters inside the sweep
    assert fa["velocity"] == pytest.approx(fb["velocity"], rel=1e-9)
    assert fa["freq_hz"] == pytest.approx(fb["freq_hz"], rel=1e-9)
    for key in ("V", "freq", "g", "k"):
        assert np.allclose(np.asarray(a[key], float), np.asarray(b[key], float), rtol=1e-8, atol=1e-10,
                           equal_nan=True), key


def _speed(tmp_path, name, **kw):
    deck = _write(tmp_path, f"{name}.bdf", _deck(**kw))
    run_config(_write(tmp_path, f"config_{name}.txt", _cfg(deck)), output_dir=tmp_path / name, verbose=False)
    r = read_result(tmp_path / name / "results.txt")
    assert r["status"] == "ok", r.get("error")
    return r["summary"].get("flutter_pk", {}).get("velocity")


def test_flutter_with_dz_and_ris(tmp_path):
    ref = _speed(tmp_path, "ips")
    assert _speed(tmp_path, "dz_small", dz=1e-6) == pytest.approx(ref, rel=1e-3)
    assert _speed(tmp_path, "dz_s1", spline="SPLINE1", dz=0.01) == pytest.approx(
        _speed(tmp_path, "dz_s4", dz=0.01), rel=1e-9)
    assert _speed(tmp_path, "ris", meth="RIS", more=("", "", "WF2", 1.5)) == pytest.approx(ref, rel=0.05)
    assert _speed(tmp_path, "dz_s4b", dz=0.01) != pytest.approx(ref, rel=1e-4)
