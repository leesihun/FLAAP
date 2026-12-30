"""Flight points of a flutter analysis read from the deck (key ``aero_deck_flutter``).

A ZAERO input file and a Nastran run deck both say at which Mach number, density and speeds the flutter equation is
solved.  :func:`read_deck_flutter` turns one FLUTTER card, with the cards it names, into FLAAP's own keys, so a deck
runs without copying numbers (and converting units) by hand:

ZAERO    ``FLUTTER`` (SYM, NMODE, TABDMP, MLIST) with ``FIXMDEN`` (fixed Mach and density, speeds), ``FIXMACH`` (fixed
         Mach, speed - density pairs), ``FIXMATM`` (fixed Mach, altitudes) or ``FIXHATM`` (fixed altitude, Mach
         numbers); the Mach number and reduced frequencies come from ``MKAEROZ``, another atmosphere from ``ATMOS``.
         These cards carry their own units.
Nastran  ``FLUTTER`` with its ``FLFACT`` lists (values, ``THRU`` with the FMID spacing), the density ratio times RHOREF
         of ``AERO``, reduced frequencies of ``MKAERO1``, ``SDAMP`` / ``TABDMP1`` with PARAM KDAMP and PARAM LMODES.
         The numbers are in the units of the deck: ``length_scale`` / ``mass_scale``.

Card layouts: MSC Nastran Quick Reference Guide (FLFACT pp. 1982-1983, FLUTTER pp. 1997-1999); ZAERO cards as in the
input listings of the ZAERO Applications Manual (units SLIN, SLUG, LBM, G, KG, LBF/, N/ and IN, FT, M, MM, CM, KM).
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass, field

import numpy as np

from ..errors import InputError

KEY = "aero_deck_flutter"
#: the gaps between the points of the deck are divided until the sweep has about this many steps: the
#: flutter point is interpolated between points, and the few speeds of a deck shift it by one or two per cent
STEPS = 100
#: fewer reduced frequencies than this in the deck are too few for FLAAP's interpolation of Q(k)
MIN_K = 6
_LEN = {"IN": 0.0254, "FT": 0.3048, "M": 1.0, "MM": 1e-3, "CM": 1e-2, "KM": 1e3}
_MASS = {"SLIN": 175.126835, "SLUG": 14.5939029, "LBM": 0.45359237, "G": 1e-3, "KG": 1.0}
_FORCE = {"LBF/": 4.4482216152605, "N/": 1.0}                      # force unit / g: mass = force / (length / s^2)
_NAMES = frozenset(("FLUTTER", "FIXMDEN", "FIXMACH", "FIXMATM", "FIXHATM", "MKAEROZ", "ATMOS", "FLFACT", "AERO",
                    "AEROZ", "MKAERO1", "MKAERO2", "TABDMP1", "SET1", "SETADD", "PARAM"))


#: the cards read here (the reader of the aero model lists them as skipped)
CARDS = frozenset("FLUTTER FLFACT MKAERO1 MKAERO2 MKAEROZ FIXMDEN FIXMACH FIXMATM FIXHATM TABDMP1 ATMOS MLIST".split())
THICKNESS = ("the MKAEROZ card asks for the thickness of the section (METHOD 2): thickness_section deck takes it from "
             "the deck, without that key the wing is a flat plate")


@dataclass
class DeckFlutter:
    sid: int
    keys: dict                                                     # FLAAP keys and values (SI)
    taken: list = field(default_factory=list)                      # sentences: what was read
    notes: list = field(default_factory=list)                      # sentences: what was left out, and why


def _fail(msg, hint=None):
    raise InputError(msg, field_name=KEY, hint=hint)


def _num(x, what):
    from .nastran import _f
    try:
        return float(_f(str(x).strip()))
    except ValueError:
        _fail(f"{what}: {str(x).strip()!r} is not a number.")


def _int(x, what, default=0):
    return int(round(_num(x, what))) if str(x).strip() else default


def _pad(d, n):
    return [str(x).strip() for x in d] + [""] * max(0, n - len(d))


def _values(d, what):
    return [_num(x, what) for x in d if str(x).strip()]


def _fmt(xs):
    xs = [f"{x:g}" for x in xs]
    return ", ".join(xs if len(xs) <= 8 else xs[:3] + ["..."] + xs[-2:])


def flfact(d) -> list:
    """Values of an FLFACT card: a plain list, or ``F1 THRU FNF NF FMID`` (FMID default: the middle)."""
    v = [str(x).strip() for x in d[1:]]
    if len(v) > 1 and v[1].upper() == "THRU":
        v = _pad(v, 5)
        f1, fn, n = _num(v[0], "FLFACT"), _num(v[2], "FLFACT"), _int(v[3], "FLFACT NF")
        mid = _num(v[4], "FLFACT") if v[4] else 0.5 * (f1 + fn)
        if n < 2 or not min(f1, fn) < mid < max(f1, fn):
            _fail(f"FLFACT {d[0]}: THRU needs NF of at least 2 and FMID between F1 and FNF.")
        i = np.arange(1, n + 1, dtype=float)
        num = f1 * (fn - mid) * (n - i) + fn * (mid - f1) * (i - 1)
        return list(num / ((fn - mid) * (n - i) + (mid - f1) * (i - 1)))
    return _values(v, f"FLFACT {d[0]}")


class _Cards:
    def __init__(self, path):
        from .nastran_fe import _deck_lines, _tokenize
        self.control, bulk = _deck_lines(str(path), [])[:2]
        self.by = {}
        for name, d, _ in _tokenize(bulk):
            if name in _NAMES:
                self.by.setdefault(name, []).append(_pad(d, 16))
        self.zaero = "AEROZ" in self.by or any(k in self.by for k in ("FIXMDEN", "FIXMACH", "FIXMATM", "FIXHATM"))

    def all(self, name, i) -> list:
        return [d for d in self.by.get(name, []) if d[0] and _int(d[0], name) == i]

    def one(self, name, i, who):
        c = self.all(name, i)
        if not c:
            _fail(f"{who} names {name} {i}, which is not in the deck.")
        return c[0]

    def ids(self, name):
        return sorted({_int(d[0], name) for d in self.by.get(name, []) if d[0]})

    def case(self, word) -> list:
        """Integers of ``word = n`` in the case control, in order, without repeats."""
        rx = re.compile(rf"^\s*{word}\s*=\s*(\d+)", re.I)
        out = []
        for ln in self.control:
            m = rx.match(str(ln).split("$", 1)[0])
            if m and int(m.group(1)) not in out:
                out.append(int(m.group(1)))
        return out

    def param(self, name):
        for d in self.by.get("PARAM", []):
            if d[0].upper() == name:
                return d[1]
        return ""


def _pick(c, want):
    ids = c.ids("FLUTTER")
    if not ids:
        _fail("the deck has no FLUTTER card.", hint=f"remove the {KEY} line and give mach, density and velocities")
    words = ", ".join(map(str, ids))
    if str(want).strip().lower() == "auto":
        used = [i for i in c.case("FMETHOD" if not c.zaero else "FLUTTER") if i in ids]
        if len(used) == 1:
            return used[0]
        if len(ids) == 1:
            return ids[0]
        _fail(f"the deck has several flutter analyses (FLUTTER {words}); say which one.", hint=f"{KEY} {ids[0]}")
    try:
        sid = int(float(str(want)))
    except ValueError:
        _fail(f"{KEY} is the number of a FLUTTER card, or auto (here {want!r}).", hint=f"{KEY} {ids[0]}")
    if sid not in ids:
        _fail(f"the deck has no FLUTTER card {sid}; it has {words}.", hint=f"{KEY} {ids[0]}")
    return sid


def _even(v) -> bool:
    return np.abs(np.linspace(v[0], v[-1], len(v)) - v).max() <= 1e-4 * abs(v[-1] - v[0])


def _count(n) -> int:
    """Points of an even range of ``n`` points after dividing its steps (the ``n`` points stay in it)."""
    return (n - 1) * max(1, int(np.ceil(STEPS / (n - 1)))) + 1


def _divide(rows) -> list:
    """Rows (points) with the gaps divided evenly in the first column; the given rows stay."""
    rows = np.asarray(rows, float).reshape(len(rows), -1)
    gap = np.abs(np.diff(rows[:, 0]))
    h = gap.sum() / STEPS
    out = [rows[0]]
    for a, b, g in zip(rows, rows[1:], gap):
        n = max(1, int(np.ceil(g / h - 1e-9))) if h > 0 else 1
        out += [a + (b - a) * j / n for j in range(1, n)] + [b]
    return [[float(x) for x in r] for r in out]


def _speeds(keys, v):
    """Speeds [m/s] at one density as ``velocities``: the range of the deck, at least as finely as its closest points
    (uneven speeds are swept evenly over the same range)."""
    v = sorted({abs(x) for x in v if x != 0.0})
    if not v:
        _fail("the flutter analysis has no speed other than zero.")
    if len(v) == 1:
        _fail(f"the flutter analysis has one speed only ({v[0]:g} m/s); a flutter point needs a range.",
              hint=f"velocities {0.5 * v[0]:g}, {1.5 * v[0]:g}, 51   # the deck's other values are still used")
    n = len(v) if _even(v) else 1 + min(1000, math.ceil((v[-1] - v[0]) / min(b - a for a, b in zip(v, v[1:]))))
    keys["velocities"] = [v[0], v[-1], _count(n)]


def _k_list(keys, r, ks, card):
    ks = sorted({x for x in ks})
    if len(ks) >= MIN_K:
        keys["k_list"] = ks
        r.taken.append(f"{len(ks)} reduced frequencies {ks[0]:g} to {ks[-1]:g} ({card})")
    elif ks:
        r.notes.append(f"the {len(ks)} reduced frequencies of {card} ({_fmt(ks)}) are too few for the interpolation "
                       f"of the air loads and are not used; kmax / nk or k_list set the frequencies")


def _damping(keys, r, c, tid, zaero):
    cards = c.all("TABDMP1", tid)
    if not cards:
        r.notes.append(f"TABDMP1 {tid} is not in the deck: no damping is taken from it")
        return
    d = cards[0]
    typ = d[1].upper() or "G"
    if typ not in ("G", "CRIT", "Q"):
        _fail(f"TABDMP1 {tid}: type {d[1]!r} is not G, CRIT or Q.")
    vals = []
    for x in d[8:]:
        if x.upper() == "ENDT":
            break
        if x and x.upper() != "SKIP":
            vals.append(_num(x, f"TABDMP1 {tid}"))
    if len(vals) < 2 or len(vals) % 2:
        _fail(f"TABDMP1 {tid} needs pairs of frequency and damping.")
    f, y = np.array(vals[0::2]), np.array(vals[1::2])
    if typ == "Q" and (y <= 0).any():
        _fail(f"TABDMP1 {tid}: a quality factor Q must be positive.")
    g = {"G": y, "CRIT": 2.0 * y, "Q": 1.0 / np.where(y > 0, y, 1.0)}[typ]
    if not g.any():
        keys["damping"] = 0.0
        return
    # Nastran: B = g K / w (viscous, zeta = g / 2) unless PARAM KDAMP is -1, then (1 + i g) K; ZAERO: (1 + i g) K
    structural = zaero or c.param("KDAMP").replace(" ", "").startswith("-1")
    y = g if structural else 0.5 * g
    keys["damping_table"] = [float(x) for p in zip(f, y) for x in p]
    keys["damping_type"] = "g" if structural else "zeta"
    r.taken.append(f"modal damping of TABDMP1 {tid} ({'structural g' if structural else 'fraction of critical'} "
                   f"{y.min():g}{'' if y.min() == y.max() else f' to {y.max():g}'})")


def _set(c, sid, who, seen=()):
    from .nastran_aero import _expand
    if sid in seen:
        _fail(f"{who}: SETADD {sid} contains itself.")
    out = []
    for d in c.all("SETADD", sid):
        for x in d[1:]:
            if x:
                out += _set(c, _int(x, f"SETADD {sid}"), who, (*seen, sid))
    for d in c.all("SET1", sid):
        out += _expand(d[1:])
    if not out:
        _fail(f"{who} names SET1 / SETADD {sid}, which is not in the deck or is empty.")
    return sorted(set(out))


# ------------------------------------------------------------------------------------------------ ZAERO
def _units(mu, lu, card):
    mu, lu = mu.upper(), lu.upper()
    if lu not in _LEN:
        _fail(f"{card}: length unit {lu or 'blank'} is not one of {', '.join(_LEN)}.")
    L = _LEN[lu]
    if mu in _FORCE:
        return _FORCE[mu] / L, L
    if mu not in _MASS:
        _fail(f"{card}: mass unit {mu or 'blank'} is not one of {', '.join((*_MASS, *_FORCE))}.")
    return _MASS[mu], L


def _atmos(c, i, card):
    """``at(altitude [m]) -> (sound speed [m/s], density [kg/m^3])`` of the ATMOS table ``i`` (0: standard)."""
    if i == 0:
        from ..atmosphere import isa
        return lambda h: (isa(h).speed_of_sound, isa(h).density)
    d = c.one("ATMOS", i, card)
    m, L = _units(d[1], d[2], f"ATMOS {i}")
    x = _values(d[8:], f"ATMOS {i}")
    if len(x) < 8 or len(x) % 4:
        _fail(f"ATMOS {i} needs rows of altitude, sound speed, density and temperature.")
    t = np.array(x).reshape(-1, 4)
    t = t[np.argsort(t[:, 0])]
    h, a, rho = t[:, 0] * L, t[:, 1] * L, t[:, 2] * m / L ** 3

    def at(z):
        if not h[0] - 1e-6 <= z <= h[-1] + 1e-6:
            _fail(f"{card}: altitude {z:g} m is outside ATMOS {i} ({h[0]:g} to {h[-1]:g} m).")
        return float(np.interp(z, h, a)), float(np.interp(z, h, rho))
    return at


def _zaero(c, r):
    f = c.one("FLUTTER", r.sid, "the run")
    keys, me = r.keys, f"FLUTTER {r.sid}"
    sym = f[1].upper()[:4]
    half = not any(d[1].upper().startswith("N") for d in c.by.get("AEROZ", []))
    if half and sym[:3] in ("SYM", "ANT"):
        keys["symmetry"] = "antisymmetric" if sym.startswith("ANT") else "symmetric"
    if _int(f[3], me) > 0:
        keys["nmodes"] = _int(f[3], me)
        r.taken.append(f"the first {keys['nmodes']} modes")
    if _int(f[4], me):
        _damping(keys, r, c, _int(f[4], me), True)
    if _int(f[5], me):
        keys["modes_omit"] = _set(c, _int(f[5], me), me)
        r.taken.append(f"modes left out: {', '.join(map(str, keys['modes_omit']))}")
    if _int(f[6], me):
        r.notes.append(f"the mass change CONMLST {f[6]} of {me} is not read: use variationN mass or point_mass")
    fix = _int(f[2], me)

    def with_thickness(i):
        if abs(_int(c.one("MKAEROZ", i, me)[2], f"MKAEROZ {i}")) == 2 and THICKNESS not in r.notes:
            r.notes.append(THICKNESS)

    found = [(n, d) for n in ("FIXMDEN", "FIXMACH", "FIXMATM", "FIXHATM") for d in c.all(n, fix)]
    if not found:
        _fail(f"{me} names the flight points {fix}, but the deck has no FIXMDEN, FIXMACH, FIXMATM or FIXHATM card "
              "with this number.")
    name, d = found[0]
    card = f"{name} {fix}"

    def aero(i):
        m = c.one("MKAEROZ", i, card)
        with_thickness(i)
        return _num(m[1] or 0.0, f"MKAEROZ {i}"), _values(m[8:], f"MKAEROZ {i}"), f"MKAEROZ {i}"

    x = _values(d[8:], card)
    if not x:
        _fail(f"{card} has no flight points on its continuation lines.")
    if name == "FIXHATM":
        m, L = _units(d[3], d[4], card)
        h = _num(d[1] or 0.0, card) * L
        if _int(d[2], card):
            _fail(f"{card} takes its atmosphere from ATMOS {d[2]}: give that table with atmosphere_file and the "
                  "Mach numbers with mach_list.", hint="sweep mach   # with altitude, mach_list and atmosphere_file")
        sets = [aero(int(round(i))) for i in x]
        ml = sorted({s[0] for s in sets})
        if ml[0] <= 0:
            _fail(f"{card}: a matched point needs Mach numbers above zero.")
        keys.update(altitude=h, mach=ml[0])
        if len(ml) > 1:
            keys.update(sweep="mach", mach_list=ml)
        r.taken.insert(0, f"altitude {h:g} m, Mach {_fmt(ml)} ({card}, matched points)")
        common = sets[0][1]
        if all(s[1] == common for s in sets):
            _k_list(keys, r, common, sets[0][2])
        else:
            r.notes.append("the MKAEROZ cards have different reduced frequencies: kmax / nk or k_list set them")
        return
    mach, ks, mk = aero(_int(d[1], card))
    keys["mach"] = mach
    m, L = _units(d[3], d[4], card)
    rs = m / L ** 3
    if name == "FIXMDEN":
        rho = _num(d[2], f"{card} density") * rs
        keys["density"] = rho
        v = [a * L for a in x]
        _speeds(keys, v)
        r.taken.insert(0, f"Mach {mach:g}, density {rho:.5g} kg/m^3, {len(v)} speeds {min(v):.4g} to {max(v):.4g} m/s "
                          f"({card})")
    elif name == "FIXMACH":
        if len(x) < 4 or len(x) % 2:
            _fail(f"{card} needs at least two pairs of speed and density.")
        p = [(a * L, b * rs) for a, b in zip(x[0::2], x[1::2])]
        keys.update(sweep="pairs", pair_type="density", sweep_pairs=[y for q in _divide(p) for y in q])
        r.taken.insert(0, f"Mach {mach:g}, {len(p)} pairs of speed and density ({card})")
    else:
        if mach <= 0:
            _fail(f"{card}: a matched point needs a Mach number above zero.")
        idatm = _int(d[2], card)
        h = [a * L for a in x]
        if len(set(h)) < 2:
            _fail(f"{card} needs at least two altitudes.")
        s = sorted(set(h))
        if not idatm and _even(s):
            keys.update(sweep="altitude", altitudes=[s[0], s[-1], _count(len(s))])
        else:                                                      # from high to low: the speed increases
            at = _atmos(c, idatm, card)
            keys.update(sweep="pairs", pair_type="density",
                        sweep_pairs=[y for z, in _divide(s[::-1]) for y in (mach * at(z)[0], at(z)[1])])
        r.taken.insert(0, f"Mach {mach:g}, {len(s)} altitudes {s[0]:g} to {s[-1]:g} m ({card}, matched points"
                          + (f", ATMOS {idatm})" if idatm else ")"))
    _k_list(keys, r, ks, mk)


# ------------------------------------------------------------------------------------------------ Nastran
def _nastran(c, r, ls, ms, mach):
    f = c.one("FLUTTER", r.sid, "the run")
    keys, me = r.keys, f"FLUTTER {r.sid}"
    method = f[1].upper()
    if method not in ("K", "KE", "PK", "PKNL", "PKS", "PKNLS"):
        _fail(f"{me}: method {f[1] or 'blank'} is not one of K, KE, PK, PKNL, PKS, PKNLS.")
    lists = []
    for k, what in ((2, "density"), (3, "Mach"), (4, "speed" if method.startswith("PK") else "reduced frequency")):
        if not f[k]:
            _fail(f"{me} has no {what} list (FLFACT).")
        x = flfact(c.one("FLFACT", _int(f[k], me), me))
        if not x:
            _fail(f"FLFACT {f[k]} ({what} of {me}) is empty.")
        lists.append(x)
    dens, machs, third = lists
    ref = next((d for d in c.by.get("AERO", [])), None)
    if ref is None or not ref[3]:
        _fail(f"{me} gives density ratios, but the deck has no AERO card with RHOREF.",
              hint="density 1.225   # and mach, velocities by hand")
    rho0 = _num(ref[3], "AERO RHOREF") * ms / ls ** 3
    ml = sorted(set(machs))
    if len(ml) > 1 and mach is None:
        _fail(f"{me} has several Mach numbers ({_fmt(ml)}); one run solves one of them.",
              hint=f"mach {ml[0]:g}   # or study_key mach, study_values {_fmt(ml)}")
    use = ml[0] if mach is None or len(ml) == 1 else min(ml, key=lambda x: abs(x - mach))
    if mach is not None and abs(use - mach) > 1e-6:
        r.notes.append(f"Mach {mach:g} of the config is not in {me} ({_fmt(ml)})")
    keys["mach"] = use
    if method in ("PKNL", "PKNLS"):
        if not len(dens) == len(machs) == len(third):
            _fail(f"{me} ({method}) needs as many densities as Mach numbers and speeds ({len(dens)}, {len(machs)}, "
                  f"{len(third)}).")
        p = [(abs(v) * ls, q * rho0) for q, a, v in zip(dens, machs, third) if a == use and v != 0.0]
        if len(p) < 2:
            _fail(f"{me} ({method}) has {len(p)} point at Mach {use:g}; a flutter point needs at least two.",
                  hint="sweep altitude   # matched points at a fixed Mach number, or mach_list")
        if len({q for _, q in p}) == 1:
            keys["density"] = p[0][1]
            _speeds(keys, [v for v, _ in p])
        else:
            keys.update(sweep="pairs", pair_type="density", sweep_pairs=[y for q in _divide(p) for y in q])
        r.taken.append(f"Mach {use:g}, {len(p)} pairs of speed and density ({me}, {method})")
    else:
        rho = [q * rho0 for q in dens]
        keys["density"] = rho[0]
        if len(rho) > 1:
            r.notes.append(f"{me} has {len(rho)} densities ({_fmt(rho)} kg/m^3); the first is used (study_key density "
                           "runs them all)")
        if method.startswith("PK"):
            v = [x * ls for x in third]
            _speeds(keys, v)
            r.taken.append(f"Mach {use:g}, density {rho[0]:.5g} kg/m^3, {len(v)} speeds {min(map(abs, v)):.4g} to "
                           f"{max(map(abs, v)):.4g} m/s ({me}, {method})")
        else:
            r.taken.append(f"Mach {use:g}, density {rho[0]:.5g} kg/m^3 ({me}, {method})")
            _k_list(keys, r, third, f"FLFACT {f[4]}")
            r.notes.append(f"{me} is a {method} analysis and has no speeds: velocities stays the config's")
    if "k_list" not in keys and method.startswith("PK"):
        ks = [x for name in ("MKAERO1", "MKAERO2") for d in c.by.get(name, []) for x in _mk(name, d, use)]
        _k_list(keys, r, ks, "MKAERO1")
    sd = c.case("SDAMP(?:AMPING)?(?:\\s*\\(\\s*STRUC\\w*\\s*\\))?")
    if len(sd) == 1:
        _damping(keys, r, c, sd[0], False)
    elif sd:
        r.notes.append(f"the case control has several SDAMP ({', '.join(map(str, sd))}): give damping or damping_table")
    if c.param("LMODES"):
        n = _int(c.param("LMODES"), "PARAM LMODES")
        if n > 0:
            keys["nmodes"] = n
            r.taken.append(f"{n} modes (PARAM LMODES)")


def _mk(name, d, mach):
    if name == "MKAERO2":                                          # pairs of Mach number and k
        v = _values(d, name)
        return [k for m, k in zip(v[0::2], v[1::2]) if m == mach]
    return _values(d[8:], name) if mach in _values(d[:8], name) else []


def read_deck_flutter(path, sid="auto", length_scale=1.0, mass_scale=1.0, mach=None) -> DeckFlutter:
    """FLAAP keys of FLUTTER card ``sid`` (``auto``: the one of the case control, or the only one) of a ZAERO or
    Nastran deck.  ``length_scale`` / ``mass_scale``: units of a Nastran deck; ``mach``: chooses among several Mach
    numbers.  Raises :class:`~flaap.errors.InputError`."""
    c = _Cards(path)
    r = DeckFlutter(_pick(c, sid), {})
    if c.zaero:
        _zaero(c, r)
    else:
        _nastran(c, r, float(length_scale), float(mass_scale), mach)
    return r


#: keys that belong together: when the config gives one of a group, the deck's values of the whole group are left
GROUPS = (("sweep", "velocities", "altitudes", "sweep_pairs", "pair_type", "mach_list", "mach_densities"),
          ("density", "altitude"), ("damping", "mode_damping", "damping_table", "damping_type"),
          ("modes_select", "modes_omit"), ("k_list", "kmax", "nk"), ("nmodes",), ("mach",), ("symmetry",))


def merge(r: DeckFlutter, given) -> tuple[dict, list]:
    """``(keys to set, keys of the config that replace deck values)``; ``given``: the keys of the config."""
    out, over = dict(r.keys), []
    for g in GROUPS:
        mine = [k for k in g if k in given]
        if mine and any(k in out for k in g):
            over += mine
            for k in g:
                out.pop(k, None)
    return out, over


def unused(out, given) -> list:
    """Keys of the config that the deck's flight points leave without effect (matched points, pairs)."""
    if out.get("sweep") in ("pairs", "altitude"):
        return [k for k in ("density", "altitude") if k in given]
    return []
