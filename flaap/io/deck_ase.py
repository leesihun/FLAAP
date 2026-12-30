"""ZAERO control-system and gust cards of the aero deck as FLAAP keys (keys ``aero_deck_ase``, ``aero_deck_gloads``).

:func:`read_deck_ase` turns one ``ASE`` card (route ``ase``) and :func:`read_deck_gloads` one ``GLOADS`` card (route
``gust``, mode ``continuous``) into the keys a config would give, like :mod:`flaap.io.deck_flutter` does for a FLUTTER
card.  No new physics: the control system becomes ``actuatorN`` / ``sensorN`` / ``elementN`` / ``scheduleN``, the
turbulence ``gust_psd`` / ``turbulence_length`` / ``turbulence_intensity``.  A key of the config replaces the deck's
(any row of the control law replaces the whole control system of the deck).

The ZAERO manuals are not in this repository and were not used.  Sources of the card layouts (field order) and of
the meaning of the fields that are translated; anything they do not state is an error or a note, never a guess:

[P]  pyNastran (https://github.com/SteveDoyle2/pyNastran, BSD licence), ``pyNastran/bdf/cards/aero/zaero_cards/``:
     ``ase.py`` - ASE (SETID CONID FLTID STATES RAAID MARID), ASECONT (SID SURFID SENSID TFID GAINID CONCTID EINPID
     EOUTID), ASESNSR (ID TYPE SGID SC FACTOR SOF; TYPE 0 / 1 / 2 = displacement / velocity / acceleration of grid
     component SC, its ``name`` table), SURFSET, SENSET, TFSET, GAINSET, CNCTSET (lists), CONCT (ID OTFID CO ITFID CI:
     output CO of OTFID to input CI of ITFID), ASEGAIN (ID OTFID CO ITFID CI GAIN TYPE), CJUNCT (ID NU NY D11 D21 ..
     D(NY,1) D12 .. D(NY,NU)), SISOTF (ID NDEN NNUM A0 .. A(NDEN-1) B0 .. B(NNUM)), MIMOSS; ``manuever.py`` - ACTU
     (ID A0 A1 A2), MLOADS (its docstring: RAAID = 0 frequency domain, > 0 state space); ``gust.py`` - GLOADS (SID
     CONID FLTID RAAID STATES IDGUST TIME MLDPRNT), DGUST (SID TYPE LG WGV X0 FMAX DF NAP), CGUST (SID TYPE LG VINV X0
     FMAX DF GURMS); ``bdf_tables.py`` - the ZAERO TABLED1 (TID XAXIS YAXIS EXTRAP EXTRAP YSCALE, then x, y pairs);
     ``../zaero.py`` - AESURFZ (LABEL TYPE CID SETK SETG ACTID: ``actuator_tf``).
[E]  ZAERO example input files with ZAERO's printed output, published in the same repository
     (``pyNastran/bdf/cards/aero/examples``):
     ``ase/case2/gafa.inp`` / ``gafa.out``: the output prints the actuator of ``ACTU 10 6751689. 66157.39 259.97`` as
     ``6.75169E+06/(S**3+ 2.59970E+02*S**2+ 6.61574E+04*S+ 6.75169E+06)``, so ACTU = A0 / (s^3 + A2 s^2 + A1 s + A0);
     it prints the gain of ``ASEGAIN 301 .. 425 DEN`` at each density as the TABLED1 425 interpolated linearly over the
     density of the flight point (units of the flight-condition card); its comments name ``SISOTF 209 2 2 1024. 64.
     1024. 0.32 1.0`` a notch filter, ``SISOTF 210 1 0 4.8 4.8`` a low-pass filter and ``SISOTF 211 1 1 260. 260.
     3.421053`` a phase-lead compensator.  Read as den = s^NDEN + A(NDEN-1) s^(NDEN-1) + .. + A0 and num = B(NNUM)
     s^NNUM + .. + B0 these are (s^2 + 0.32 s + 1024) / (s^2 + 64 s + 1024), 4.8 / (s + 4.8) and (3.42 s + 260) /
     (s + 260): a notch at 32 rad/s, a low pass and a lead with unit gain at s = 0.  Read with descending powers
     neither is what the comment says, so this is the order used.  The output counts 6 control states for these five
     elements (2 + 1 + 1 + 1 + 1 = NDEN summed);
     ``mloads/case2/m144clos.inp``: the command table into the actuator path holds 0.05236 (3 deg in radians): the
     control-system signals that drive an actuator are radians;
     ``gloads/case3/gbj_cgust.inp``: "DRYDEN GUST SPECTRUM FOR CONTINUOUS GUST ANALYSIS" above ``CGUST .. DRY``;
     ``gloads/case4/cgust_sof.inp``: "L/V=0.718 and V=8360. W/V=0.001435 ... SO L=6002. 1/V=1.194E-4 AND GRUM=12."
     above ``CGUST 1000 VK2 6002.4 1.196E-4 0. 20. 0.001 12.0``: LG is the scale length and GURMS the RMS gust
     velocity in the length unit of the flight condition (inches), VINV = 1 / V.

Units: the ASE analysis runs in the units of the flight-condition card (gafa.out: "LENGTH UNIT IS CONVERTED FROM NONE
OF THE FEM MODEL TO IN OF THE ASE ANALYSIS"), so a translational sensor reads deck length units (``gain`` = FACTOR /
metres per unit), a rotational one radians, and a density schedule is in mass / length^3 of that card.  Directions
of the sensor components are those of the basic frame of the structure, turned into the aero frame by the AEROZ
ACSID / FLIP map (:func:`flaap.io.nastran_aero.acsid_transform`).

Not translated (named in the message): ASESNS1 (the meaning of its LABEL / IKEY is not stated), MIMOSS (a state space
from DMI: use ``elementN ss``), several connections into one input (whether they add is not stated), ASEGAIN TYPE VEL
/ Q / H (only DEN is shown by a run), EXTINP / EXTOUT, PZTMODE / JETFRC / AESLINK in SURFSET, MLDSTAT, RBRED, CMARGIN
and MINSTAT (notes: FLAAP's own keys), DGUST (the unit of LG for OMCOS / SINE is not stated, TABLE and STEP gusts have
no FLAAP counterpart), CGUST types other than DRY (VK2: the sources do not say which von Karman form), GLOADS with a
control system.  MLOADS is not translated (the fields of its airframe states, MLDSTAT / MLDTRIM, are not described by
the sources), nor are ELOADS, EJTLOAD and NLFLTR (no public reader or card description).
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field

import numpy as np

from ..errors import InputError
from . import deck_flutter as DF

KEY_ASE, KEY_GLOADS = "aero_deck_ase", "aero_deck_gloads"
_NAMES = frozenset(("ASE", "ASECONT", "SURFSET", "SENSET", "TFSET", "GAINSET", "CNCTSET", "ASESNSR", "ASESNS1",
                    "SISOTF", "CJUNCT", "MIMOSS", "CONCT", "ASEGAIN", "ACTU", "AESURFZ", "AESLINK", "TABLED1",
                    "MINSTAT", "AEROLAG", "CMARGIN", "MLDSTAT", "RBRED", "GLOADS", "CGUST", "DGUST", "EXTINP",
                    "EXTOUT", "MLDTIME", "MLDPRNT"))
#: cards read by these keys (the aero model reader lists them as skipped otherwise)
CARDS = frozenset("ASE ASECONT SURFSET SENSET TFSET GAINSET CNCTSET ASESNSR SISOTF CJUNCT CONCT ASEGAIN ACTU TABLED1 "
                  "GLOADS CGUST".split())
#: keys that make up the control law: one of them in the config replaces the deck's whole control system
LAW = re.compile(r"^(actuator|sensor|element|schedule|effector)\d+$")
GROUPS = DF.GROUPS + (("velocity",), ("gust_psd",), ("turbulence_length",), ("turbulence_intensity",),
                      ("turbulence_method",))


@dataclass
class DeckCase:
    card: str
    sid: int
    keys: dict                                                     # FLAAP keys -> values as the parser gives them
    taken: list = field(default_factory=list)
    notes: list = field(default_factory=list)


class _Cards(DF._Cards):
    def __init__(self, path, key):
        from .nastran_fe import _deck_lines, _tokenize
        self.key = key
        self.control, bulk = _deck_lines(str(path), [])[:2]
        self.by = {}
        for name, d, _ in _tokenize(bulk):
            if name in _NAMES or name in DF._NAMES:
                self.by.setdefault(name, []).append(DF._pad(d, 16))
        self.zaero = "AEROZ" in self.by

    def label(self, name, lab):
        return [d for d in self.by.get(name, []) if d[0].strip().upper() == lab.upper()]


def card_ids(path) -> dict:
    """Ids of the ASE, GLOADS and CGUST cards of a deck and whether it is a ZAERO deck (Studio asks for
    aero_deck_ase / aero_deck_gloads when there are such cards): ``{"zaero", "ASE", "GLOADS", "CGUST"}``."""
    c = _Cards(path, KEY_ASE)
    out = {"zaero": bool(c.zaero)}
    for name in ("ASE", "GLOADS", "CGUST"):
        try:
            out[name] = c.ids(name)
        except InputError:                          # a card id that is no number: the reader says so when used
            out[name] = []
    return out


def _fail(key, msg, hint=None):
    raise InputError(msg, field_name=key, hint=hint)


def _n(c, x, what):
    try:
        return DF._num(x, what)
    except InputError as e:
        _fail(c.key, str(e))


def _i(c, x, what, default=0):
    return int(round(_n(c, x, what))) if str(x).strip() else default


def _g(x):
    return f"{float(x):.10g}"


def _pick(c, name, want):
    ids = c.ids(name)
    if not ids:
        _fail(c.key, f"the deck has no {name} card.", hint=f"remove the {c.key} line")
    words = ", ".join(map(str, ids))
    if str(want).strip().lower() == "auto":
        used = [i for i in c.case(name) if i in ids]
        if len(used) == 1 or len(ids) == 1:
            return used[0] if len(used) == 1 else ids[0]
        _fail(c.key, f"the deck has several {name} cards ({words}); say which one.", hint=f"{c.key} {ids[0]}")
    try:
        sid = int(float(str(want)))
    except ValueError:
        art = "an" if name[0] in "AEIOU" else "a"                 # an ASE card, a GLOADS card
        _fail(c.key, f"{c.key} is the number of {art} {name} card, or auto (here {want!r}).", hint=f"{c.key} {ids[0]}")
    if sid not in ids:
        _fail(c.key, f"the deck has no {name} card {sid}; it has {words}.", hint=f"{c.key} {ids[0]}")
    return sid


def _fix_units(c, fltid, who):
    """``(mass, length)`` scale of the flight-condition card of FLUTTER ``fltid`` (the units of the ASE analysis)."""
    f = c.one("FLUTTER", fltid, who)
    fix = _i(c, f[2], f"FLUTTER {fltid}")
    for n in ("FIXMDEN", "FIXMACH", "FIXMATM", "FIXHATM"):
        for d in c.all(n, fix):
            return DF._units(d[3], d[4], f"{n} {fix}")
    _fail(c.key, f"FLUTTER {fltid} names the flight points {fix}, but the deck has no FIXMDEN, FIXMACH, FIXMATM or "
          "FIXHATM card with this number.")


def _damping_zeta(r):
    """FLAAP's ase / gust routes take viscous modal damping: a constant TABDMP1 g becomes zeta = g / 2."""
    tab, typ = r.keys.pop("damping_table", None), r.keys.pop("damping_type", None)
    if tab is None:
        return
    y = tab[1::2]
    if max(y) - min(y) > 1e-12 * max(1.0, abs(max(y))):
        r.notes.append("the modal damping of the deck changes with frequency; this route takes one damping ratio "
                       "(key damping), so the deck's table is not used")
        return
    z = y[0] / 2.0 if typ == "g" else y[0]
    r.keys["damping"] = z
    r.taken.append(f"modal damping zeta {z:g}" + (f" (structural g {y[0]:g} / 2)" if typ == "g" else ""))


# ------------------------------------------------------------------------------------------------ ASE
def read_deck_ase(path, sid="auto") -> DeckCase:
    """FLAAP keys of ASE card ``sid`` of a ZAERO deck (flight points of its FLUTTER card, the ASECONT control
    system).  Raises :class:`~flaap.errors.InputError`."""
    c = _Cards(path, KEY_ASE)
    if not c.zaero:
        _fail(KEY_ASE, "the aero_deck is not a ZAERO deck (no AEROZ card); ASE cards are ZAERO input.")
    sid = _pick(c, "ASE", sid)
    a = c.one("ASE", sid, "the run")
    me = f"ASE {sid}"
    conid, fltid = _i(c, a[1], me), _i(c, a[2], me)                 # ASE SETID CONID FLTID STATES RAAID MARID
    states, raaid, marid = _i(c, a[3], me), _i(c, a[4], me), _i(c, a[5], me)
    if not fltid:
        _fail(KEY_ASE, f"{me} names no FLUTTER card (FLTID).")
    fl = DF.read_deck_flutter(str(path), fltid)
    r = DeckCase("ASE", sid, {})
    bad = [k for k in ("sweep", "sweep_pairs", "altitudes", "mach_list") if k in fl.keys]
    if bad:
        _fail(KEY_ASE, f"the flight points of FLUTTER {fltid} ({fl.taken[0]}) are not speeds at one density, and the "
              "ase route sweeps the speed at one density.",
              hint="density 1.0e-3   # and velocities v1, v2, n: one ase run per density (study_key density)")
    r.keys.update(fl.keys)
    r.taken += [f"FLUTTER {fltid}: " + "; ".join(fl.taken)]
    r.notes += fl.notes
    _damping_zeta(r)
    ms, ls = _fix_units(c, fltid, me)
    if states:
        r.notes.append(f"{me} STATES (MLDSTAT {states}) is not read: the rigid-body states are those of the model")
    if raaid:
        r.notes.append(f"{me} RAAID {raaid}: ZAERO's state-space approach (MINSTAT); FLAAP's rational approximation is "
                       "set by rfa and nlag")
    else:
        r.notes.append(f"{me} RAAID 0: ZAERO's frequency-domain approach; in FLAAP that is mode flutter_freq, or "
                       "margins_method direct")
    if marid:
        r.notes.append(f"{me} MARID (CMARGIN {marid}) is not read: required margins are required_gm_db / "
                       "required_pm_deg")
    if conid:
        _control(c, conid, ms, ls, path, r)
    else:
        r.notes.append(f"{me} has no control system (CONID 0): the open loop")
    from ..launcher.parser import parse_text
    text = "\n".join(f"{k} {v}" for k, v in r.keys.items() if isinstance(v, str) and LAW.match(k))
    if text:
        r.keys.update(parse_text(text + "\n").values)
    return r


def _ids(c, name, sid, who, seen=()):
    """Members of a list card (TFSET, SENSET, GAINSET, CNCTSET (may hold CNCTSETs), SURFSET)."""
    cards = c.all(name, sid)
    if not cards:
        _fail(KEY_ASE, f"{who} names {name} {sid}, which is not in the deck.")
    out = []
    for d in cards:
        for x in d[1:]:
            if not str(x).strip():
                continue
            if name == "SURFSET":
                out.append(str(x).strip())
                continue
            i = _i(c, x, f"{name} {sid}")
            if name == "CNCTSET" and c.all("CNCTSET", i) and i not in seen and i != sid:
                out += _ids(c, "CNCTSET", i, who, (*seen, sid))
            else:
                out.append(i)
    return out


def _control(c, conid, ms, ls, path, r):
    k = KEY_ASE
    a = c.one("ASECONT", conid, f"ASE {r.sid}")
    me = f"ASECONT {conid}"
    surf, sens, tfid, gain, cnct = (_i(c, a[j], me) for j in range(1, 6))   # SID SURFID SENSID TFID GAINID CONCTID
    if _i(c, a[6], me) or _i(c, a[7], me):
        r.notes.append(f"{me}: the external inputs / outputs (EINPID / EOUTID) are not read; response_signal and the "
                       "sensors give FLAAP's inputs and outputs")
    if not surf or not sens:
        _fail(k, f"{me} needs SURFID and SENSID.")
    sig, rows, acts = {}, {"actuator": [], "sensor": [], "element": [], "schedule": []}, {}
    # actuators: SURFSET -> AESURFZ labels -> ACTU
    for lab in _ids(c, "SURFSET", surf, me):
        z = c.label("AESURFZ", lab)
        if not z:
            other = "AESLINK" if c.label("AESLINK", lab) else "PZTMODE / JETFRC"
            _fail(k, f"SURFSET {surf}: {lab} is not an AESURFZ control ({other} inputs are not translated).",
                  hint="Give a force input as a force effector row and a control surface as a control and actuator row of the "
                       "case (config line: effector1 name=jet node=21 dof=fz)")
        act = _i(c, z[0][5], f"AESURFZ {lab} ACTID")
        if not act:
            _fail(k, f"AESURFZ {lab} has no actuator (ACTID): what drives it without one is not stated.")
        cf = [_n(c, x or 0.0, f"ACTU {act}") for x in c.one("ACTU", act, f"AESURFZ {lab}")[1:4]]
        if cf[0] <= 0:
            _fail(k, f"ACTU {act}: A0 must be positive (transfer function A0 / (s^3 + A2 s^2 + A1 s + A0)).")
        name = lab.lower()
        if not re.match(r"^[a-z_][\w]*$", name):
            _fail(k, f"AESURFZ label {lab}: FLAAP signal names take letters, digits and _ only.")
        rows["actuator"].append(f"{name}, tf, num={_g(cf[0])}, den=1, {_g(cf[2])}, {_g(cf[1])}, {_g(cf[0])}")
        acts[act] = name
        r.taken.append(f"actuator {name}: ACTU {act} = {cf[0]:g} / (s^3 + {cf[2]:g} s^2 + {cf[1]:g} s + {cf[0]:g})")
    # sensors: SENSET -> ASESNSR
    T = None
    try:
        from .nastran_aero import acsid_transform
        T = acsid_transform(path, 1.0)
    except Exception:                                              # noqa: BLE001 - frames are checked by the aero reader
        T = None
    Q = np.eye(3) if T is None else T.matrix
    det = 1.0 if T is None else T.det
    for sid in _ids(c, "SENSET", sens, me):
        d = c.all("ASESNSR", sid)
        if not d:
            why = "ASESNS1 (its LABEL / IKEY are not described by the public sources)" if c.all("ASESNS1", sid) \
                else "not in the deck"
            _fail(k, f"SENSET {sens}: sensor {sid} is {why}.", hint="Give the sensor as a row of the case (config line: sensor1 tip, acc, node=142, dir=0, 0, 1)")
        d = d[0]
        typ, grid, comp = _i(c, d[1], f"ASESNSR {sid} TYPE", -1), _i(c, d[2], f"ASESNSR {sid}"), \
            _i(c, d[3], f"ASESNSR {sid}")
        fac = _n(c, d[4], f"ASESNSR {sid}") if d[4] else 1.0
        if typ not in (0, 1, 2) or comp not in range(1, 7) or not grid:
            _fail(k, f"ASESNSR {sid}: TYPE 0 / 1 / 2, a grid SGID and a component SC 1 to 6 are needed.")
        if d[5].upper().startswith("Y"):
            r.notes.append(f"ASESNSR {sid}: SOF YES is not read (the sensor is the grid motion)")
        rot = comp > 3
        e = np.zeros(3)
        e[(comp - 1) % 3] = 1.0
        v = (det if rot else 1.0) * (Q @ e)
        v[np.abs(v) < 1e-12] = 0.0
        kind = ("rot", "rot_rate", "rot_acc")[typ] if rot else ("disp", "rate", "acc")[typ]
        gain_ = fac if rot else fac / ls
        nm = f"s{sid}"
        rows["sensor"].append(f"{nm}, {kind}, node={grid}, {'axis' if rot else 'dir'}={', '.join(_g(x) for x in v)}, "
                              f"gain={_g(gain_)}")
        sig[(sid, 1)] = nm
        r.taken.append(f"sensor {nm}: ASESNSR {sid} = {(('rotation', 'angular velocity', 'angular acceleration') if rot else ('displacement', 'velocity', 'acceleration'))[typ]} of grid "
                       f"{grid} component {comp}" + ("" if rot else f" in deck length units (gain {gain_:.6g})"))
    # blocks: TFSET -> SISOTF / CJUNCT
    blocks = {}
    for b in (_ids(c, "TFSET", tfid, me) if tfid else []):
        if c.all("SISOTF", b):
            d = c.all("SISOTF", b)[0]
            nd, nn = _i(c, d[1], f"SISOTF {b}"), _i(c, d[2], f"SISOTF {b}")
            x = DF._values(d[3:], f"SISOTF {b}")
            if nd < 1 or not 0 <= nn <= nd or len(x) < nd + nn + 1:
                _fail(k, f"SISOTF {b}: NDEN >= 1, 0 <= NNUM <= NDEN and NDEN + NNUM + 1 coefficients are needed.")
            den, num = [1.0] + x[:nd][::-1], x[nd:nd + nn + 1][::-1]
            blocks[b] = ("tf", 1, 1, num, den)
            sig[(b, 1)] = f"tf{b}"
        elif c.all("CJUNCT", b):
            d = c.all("CJUNCT", b)[0]
            nu, ny = _i(c, d[1], f"CJUNCT {b}"), _i(c, d[2], f"CJUNCT {b}")
            x = DF._values(d[3:], f"CJUNCT {b}")
            if nu < 1 or ny < 1 or len(x) < nu * ny:
                _fail(k, f"CJUNCT {b}: NU x NY = {nu} x {ny} values D11, D21, .. are needed.")
            D = np.asarray(x[:nu * ny], float).reshape(nu, ny).T          # D11 D21 .. D(NY,1) D12 ..
            blocks[b] = ("gain", nu, ny, D, None)
            for j in range(ny):
                sig[(b, j + 1)] = f"cj{b}_{j + 1}" if ny > 1 else f"cj{b}"
        elif c.all("MIMOSS", b):
            _fail(k, f"TFSET {tfid}: MIMOSS {b} (a state space from DMI matrices) is not translated.",
                  hint="Give the controller as a state-space element of the case, with the A, B, C, D of the MIMOSS in a .npz "
                  "file (config line: element1 ctrl, ss, file=ctrl.npz, in=s30, out=flap_cmd)")
        else:
            _fail(k, f"TFSET {tfid}: {b} is not a SISOTF, CJUNCT or MIMOSS card.")
    # connections: CNCTSET -> CONCT (gain 1), GAINSET -> ASEGAIN (gain, density table)
    conns = []
    for i in (_ids(c, "CNCTSET", cnct, me) if cnct else []):
        d = c.one("CONCT", i, f"CNCTSET {cnct}")
        conns.append((f"CONCT {i}", _i(c, d[1], "CONCT"), _i(c, d[2], "CONCT"), _i(c, d[3], "CONCT"),
                      _i(c, d[4], "CONCT"), None))
    for i in (_ids(c, "GAINSET", gain, me) if gain else []):
        d = c.one("ASEGAIN", i, f"GAINSET {gain}")
        conns.append((f"ASEGAIN {i}", _i(c, d[1], "ASEGAIN"), _i(c, d[2], "ASEGAIN"), _i(c, d[3], "ASEGAIN"),
                      _i(c, d[4], "ASEGAIN"), (i, d[5], d[6].upper() or "Q")))
    into = {}
    for who, o, co, i, ci, gn in conns:
        src = sig.get((o, co))
        if src is None:
            _fail(k, f"{who}: output {co} of {o} is not a sensor of SENSET {sens} or an element of TFSET {tfid}.")
        if gn is not None:
            src = _gain_row(c, rows, src, gn, ms, ls, r)
        dst = ("act", i) if i in acts and (ci == 1) else ("blk", i, ci) if i in blocks else None
        if dst is None:
            _fail(k, f"{who}: input {ci} of {i} is not an actuator of SURFSET {surf} (ACTU, input 1) or an element of "
                  f"TFSET {tfid}.")
        if dst in into:
            _fail(k, f"{who} and {into[dst][0]} both feed input {ci} of {i}; whether ZAERO adds them is not stated.",
                  hint="combine the two signals with a CJUNCT")
        into[dst] = (who, src)
    for b, (typ, nu, ny, A, den) in blocks.items():
        ins = []
        for j in range(1, nu + 1):
            if ("blk", b, j) not in into:
                _fail(k, f"input {j} of {'SISOTF' if typ == 'tf' else 'CJUNCT'} {b} is not connected (CONCT / ASEGAIN).")
            ins.append(into[("blk", b, j)][1])
        outs = [sig[(b, j + 1)] for j in range(ny)]
        if typ == "tf":
            rows["element"].append(f"tf{b}, tf, num={', '.join(map(_g, A))}, den={', '.join(map(_g, den))}, "
                                   f"in={ins[0]}, out={outs[0]}")
            r.taken.append(f"element tf{b}: SISOTF {b}")
        else:
            rows["element"].append(f"cj{b}, gain, k={', '.join(_g(x) for x in np.ravel(A))}, in={', '.join(ins)}, "
                                   f"out={', '.join(outs)}")
            r.taken.append(f"element cj{b}: CJUNCT {b} ({nu} in, {ny} out)")
    for act, name in acts.items():
        if ("act", act) not in into:
            _fail(k, f"the actuator of {name} (ACTU {act}) is driven by no CONCT / ASEGAIN.")
        rows["element"].append(f"to_{name}, gain, k=1, in={into[('act', act)][1]}, out={name}_cmd")
    for kind, lst in rows.items():
        for n, row in enumerate(lst, 1):
            r.keys[f"{kind}{n}"] = row
    r.taken.append(f"{me}: {len(acts)} actuator(s), {len(rows['sensor'])} sensor(s), {len(blocks)} element(s), "
                   f"{len(conns)} connection(s); the command into an actuator is in radians")


def _gain_row(c, rows, src, gn, ms, ls, r):
    """Element (and density schedule) of an ASEGAIN; returns its output signal."""
    i, g, typ = gn
    nm = f"g{i}"
    raw = str(g).strip()
    if re.fullmatch(r"[+-]?\d+", raw):                             # integer: a TABLED1 over TYPE
        tid = int(raw)
        if typ != "DEN":
            _fail(KEY_ASE, f"ASEGAIN {i}: a gain table over {typ} is not translated (only DEN, a table over air "
                  "density, is shown by a ZAERO run in the public examples).", hint=f"schedule1 {nm}, v, ...")
        d = c.one("TABLED1", tid, f"ASEGAIN {i}")
        if (d[1] or "LINEAR").upper() != "LINEAR" or (d[2] or "LINEAR").upper() != "LINEAR":
            _fail(KEY_ASE, f"TABLED1 {tid}: only LINEAR axes are translated.")
        ys = _n(c, d[5], f"TABLED1 {tid}") if d[5] else 1.0
        xy = []
        for x in d[8:]:
            if str(x).strip().upper() == "ENDT":
                break
            if str(x).strip():
                xy.append(_n(c, x, f"TABLED1 {tid}"))
        if len(xy) < 4 or len(xy) % 2:
            _fail(KEY_ASE, f"TABLED1 {tid} needs pairs of density and gain.")
        pts = ", ".join(f"{_g(x * ms / ls ** 3)}, {_g(y * ys)}" for x, y in zip(xy[0::2], xy[1::2]))
        rows["schedule"].append(f"{nm}, rho, {pts}")
        rows["element"].append(f"{nm}, gain, k=1, in={src}, out={nm}")
        r.taken.append(f"element {nm}: ASEGAIN {i}, gain from TABLED1 {tid} over air density")
        r.notes.append(f"TABLED1 {tid} (ASEGAIN {i}): outside its densities FLAAP holds the end values; the table's "
                       "EXTRAP fields are not read")
        return nm
    rows["element"].append(f"{nm}, gain, k={_g(_n(c, raw, f'ASEGAIN {i} GAIN'))}, in={src}, out={nm}")
    r.taken.append(f"element {nm}: ASEGAIN {i}, gain {raw}")
    return nm


# ------------------------------------------------------------------------------------------------ GLOADS
def read_deck_gloads(path, sid="auto", mode="continuous") -> DeckCase:
    """FLAAP keys of GLOADS card ``sid``: the one flight point of its FLUTTER card and its CGUST (Dryden)."""
    c = _Cards(path, KEY_GLOADS)
    k = KEY_GLOADS
    if not c.zaero:
        _fail(k, "the aero_deck is not a ZAERO deck (no AEROZ card); GLOADS cards are ZAERO input.")
    sid = _pick(c, "GLOADS", sid)
    g = c.one("GLOADS", sid, "the run")
    me = f"GLOADS {sid}"
    conid, fltid, raaid = _i(c, g[1], me), _i(c, g[2], me), _i(c, g[3], me)   # SID CONID FLTID RAAID STATES IDGUST TIME
    states, gust, time = _i(c, g[4], me), _i(c, g[5], me), _i(c, g[6], me)
    if conid:
        _fail(k, f"{me} has a control system (ASECONT {conid}): FLAAP's closed-loop turbulence is model ase, mode "
              "turbulence (von Karman spectrum), with aero_deck_ase.", hint="model ase")
    if not fltid:
        _fail(k, f"{me} names no FLUTTER card (FLTID).")
    r = DeckCase("GLOADS", sid, {})
    _point(c, fltid, r)
    ms, ls = _fix_units(c, fltid, me)
    if states:
        r.notes.append(f"{me} STATES (MLDSTAT {states}) is not read")
    r.keys["turbulence_method"] = "rfa" if raaid else "direct"
    r.taken.append(f"turbulence_method {r.keys['turbulence_method']} (RAAID {raaid}: "
                   + ("state space / hybrid)" if raaid else "frequency domain)"))
    if c.all("DGUST", gust) and not c.all("CGUST", gust):
        d = c.all("DGUST", gust)[0]
        _fail(k, f"{me} names DGUST {gust} (TYPE {d[1] or 'blank'}), a discrete gust.  The public sources do not "
              "state the unit of its gust length LG, and FLAAP's discrete gust is the 1-cos family over gradient "
              "lengths.", hint="mode discrete   # with gust_gradients and gust_velocity instead of the DGUST card")
    d = c.one("CGUST", gust, me)
    typ = d[1].upper()
    if typ != "DRY":
        _fail(k, f"CGUST {gust}: TYPE {typ or 'blank'} is not translated (only DRY, the Dryden spectrum, is stated by "
              "the public sources).", hint="Leave the GLOADS card id empty and give the turbulence spectrum, its scale "
              "length and its intensity by hand (config line: gust_psd vonkarman)")
    if mode != "continuous":
        _fail(k, f"CGUST {gust} is continuous turbulence: mode continuous.", hint="mode continuous")
    if not d[2] or not d[7]:
        _fail(k, f"CGUST {gust}: the scale length LG and the RMS gust velocity GURMS are needed.")
    L, w = _n(c, d[2], f"CGUST {gust} LG") * ls, _n(c, d[7], f"CGUST {gust} GURMS") * ls
    r.keys.update(gust_psd="dryden", turbulence_length=L, turbulence_intensity=w)
    r.taken.append(f"Dryden turbulence, scale length {L:.5g} m, RMS gust velocity {w:.5g} m/s (CGUST {gust})")
    if d[3]:
        vinv = _n(c, d[3], f"CGUST {gust} VINV")
        v = r.keys.get("velocity")
        if v and vinv > 0 and abs(1.0 / (vinv * ls) - v) > 0.01 * v:
            r.notes.append(f"CGUST {gust} VINV {vinv:g} is 1 / {1.0 / vinv:.6g} deck units per second, but the speed "
                           f"of FLUTTER {fltid} is {v / ls:.6g}; FLAAP uses the flight speed")
    for j, nm in ((4, "X0"), (5, "FMAX"), (6, "DF")):
        if d[j] and _n(c, d[j], f"CGUST {gust}") != 0.0:
            r.notes.append(f"CGUST {gust} {nm} {d[j]} is not read (FLAAP chooses its frequency lines: "
                           "turbulence_frequencies)")
    if time:
        r.notes.append(f"{me} TIME (MLDTIME {time}) is not read in a continuous gust analysis")
    return r


def _point(c, fltid, r):
    """One flight point (velocity, density or altitude, Mach) of FLUTTER ``fltid``, its modes and damping."""
    k = KEY_GLOADS
    f = c.one("FLUTTER", fltid, f"GLOADS {r.sid}")
    me = f"FLUTTER {fltid}"
    keys = r.keys
    half = not any(d[1].upper().startswith("N") for d in c.by.get("AEROZ", []))
    sym = f[1].upper()[:4]
    if half and sym[:3] in ("SYM", "ANT"):
        keys["symmetry"] = "antisymmetric" if sym.startswith("ANT") else "symmetric"
    if _i(c, f[3], me) > 0:
        keys["nmodes"] = _i(c, f[3], me)
    tmp = DF.DeckFlutter(fltid, keys, r.taken, r.notes)
    if _i(c, f[4], me):
        DF._damping(keys, tmp, c, _i(c, f[4], me), True)
        _damping_zeta(r)
    if _i(c, f[5], me):
        keys["modes_omit"] = DF._set(c, _i(c, f[5], me), me)
    fix = _i(c, f[2], me)
    found = [(n, d) for n in ("FIXMDEN", "FIXMACH", "FIXMATM", "FIXHATM") for d in c.all(n, fix)]
    if not found:
        _fail(k, f"{me} names the flight points {fix}, but the deck has no FIXMDEN, FIXMACH, FIXMATM or FIXHATM card "
              "with this number.")
    name, d = found[0]
    card = f"{name} {fix}"
    m, L = DF._units(d[3], d[4], card)
    x = DF._values(d[8:], card)

    def one(vals, what):
        v = [a for a in vals if a != 0.0]
        if len(v) != 1:
            _fail(k, f"{card} has {len(v)} {what}; a gust analysis is one flight point.",
                  hint="velocity 150   # and density / altitude, mach")
        return v[0]

    def aero(i):
        mk = c.one("MKAEROZ", i, card)
        DF._k_list(keys, tmp, DF._values(mk[8:], f"MKAEROZ {i}"), f"MKAEROZ {i}")
        return _n(c, mk[1] or 0.0, f"MKAEROZ {i}")
    if name == "FIXHATM":
        h = _n(c, d[1] or 0.0, card) * L
        mach = aero(int(round(one(x, "Mach number sets"))))
        at = DF._atmos(c, _i(c, d[2], card), card)
        a, rho = at(h)
        keys.update(mach=mach, velocity=mach * a, density=rho)
    else:
        mach = aero(_i(c, d[1], card))
        keys["mach"] = mach
        if name == "FIXMDEN":
            keys.update(density=_n(c, d[2], card) * m / L ** 3, velocity=abs(one(x, "speeds")) * L)
        elif name == "FIXMACH":
            if len(x) != 2:
                _fail(k, f"{card} has {len(x) // 2} pairs of speed and density; a gust analysis is one flight point.")
            keys.update(velocity=abs(x[0]) * L, density=x[1] * m / L ** 3)
        else:
            h = one(x, "altitudes") * L
            a, rho = DF._atmos(c, _i(c, d[2], card), card)(h)
            keys.update(velocity=mach * a, density=rho)
    r.taken.insert(0, f"Mach {keys['mach']:g}, {keys['velocity']:.6g} m/s, density {keys['density']:.6g} kg/m^3 ({card})")


# ------------------------------------------------------------------------------------------------ merge
def merge(r: DeckCase, given) -> tuple[dict, list]:
    """``(keys to set, keys of the config that replace deck values)``; ``given``: the keys of the config.  A row of
    the control law in the config (or feedback_gains) replaces the deck's whole control system."""
    out, over = dict(r.keys), []
    for g in GROUPS:
        mine = [k for k in g if k in given]
        if mine and any(k in out for k in g):
            over += mine
            for k in g:
                out.pop(k, None)
    law = sorted(k for k in given if LAW.match(k) or k == "feedback_gains")
    if law and any(LAW.match(k) for k in out):
        over += law
        for k in [k for k in out if LAW.match(k)]:
            out.pop(k)
    return out, over
