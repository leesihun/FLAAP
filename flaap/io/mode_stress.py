"""Element stresses of imported modes (key ``mode_stress_file``).

A modal import has no elements, so FLAAP cannot recover stresses itself.  The run that gave the modes can: the stress of
every element in mode ``i`` at the amplitude of the imported shape, ``s_i``.  The stress of any response is then the
superposition ``s(t) = sum_i s_i eta_i(t)`` over the modal coordinates (mode displacement method).  Local stresses under
a load that no mode shows are missing, so the sum needs more modes than the loads or the flutter speed do.

Files (told apart by the content):

* Nastran ``.f06`` of SOL 103 with ``STRESS = ALL`` (and ``FORCE = ALL`` when wanted): CBAR, CBEAM, CROD / CONROD / CTUBE,
  CSHEAR, CQUAD4 / CQUAD8 / CQUADR, CTRIA3 / CTRIA6 / CTRIAR, CHEXA, CPENTA, CTETRA and the plies of layered shells.  Shell
  and solid stresses are those of the element centre.  The eigenvalue printed above a table names its mode.
* a text table, one result per line: ``name [stress | force | moment | flow | none] v1 v2 ...`` with one value per mode in
  the order of the file's modes; a first line ``modes 1 2 5`` names others.  ``name`` is ``element<ID>.<result>`` with the
  results of ``element_stress.txt`` (``element110.sa1``, ``element12.sx_top``) or a free name.
* Nastran ``DMI`` cards: rows = modes, one column per result, the first row of each column on the card, terms not given
  are zero.  The names are the matrix names (``name_2`` for the second column); the values are taken as stresses.

Units: those of the structure file (``units`` / ``length_scale`` / ``mass_scale``); results are SI.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from ..errors import InputError

__all__ = ["ModeStress", "read_mode_stress", "read_f06_stress", "read_text_stress", "read_dmi_stress"]

SHELL = tuple(f"{c}_{s}" for s in ("bottom", "top") for c in ("sx", "sy", "txy"))
SOLID = ("sx", "sy", "sz", "txy", "tyz", "tzx")
BAR = tuple(f"s{e}{i}" for e in "ab" for i in (1, 2, 3, 4))
TYPES = ("stress", "force", "moment", "flow", "none")
UNITS = {"stress": "Pa", "force": "N", "moment": "N m", "flow": "N/m", "none": ""}
_LABEL = re.compile(r"^element(\d+)\.([A-Za-z]\w*)$", re.I)
_TITLE = re.compile(r"^\s*(S T R E S S E S|F O R C E S|S T R A I N S)\s+I N\s+(.*)$")
_EIG = re.compile(r"EIGENVALUE\s*=\s*([-+0-9.EeDd]+)")
_SUB = re.compile(r"\bSUBCASE\s+(\d+)\s*$")
_CARDS = {"CQUAD4": (2, 4), "CQUAD8": (2, 4), "CQUADR": (2, 4), "CSHEAR": (2, 4), "CTRIA3": (2, 3), "CTRIA6": (2, 3),
          "CTRIAR": (2, 3), "CBAR": (2, 2), "CBEAM": (2, 2), "CROD": (2, 2), "CTUBE": (2, 2), "CONROD": (1, 2),
          "CHEXA": (2, 8), "CPENTA": (2, 6), "CTETRA": (2, 4)}


def _bad(msg, hint=None):
    return InputError(msg, field_name="mode_stress_file", hint=hint)


def result_type(key: str) -> str:
    """``stress | force | moment | flow`` of a result name of ``element_stress.txt``."""
    from ..trim_objective import element_unit
    return {u: t for t, u in UNITS.items()}[element_unit(key)]


@dataclass
class ModeStress:
    """``tables``: :class:`flaap.stress_history._Table` by kind, ``C`` (imported mode, element, result) in SI.
    ``Phi`` (6 Nn, modes) are the imported shapes, ``numbers`` their mode numbers in the file, ``have`` which of them
    have stresses."""
    tables: dict
    numbers: np.ndarray
    have: np.ndarray
    rigid: np.ndarray
    ids: np.ndarray
    nodes: np.ndarray
    Phi: np.ndarray
    source: str
    notes: list = field(default_factory=list)
    _T: tuple | None = None

    def coordinates(self, case) -> tuple[np.ndarray, float]:
        """``(T, residual)``: modal coordinates of the file's modes ``T @ eta`` of the case's coordinates ``eta``.  The case
        may have turned a pair of equal-frequency modes, changed signs or rebuilt the rigid-body modes."""
        from ..loads_net import _rot_matrix
        from ..maneuver import rigid_transform
        from ..structures.transform import transform_points
        if self._T is not None and self._T[0] is case.modal:
            return self._T[1:]
        T = case.extra.get("transform")
        ns = np.atleast_2d(case.M).shape[0]
        rot = _rot_matrix(T, len(self.ids))
        nodes = self.nodes if T is None or T.identity else transform_points(self.nodes, T)
        order = np.argsort(self.ids)
        cids = np.asarray(case.modal.node_ids if getattr(case.modal, "node_ids", None) is not None else self.ids, int)
        rows = order[np.clip(np.searchsorted(self.ids[order], cids), 0, len(order) - 1)]
        if np.any(self.ids[rows] != cids):
            raise _bad("The stresses of the modes do not belong to the structure of this case: its nodes differ.")
        P = self.Phi if rot is None else np.asarray(rot @ self.Phi)
        d = (6 * rows[:, None] + np.arange(6)[None, :]).ravel()
        B = np.hstack([P, rigid_transform(nodes, np.zeros(3)).reshape(-1, 6)])[d]
        w = np.maximum(np.linalg.norm(B, axis=0), 1e-300)
        Pc = np.asarray(case.modal.dof_vectors(), float)[:, :ns]
        c = np.linalg.lstsq(B / w, Pc, rcond=1e-10)[0]
        size = np.maximum(np.linalg.norm(Pc, axis=0), 1e-300)
        res = float((np.linalg.norm(B / w @ c - Pc, axis=0) / size).max())
        nf = self.Phi.shape[1]
        share = np.abs(c[:nf]) / size                                          # part of each case mode, by file mode
        for i in np.flatnonzero(~self.have):
            if not self.rigid[i] and share[i].max() > 1e-6:
                raise _bad(f"{self.source}: no stresses for mode {self.numbers[i]}, which this case uses.",
                           f"write the stresses of every mode, or lower nmodes")
        t = np.where(share > 1e-10, c[:nf] / w[:nf, None], 0.0)
        self._T = (case.modal, t, res)
        return t, res

    def aero_nodes(self, case) -> np.ndarray:
        from ..structures.transform import transform_points
        T = case.extra.get("transform")
        return self.nodes if T is None or T.identity else transform_points(self.nodes, T)

    def unit(self, label: str) -> str | None:
        """Unit of a result with a free name (None: not one)."""
        for k in ("points", "quantities"):
            tab = self.tables.get(k)
            if tab is not None:
                for n, f in zip(tab.ids, tab.fixed):
                    if str(n).lower() == str(label).strip().lower():
                        return UNITS[f["type"]]
        return None

    def names(self) -> list[str]:
        return [str(n) for k in ("points", "quantities") if k in self.tables for n in self.tables[k].ids]


# ------------------------------------------------------------------ Nastran .f06
def _num(s):
    from .nastran import _f
    try:
        return _f(s)
    except ValueError:
        return None


def _floats(tok):
    out = []
    for t in tok:
        x = _num(t) if re.search(r"\d", t) else None
        if x is None:
            break
        out.append(x)
    return out


def _kind(title: str, body: str):
    """``(kind, layout)`` of a table title with its letter spacing removed (None: a table that is not used)."""
    t = body.replace(" ", "").upper()
    if title.startswith("S T R A"):
        return None
    force = title.startswith("F O R")
    if "COMPOSITE" in t:
        return None if force else "layers"
    if re.search(r"\(C?(HEXA|PENTA|TETRA)\)", t):
        return None if force else "solid"
    if re.search(r"\(C?(QUAD\w*|TRIA\w*)\)", t):
        return "shell_force" if force else "shell"
    if "(CBAR)" in t:
        return "bar_force" if force else "bar"
    if "(CBEAM)" in t:
        return None if force else "beam"
    if re.search(r"\((CROD|CONROD|CTUBE)\)", t):
        return "rod_force" if force else "rod"
    if "SHEARPANEL" in t and not force:
        return "panel"
    return None


_SOLID_ROWS = ((re.compile(r"CENTER\s+X\s+(\S+)\s+XY\s+(\S+)"), "sx", "txy"),
               (re.compile(r"^.?\s+Y\s+(\S+)\s+YZ\s+(\S+)"), "sy", "tyz"),
               (re.compile(r"^.?\s+Z\s+(\S+)\s+ZX\s+(\S+)"), "sz", "tzx"))


def read_f06_stress(path, subcase: int | None = None):
    """``(values, mode numbers, notes)`` with ``values[kind][element id][result] = {mode number: value}`` in file units;
    kinds ``shells, solids, bars, rods, panels, layers``."""
    from .nastran import read_eigenvalues
    ev = read_eigenvalues(str(path), subcase)
    lam = np.asarray(ev.eigenvalue, float)
    num = [int(m) for m in ev.mode]
    want_sub = subcase if subcase is not None else ev.subcase
    val = {k: {} for k in ("shells", "solids", "bars", "rods", "panels", "layers")}
    skipped, notes = set(), []
    sub = None
    kind = eig = eid = None
    grid = False
    cand: list[int] = []
    done: dict = {}
    mode = None

    def start(e, table):
        """Mode of element ``e`` in this block: equal eigenvalues are told apart by the order of the blocks."""
        n = done.get((table, e, eig), 0)
        done[(table, e, eig)] = n + 1
        return cand[min(n, len(cand) - 1)] if cand else None

    def put(k, e, key, x):
        val[k].setdefault(e, {}).setdefault(key, {})[mode] = x

    with open(path, "r", encoding="latin-1") as fh:
        for ln in fh:
            if ln[:1] == "1" and not ln[1:2].isdigit():                        # new page
                kind = eid = None
                eig = None
                continue
            m = _SUB.search(ln.rstrip()) if "SUBCASE" in ln else None
            if m:
                sub = int(m.group(1))
                continue
            m = _EIG.search(ln)
            if m and "CYCLES" not in ln.split("=")[0]:
                eig = _num(m.group(1))
                d = np.abs(lam - eig)
                tol = 2e-6 * abs(eig)
                near = np.flatnonzero(d <= d.min() + 1e-300 + 1e-9 * abs(eig)) if d.size else []
                cand = [num[i] for i in near] if d.size and d.min() <= max(tol, 1e-3) else []
                kind = None
                continue
            m = _TITLE.match(ln)
            if m:
                kind = None if eig is None or (want_sub is not None and sub is not None and sub != want_sub) \
                    else _kind(m.group(1), m.group(2))
                if kind is None and eig is not None and not m.group(1).startswith("S T R A"):
                    skipped.add(re.sub(r"\s+", "", m.group(2)).split("OPTION")[0].lower())
                eid, grid = None, False
                continue
            if kind is None:
                continue
            if "GRID-ID" in ln and kind.startswith("shell"):
                grid = True
            lead, tok = ln[:1] == "0", ln[1:].split()
            if not tok:
                continue
            if kind == "solid":
                if lead and tok[0].isdigit() and "GRID" in ln:
                    eid = int(tok[0])
                    mode = start(eid, kind)
                    center = False
                elif eid is not None and mode is not None:
                    if "CENTER" in ln:
                        center = True
                    elif lead:
                        center = False
                    if center:
                        for rx, a, b in _SOLID_ROWS:
                            g = rx.search(ln)
                            if g:
                                put("solids", eid, a, _num(g.group(1)))
                                put("solids", eid, b, _num(g.group(2)))
                continue
            first_int = tok[0].isdigit()
            if kind == "shell":
                if first_int and len(tok) > 5 and (tok[1].upper().startswith("CEN") if grid else _num(tok[1]) is not None):
                    eid = int(tok[0])
                    mode = start(eid, kind)
                    x = _floats(tok[2 if grid else 1:])
                elif first_int:
                    eid = None                                                 # a corner of the element
                    continue
                else:
                    x = _floats(tok)
                if eid is None or mode is None or len(x) < 4:
                    continue
                e = val["shells"].setdefault(eid, {})
                fibre = e.setdefault("_z", {}).setdefault(mode, [])
                fibre.append(x[:4])
                if len(fibre) == 2:
                    eid = None
            elif kind == "bar":
                if lead and first_int:
                    eid = int(tok[0])
                    mode = start(eid, kind)
                    x = _floats(tok[1:])
                    if mode is not None and len(x) >= 5:
                        put("bars", eid, "axial_stress", x[4])
                        for i in range(4):
                            put("bars", eid, f"sa{i + 1}", x[i] + x[4])
                        axial = x[4]
                elif eid is not None and mode is not None:
                    x = _floats(tok)
                    if len(x) >= 6:
                        for i in range(4):
                            put("bars", eid, f"sb{i + 1}", x[i] + axial)
                    eid = None
            elif kind == "beam":
                if len(tok) == 1 and first_int:
                    eid = int(tok[0])
                    mode = start(eid, kind)
                elif eid is not None and mode is not None and first_int:
                    x = _floats(tok[1:])
                    end = "a" if x and x[0] == 0.0 else "b" if x and abs(x[0] - 1.0) < 1e-6 else None
                    if end and len(x) >= 5:
                        for i in range(4):
                            put("bars", eid, f"s{end}{i + 1}", x[1 + i])
            elif kind in ("rod", "panel", "rod_force"):
                at = [i for i, t in enumerate(tok) if t.isdigit()]
                for a, b in zip(at, at[1:] + [len(tok)]):
                    x = _floats(tok[a + 1:b])
                    if not x or len(x) != b - a - 1:
                        continue
                    e = int(tok[a])
                    mode = start(e, kind)
                    if mode is None:
                        continue
                    if kind == "rod":
                        put("rods", e, "axial_stress", x[0])
                    elif kind == "panel":
                        put("panels", e, "shear_stress", x[1] if len(x) > 1 else x[0])
                    else:
                        put("rods", e, "axial_force", x[0])
                        if len(x) > 1:
                            put("rods", e, "torque", x[1])
            elif kind in ("bar_force", "shell_force"):
                k = 2 if len(tok) > 1 and tok[1].upper().startswith("CEN") else 1
                x = _floats(tok[k:]) if first_int else []
                if len(x) == 8 and (k == 2 or not grid):
                    e = int(tok[0])
                    mode = start(e, kind)
                    names = ("moment_1a", "moment_2a", "moment_1b", "moment_2b", "shear_1", "shear_2", "axial_force", "torque") \
                        if kind == "bar_force" else ("Nx", "Ny", "Nxy", "Mx", "My", "Mxy", "Qx", "Qy")
                    if mode is not None:
                        for n, y in zip(names, x):
                            put("bars" if kind == "bar_force" else "shells", e, n, y)
            elif kind == "layers":
                if len(tok) > 4 and first_int and tok[1].isdigit():
                    x = _floats(tok[2:])
                    if len(x) >= 3:
                        e, ply = int(tok[0]), int(tok[1])
                        mode = start((e, ply), kind)
                        if mode is not None:
                            for n, y in zip(("s1", "s2", "t12"), x):
                                put("layers", e, f"ply{ply}_{n}", y)
    for e, r in val["shells"].items():
        for md, z in r.pop("_z", {}).items():
            for side, a in (("bottom", min(z, key=lambda q: q[0])), ("top", max(z, key=lambda q: q[0]))):
                for c, y in zip(("sx", "sy", "txy"), a[1:]):
                    r.setdefault(f"{c}_{side}", {})[md] = y
    if not any(val.values()):
        raise _bad(f"{Path(path).name}: no element stresses of eigenvectors in this .f06.",
                   "request STRESS = ALL (PRINT) in the case control of the SOL 103 run")
    if skipped:
        notes.append("tables of the .f06 that are not used: " + ", ".join(sorted(skipped)))
    return val, num, notes


# ------------------------------------------------------------------ text table and DMI cards
def _is_dmi(path) -> bool:
    with open(path, "r", encoding="latin-1") as fh:
        for ln in fh:
            if re.match(r"\s*DMI\*?[\s,]", ln, re.I):
                return True
            if ln.strip() and not ln.lstrip().startswith(("$", "#", "%")):
                if re.match(r"\s*(BEGIN|ENDDATA|SOL|CEND)\b", ln, re.I):
                    continue
                return False
    return False


def read_dmi_stress(path):
    """``({name: (type, {mode: value})}, notes)`` of the DMI cards of a file; every matrix of the file is read."""
    from .nastran import _cards
    head, col = {}, {}
    for name, d in _cards(str(path)):
        if name.rstrip("*") != "DMI":
            continue
        d = [str(x).strip() for x in d]
        nm = d[0]
        j = int(d[1])
        if j == 0:
            tin = int(d[3]) if len(d) > 3 and d[3] else 1
            if tin > 2:
                raise _bad(f"{Path(path).name}: DMI {nm} is complex; the stresses of real modes are real numbers.")
            f = [x for x in d[4:] if x]
            head[nm] = tuple(int(x) for x in f[-2:])
            continue
        out = col.setdefault((nm, j), {})
        row, thru = int(d[2]), False
        for x in d[3:]:
            if not x:
                continue
            if x.upper() == "THRU":
                thru = True
            elif re.fullmatch(r"\d+", x):                                      # an integer: the row of the next value
                if thru:
                    last = out[row - 1]
                    while row <= int(x):
                        out[row] = last
                        row += 1
                    thru = False
                else:
                    row = int(x)
            else:
                out[row] = _num(x)
                row += 1
    if not col:
        raise _bad(f"{Path(path).name}: no DMI cards with values.")
    res = {}
    for (nm, j), v in sorted(col.items()):
        nr, nc = head.get(nm, (max(v), 1))
        if max(v) > nr or j > nc:
            raise _bad(f"{Path(path).name}: DMI {nm} is {nr} x {nc}, but column {j} has a value in row {max(v)}.")
        res[nm.lower() if nc == 1 else f"{nm.lower()}_{j}"] = ("stress", v)
    return res, ["values of the DMI cards taken as stresses, rows = modes; terms that are not given are zero"]


def read_text_stress(path):
    """``({name: (type, {mode: value})}, notes)`` of the text table (module docstring)."""
    res, modes = {}, None
    for k, ln in enumerate(Path(path).read_text(encoding="utf-8-sig", errors="replace").splitlines(), 1):
        ln = re.split(r"[#%$]", ln, maxsplit=1)[0].replace(",", " ")
        tok = ln.split()
        if not tok:
            continue
        where = f"{Path(path).name}, line {k}"
        if tok[0].lower() in ("modes", "mode") and not res:
            if not all(t.isdigit() for t in tok[1:]) or len(tok) < 2:
                raise _bad(f"{where}: write the mode numbers after 'modes', such as modes 1 2 3.")
            modes = [int(t) for t in tok[1:]]
            continue
        name, tok = tok[0], tok[1:]
        kind = tok.pop(0).lower() if tok and tok[0].lower() in TYPES else None
        x = _floats(tok)
        if not tok or len(x) != len(tok):
            raise _bad(f"{where}: {tok[len(x)] if tok else 'nothing'} is not a number.",
                       "one line per result: name, optionally stress | force | moment | flow | none, then one value per mode")
        if modes is None:
            modes = list(range(1, len(x) + 1))
        if len(x) != len(modes):
            raise _bad(f"{where}: {len(x)} values for {len(modes)} modes.")
        if name.lower() in (n.lower() for n in res):
            raise _bad(f"{where}: {name} is there twice.")
        m = _LABEL.match(name)
        if kind is None:
            kind = result_type(m.group(2)) if m else "stress"
        res[name] = (kind, dict(zip(modes, x)))
    if not res:
        raise _bad(f"{Path(path).name}: no results in the file.")
    return res, []


def _sort_named(named):
    """Complete sets of ``element<ID>.<result>`` become elements, the rest stays under its name."""
    from ..stress_history import _QUADRATIC
    val = {k: {} for k in ("shells", "solids", "bars", "rods", "panels")}
    groups: dict = {}
    rest = {}
    for n, (t, v) in named.items():
        m = _LABEL.match(n)
        if m is None:
            rest[n] = (t, v)
            continue
        if _QUADRATIC.match(m.group(2)):
            raise _bad(f"{n} is not linear in the load, so the modes cannot be added up.",
                       "give the stress components; FLAAP forms von Mises, principal and extreme stresses from them")
        groups.setdefault(int(m.group(1)), {})[m.group(2)] = (n, t, v)
    keep = {k.lower(): k for k in SHELL + SOLID + BAR + ("axial_stress", "shear_stress")}
    for e, r in groups.items():
        r = {keep.get(k.lower(), k): x for k, x in r.items()}
        kind = ("shells" if set(SHELL) <= set(r) else "solids" if set(SOLID) <= set(r) else
                "bars" if any(k in BAR for k in r) else "rods" if "axial_stress" in r else
                "panels" if "shear_stress" in r else None)
        if kind is None:
            rest.update({n: (t, v) for n, t, v in r.values()})
        else:
            val[kind][e] = {k: v for k, (_, _, v) in r.items()}
    return val, rest


# ------------------------------------------------------------------ assembly
def _positions(source, ids, nodes) -> dict:
    """``{element id: node rows}`` from the element cards of the bulk data ``source``."""
    from .nastran import _cards, _int0
    if not source:
        return {}
    row = {int(g): i for i, g in enumerate(ids)}
    out = {}
    try:
        cards = _cards(str(source))
    except (OSError, ValueError):
        return {}
    for name, d in cards:
        spec = _CARDS.get(name.rstrip("*"))
        if spec is None:
            continue
        try:
            g = [_int0(x) for x in d[spec[0]:spec[0] + spec[1]]]
            if name.startswith("CONROD"):
                g = [_int0(x) for x in d[1:3]]
            if all(x in row for x in g):
                out[int(d[0])] = np.array([row[x] for x in g])
        except (ValueError, IndexError):
            continue
    return out


def _table(kind, val, modes, scale, place, nodes, notes):
    from ..stress_history import _Table
    need = {"shells": SHELL, "solids": SOLID, "rods": ("axial_stress",), "panels": ("shear_stress",)}.get(kind, ())
    ids, lost = [], 0
    for e in sorted(val):
        r = val[e]
        full = lambda k, r=r: k in r and all(m in r[k] for m in modes)                       # noqa: E731
        if all(full(k) for k in need) and (kind != "bars" or any(full(k) for k in BAR)):
            ids.append(e)
        else:
            lost += 1
    if lost:
        notes.append(f"{lost} {kind} without stresses in every mode are left out")
    if not ids:
        return None
    keys = []
    for e in ids:
        keys += [k for k in val[e] if k not in keys]
    C = np.array([[[val[e].get(k, {}).get(m, np.nan) * scale(result_type(k)) for k in keys] for e in ids] for m in modes], float)
    P, ends, plain = None, [], []
    if kind == "bars":
        ax = keys.index("axial_stress") if "axial_stress" in keys else None
        for j in range(len(ids)):                                              # no recovery points: bending printed as zero
            s = [C[:, j, keys.index(k)] for k in BAR if k in keys]
            plain.append(ax is not None and all(np.array_equal(x, C[:, j, ax]) for x in s if not np.isnan(x).any()))
            if plain[j]:
                C[:, j, [keys.index(k) for k in BAR if k in keys]] = np.nan
        P = np.full((len(modes), len(ids), 8), np.nan)
        for j, e in enumerate(ids):
            p = [[k for k in BAR if k[1] == s and k in val[e] and not np.isnan(C[0, j, keys.index(k)])] for s in "ab"]
            if plain[j]:
                p = [["axial_stress"], ["axial_stress"]]
            ends.append((len(p[0]), len(p[1])))
            for i, k in enumerate(p[0] + p[1]):
                P[:, j, i] = C[:, j, keys.index(k)]
    fixed = []
    for j, e in enumerate(ids):
        f = {}
        if e in place:
            f = {"_centre": nodes[place[e]].mean(0), "_nodes": place[e]}
        if kind == "bars":
            f["bending_included"] = not plain[j]
        fixed.append(f)
    return _Table(kind, np.array(ids, int), keys, C, P, ends, fixed)


def read_mode_stress(path, mm, *, length_scale=1.0, mass_scale=1.0, source=None, subcase=None, log=print) -> ModeStress:
    """Stresses of the imported modes ``mm`` (as read: file axes, SI) from ``path``.  ``source``: bulk data with the element
    cards, for the positions of the elements."""
    from ..stress_history import _Table
    from .modal_import import file_mode_numbers
    from .nastran import _is_f06
    path = Path(path)
    ids = np.asarray(mm.node_ids if mm.node_ids is not None else np.arange(1, len(mm.nodes) + 1), int)
    nodes = np.asarray(mm.nodes, float)
    n = len(mm.omega)
    numbers = file_mode_numbers(mm)
    rest: dict = {}
    if _is_f06(str(path)):
        val, _, notes = read_f06_stress(path, subcase)
    else:
        named, notes = read_dmi_stress(path) if _is_dmi(path) else read_text_stress(path)
        val, rest = _sort_named(named)
        if _is_dmi(path):
            rest = {k: (t, {m: v.get(m, 0.0) for m in {*v, *numbers.tolist()}}) for k, (t, v) in rest.items()}
    ls, ms = float(length_scale), float(mass_scale)
    sc = {"stress": ms / ls, "force": ms * ls, "moment": ms * ls * ls, "flow": ms, "none": 1.0}
    got = {m for e in val.values() for r in e.values() for v in r.values() for m in v} | {m for _, v in rest.values() for m in v}
    have = np.array([int(m) in got for m in numbers])
    if not have.any():
        raise _bad(f"{path.name}: the file has stresses of the modes {', '.join(map(str, sorted(got)[:8]))}, the structure has "
                   f"the modes {', '.join(map(str, numbers[:8]))}.")
    modes = [int(m) for m in numbers[have]]
    place = _positions(source, ids, nodes) if any(val.values()) else {}
    tables = {}
    for kind, e in val.items():
        t = _table(kind, e, modes, sc.__getitem__, place, nodes, notes) if e else None
        if t is not None:
            tables[kind] = t
    for kind, pick in (("points", lambda t: t == "stress"), ("quantities", lambda t: t != "stress")):
        nm = [k for k, (t, _) in rest.items() if pick(t)]
        if nm:
            miss = [k for k in nm if any(m not in rest[k][1] for m in modes)]
            if miss:
                raise _bad(f"{path.name}: {miss[0]} has no value for every mode.")
            C = np.array([[[rest[k][1][m] * sc[rest[k][0]]] for k in nm] for m in modes], float)
            tables[kind] = _Table(kind, np.array(nm, object), ["value"], C, None, [], [{"type": rest[k][0]} for k in nm])
    if not tables:
        raise _bad(f"{path.name}: no element has stresses in every imported mode.")
    for t in tables.values():                                                  # rows of the modes without stresses: zero
        C = np.zeros((n, *t.C.shape[1:]))
        C[have] = t.C
        C[:, np.isnan(t.C).any(0)] = np.nan
        t.C = C
        if t.P is not None:
            P = np.zeros((n, *t.P.shape[1:]))
            P[have] = t.P
            P[:, np.isnan(t.P).any(0)] = np.nan
            t.P = P
    om = np.asarray(mm.omega, float).ravel()
    words = ", ".join(f"{len(t.ids)} {'named results' if k in ('points', 'quantities') else k}" for k, t in tables.items())
    log(f"  stresses of the modes from {path.name}: {words}; modes {', '.join(map(str, modes[:12]))}{' ...' if len(modes) > 12 else ''}")
    for x in notes:
        log(f"    {x}")
    return ModeStress(tables, numbers, have, om < 0.05 * 2 * np.pi, ids, nodes, np.asarray(mm.dof_vectors(), float).copy(),
                      path.name, notes)
