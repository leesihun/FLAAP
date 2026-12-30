"""Build structure + aerodynamic model from resolved flat-config values."""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .progress import run_log, stage as progress_stage     # run progress (no-op outside runner.run)
from ..errors import InputError
from . import words_spec

MATERIALS = {   # E [Pa], nu, rho [kg/m^3]
    "aluminum": (71.0e9, 0.33, 2700.0),
    "steel": (210.0e9, 0.30, 7850.0),
    "titanium": (114.0e9, 0.34, 4430.0),
    "cfrp_quasi": (60.0e9, 0.30, 1600.0),
}


@dataclass
class Case:
    """Everything a route needs."""
    values: dict
    modal: object                      # ModalModel or FlexibleAircraft
    mesh: object                       # AeroMesh
    modes: object                      # AeroModes (structural [+ control] columns)
    bref: float
    mach: float
    names: list[str]
    controls: list[str] = field(default_factory=list)   # control columns appended to `modes`
    struct_vis: dict = field(default_factory=dict)       # nodes / quads / edges / tris for viewers
    extra: dict = field(default_factory=dict)

    @property
    def M(self):
        return self.extra["hinge_MKC"][0] if "hinge_MKC" in self.extra else self.modal.M

    @property
    def K(self):
        return self.extra["hinge_MKC"][1] if "hinge_MKC" in self.extra else self.modal.K

    def C(self):
        if "hinge_MKC" in self.extra:
            return self.extra["hinge_MKC"][2]
        c = self.modal.C
        return c() if callable(c) else c

    @property
    def nstruct(self) -> int:
        return self.M.shape[0]


def _path(values, key, base: Path) -> Path:
    p = Path(values[key])
    return p if p.is_absolute() else (base / p)


NASTRAN_DECK_SUFFIXES = (".bdf", ".dat", ".nas", ".bulk", ".blk")


def _spc_sets_of(v, base) -> list:
    """:func:`flaap.io.nastran_fe.spc_set_freedom` of the structure deck of a ``structure nastran`` case (bulk / run
    deck), else []."""
    if str(v.get("structure")) != "nastran" or not nastran_fe_deck(v, base):
        return []
    try:
        from ..io.nastran_fe import spc_set_freedom
        return spc_set_freedom(str(_path(v, "structure_file", base)))
    except Exception:                                    # noqa: BLE001 - an unreadable deck has its own messages
        return []


def nastran_fe_deck(values, base: Path) -> bool:
    """structure nastran whose structure_file is a bulk / run deck (not a SOL 103 .f06): FLAAP builds the shell
    FE model of the deck and solves the modes itself (:mod:`flaap.io.nastran_fe`)."""
    if str(values.get("structure", "")).lower() != "nastran" or "structure_file" not in values:
        return False
    return Path(str(values["structure_file"])).suffix.lower() in NASTRAN_DECK_SUFFIXES


def structure_mass(values, base: Path) -> dict:
    """Total structural mass recorded in the structure file, for unit checks: Nastran GPWG (PARAM,GRDPNT)
    times PARAM,WTMASS = mass in the solver (generalized-mass) unit under ``solver``; times mass_scale = kg.
    Empty dict when the file gives none."""
    if str(values.get("structure", "")).lower() != "nastran" or "structure_file" not in values \
            or nastran_fe_deck(values, base):
        return {}
    from ..io.nastran import read_f06_mass
    try:
        bulk = str(_path(values, "bulk_file", base)) if values.get("bulk_file") else None
        mi = read_f06_mass(str(_path(values, "structure_file", base)), bulk)
    except Exception:  # noqa: BLE001 - a unit hint must never break a build
        return {}
    if mi.get("gpwg_mass") is None:
        return mi
    w = mi["wtmass"] if mi.get("wtmass") is not None else 1.0
    return {**mi, "wtmass": w, "solver": mi["gpwg_mass"] * w}


def structure_bbox(nodes):
    """Bounding box (lo, hi) of the structural nodes [m].  The "structure bounding box" log line of the build and
    :func:`model_facts` both read it from here."""
    n = np.asarray(nodes, float)
    return n.min(axis=0), n.max(axis=0)


def structure_mass_kg(mass_info: dict, mass_scale: float):
    """Mass [kg] of a :func:`structure_mass` result (solver mass units times ``mass_scale``) or None.  Used by the
    "structure mass (GPWG ...)" log line and by :func:`model_facts`."""
    return None if mass_info.get("solver") is None else mass_info["solver"] * mass_scale


def structure_density(values, base: Path) -> dict:
    """Densest MAT1 / MAT2 / MAT8 of a Nastran deck (``bulk_file`` if given, else ``structure_file``; an .f06 only
    through its bulk data echo), for unit checks: ``{"card", "mid", "E", "rho", "wtmass", "rho_solver"}`` with
    ``rho_solver = RHO x WTMASS`` in solver mass / length^3 (times mass_scale / length_scale^3 = kg/m^3).  Empty
    dict when the deck gives no material density.  The densest one is taken because decks often carry massless
    or near-massless dummy materials (Delft-Pazy: RHO 1e-11 next to the aluminium 2.795e-6)."""
    if str(values.get("structure", "")).lower() != "nastran" or "structure_file" not in values:
        return {}
    from ..io.nastran_fe import scan_materials
    try:
        key = "bulk_file" if values.get("bulk_file") else "structure_file"
        sc = scan_materials(str(_path(values, key, base)))
    except Exception:  # noqa: BLE001 - a unit hint must never break a build
        return {}
    mats = [m for m in sc["materials"] if m["rho"] > 0]
    if not mats:
        return {}
    m = max(mats, key=lambda m: m["rho"])
    w = sc["wtmass"] or 1.0
    return {**m, "wtmass": w, "rho_solver": m["rho"] * w}


def deck_unit_facts(values, base: Path) -> dict:
    """The unit-check facts of a ``structure nastran`` bulk / run deck read from the deck alone, without building
    the model: ``bbox`` [m] (extent of the GRIDs in basic coordinates times ``length_scale``), ``length_scale``,
    ``mass_scale``, ``n_nodes`` and ``material`` (:func:`structure_density`).  The units of a deck do not depend on
    its SPC set, so a GUI can still offer the unit choice when the build stops at a constraint error.  Empty dict
    for other structures or a deck that cannot be read."""
    if not nastran_fe_deck(values, base):
        return {}
    try:
        from ..io.nastran_fe import read_fe_deck
        deck = read_fe_deck(str(_path(values, "structure_file", base)))
        X = np.array([np.asarray(p, float) for p in deck.grids.values()], float).reshape(-1, 3)
        ls, ms = float(values.get("length_scale", 1.0)), float(values.get("mass_scale", 1.0))
    except Exception:  # noqa: BLE001 - a unit hint must never break a build
        return {}
    if not X.shape[0]:
        return {}
    out = {"bbox": (np.ptp(X, axis=0) * ls).tolist(), "length_scale": ls, "mass_scale": ms, "n_nodes": int(X.shape[0])}
    dn = structure_density(values, base)
    if dn:
        out["material"] = dn
    return out


def _fact(value, unit, source=None, reason=None):
    """One entry of :func:`model_facts`: ``value`` (plain float / list / str / None), its ``unit`` string, where it
    comes from (``source``) and, when ``value`` is None, the one-line ``reason`` it is unknown."""
    return {"value": value, "unit": unit, "source": source, "reason": reason}


def rigid_body_sentence(n: int) -> str:
    """The plain fact a form shows beside the free-flying methods: how many rigid-body modes the model has."""
    if n == 0:
        return ("the model has no rigid-body modes (it is clamped), so a free-flying method cannot run on it; "
                "a clamped wing runs control effectiveness or divergence")
    return f"the model has {n} rigid-body mode{'s' if n != 1 else ''}"


def method_stop(case):
    """The input error at which the run of the built ``case`` is certain to stop, known only once the model is built
    (:class:`flaap.errors.InputError`), or None.  A GUI shows it before the run."""
    v = case.values if isinstance(case.values, dict) else {}
    if v.get("model") != "trim" or case.mesh is None:
        return None
    if v.get("mode") == "derivatives":
        from .trim_routes import undeclared_free_motion
        return undeclared_free_motion(case)
    if v.get("mode") == "survey":
        from .survey_routes import vn_speed_error
        from .trim_ext_spec import survey_source
        return vn_speed_error(v, case) if survey_source(v) in ("vn", "both") else None
    return None


def _fe_mass(case):
    """:meth:`flaap.io.nastran_fe.NastranFE.mass_summary` (deck units, WTMASS applied) of a case whose structure is a
    Nastran bulk deck that FLAAP assembled, else None."""
    fe = case.extra.get("nastran_fe") if isinstance(case.extra, dict) else None
    if fe is None:
        return None
    try:
        ms = fe.mass_summary()
    except Exception:  # noqa: BLE001 - facts must never break a build
        return None
    return ms if ms.get("mass") is not None and np.isfinite(ms["mass"]) and ms["mass"] > 0 else None


def model_facts(case) -> dict:
    """Facts about the built model, for a GUI to show before the run.  Nothing is computed here that the build does
    not already compute: the rigid-body properties are the ``body_axes`` record of
    :func:`flaap.maneuver.body_axes_model` (the "rigid-body properties from ..." log line), the bounding box is
    :func:`structure_bbox` (the "structure bounding box" log line), the mass of a Nastran file is
    :func:`structure_mass` (the "structure mass (GPWG ...)" log line).

    Returns ``{key: {"value", "unit", "source", "reason"}}``, JSON-serialisable.  ``value`` is None (with a
    one-line ``reason``) when the model does not give it; nothing is estimated.  Keys: ``total_mass`` [kg],
    ``cg`` [m] (x, y, z; an unknown component is None), ``inertia_pitch`` (I_yy) and ``inertia_roll`` (I_xx)
    [kg m^2] about the CG, ``n_rigid_modes``, ``n_elastic_modes`` [-], ``first_elastic_hz`` [Hz] (the lowest
    five), ``bounding_box`` [m] ({"min": [x, y, z], "max": [x, y, z]}), ``units`` (the ``units`` key as given),
    ``length_scale`` / ``mass_scale`` [-] (to m / to kg).  The fact "the model has N rigid-body modes" is
    ``n_rigid_modes``; :func:`rigid_body_sentence` words it."""
    v = case.values if isinstance(case.values, dict) else {}
    modal = case.modal
    base = case.extra.get("config_dir") if isinstance(case.extra, dict) else None
    ba = (case.extra.get("body_axes") if isinstance(case.extra, dict) else None) or {}
    ls, ms = float(v.get("length_scale", 1.0)), float(v.get("mass_scale", 1.0))
    out: dict = {}
    # ---- rigid-body properties (maneuver.body_axes_model record)
    why_ba = ("needs rigid_body_axes with rigid-body modes in the structure (a free-free model); the clamped "
              "or restrained model has no rigid-body mass properties")
    src_ba = "rigid-body modes fitted by body_axes_model (log: rigid-body properties)"
    if ba.get("mass") is not None:
        out["total_mass"] = _fact(float(ba["mass"]), "kg", src_ba)
    else:
        mi = {}
        try:
            mi = structure_mass(v, Path(base)) if base is not None else {}
        except Exception:  # noqa: BLE001 - facts must never break a build
            mi = {}
        kg = structure_mass_kg(mi, ms)
        fe_ms = _fe_mass(case)
        if kg is not None:
            out["total_mass"] = _fact(float(kg), "kg", "Nastran GPWG x WTMASS x mass_scale (log: structure mass)")
        elif fe_ms is not None:
            # a bulk deck that FLAAP assembles itself (clamped or free): the mass matrix it built
            out["total_mass"] = _fact(fe_ms["mass"] * ms, "kg", "mass matrix of the deck as FLAAP assembled it, WTMASS "
                                      "and mass_scale applied (log: nastran FE: GPWG check)")
        else:
            out["total_mass"] = _fact(None, "kg", None, why_ba)
    fm = _fe_mass(case)
    cg_fe = [float(x) * ls for x in fm["cg"]] if fm is not None and np.all(np.isfinite(fm["cg"])) else None
    src_fe = "mass matrix of the deck as FLAAP assembled it (log: nastran FE: GPWG check)"
    if ba.get("cg") is not None:
        known = ba.get("cg_known") or [True] * 3
        # a component the rigid modes leave open stays open: of a half model the mass matrix gives the CG of the half
        out["cg"] = _fact([float(x) if k else None for x, k in zip(ba["cg"], known)], "m", src_ba)
    elif cg_fe is not None:
        out["cg"] = _fact(cg_fe, "m", src_fe)
    else:
        out["cg"] = _fact(None, "m", None, why_ba)
    axes = ", ".join(ba.get("kinds") or [])
    for key, name, motion in (("inertia_pitch", "Iyy", "pitch"), ("inertia_roll", "Ixx", "roll")):
        out[key] = (_fact(float(ba[name]), "kg m^2", src_ba) if ba.get(name) is not None
                    else _fact(None, "kg m^2", None, f"the rigid-body motions of this model ({axes}) do not include "
                                                    f"{motion}" if axes else why_ba))
    # ---- modes
    freq = None
    n_rigid = None
    src_modes = None
    if modal is not None and hasattr(modal, "freq_hz"):                       # ModalModel
        f = np.asarray(modal.freq_hz, float)
        rhz = float(v.get("rigid_hz", 0.5))
        n_rigid = int(np.sum(f < rhz))
        freq = np.sort(f[f >= rhz])
        src_modes = f"modal frequencies; modes below rigid_hz {rhz:g} Hz count as rigid-body"
    elif modal is not None and hasattr(modal, "n_rigid") and hasattr(modal, "K"):   # FlexibleAircraft
        nb = int(modal.n_rigid)
        kd, md = np.diag(np.asarray(modal.K, float)), np.diag(np.asarray(modal.M, float))
        n_rigid = int(ba["n_rigid_modes"]) if ba.get("n_rigid_modes") is not None else nb
        if md.size > nb:
            freq = np.sqrt(np.abs(kd[nb:]) / np.where(md[nb:] > 0, md[nb:], np.nan)) / (2 * np.pi)
        else:
            freq = np.zeros(0)
        src_modes = "modal matrices of the free-flying model (elastic block)"
    nomodel = "the case has no modal model"
    out["n_rigid_modes"] = (_fact(n_rigid, "-", src_modes) if n_rigid is not None
                            else _fact(None, "-", None, nomodel))
    out["n_elastic_modes"] = (_fact(int(freq.size), "-", src_modes) if freq is not None
                              else _fact(None, "-", None, nomodel))
    out["first_elastic_hz"] = (_fact([float(x) for x in freq[:5]], "Hz", src_modes) if freq is not None
                               else _fact(None, "Hz", None, nomodel))
    # ---- geometry and units
    nodes = getattr(modal, "nodes", None)
    if nodes is not None and np.asarray(nodes).size:
        lo, hi = structure_bbox(nodes)
        out["bounding_box"] = _fact({"min": [float(x) for x in lo], "max": [float(x) for x in hi]}, "m",
                                    "structural nodes (log: structure bounding box)")
    else:
        out["bounding_box"] = _fact(None, "m", None, "the structure has no node coordinates")
    u = v.get("units")
    out["units"] = (_fact(str(u), "-", "the unit system of the file, as set in the configuration") if u is not None
                    else _fact(None, "-", None, "the unit system of the file is not given: the file is read with this "
                                                "length scale and mass scale (default SI: m, kg, s)"))
    out["length_scale"] = _fact(ls, "-", "the length scale (file length unit to m)")
    out["mass_scale"] = _fact(ms, "-", "the mass scale (file mass unit to kg)")
    return out


def fe_factors(v) -> dict:
    """``fe_factors E:1, 1.05, T:3, 0.97`` -> {"E:1": 1.05, "T:3": 0.97} (empty when the key is not set)."""
    x = v.get("fe_factors")
    x = [] if x in (None, "", "none", []) else x if isinstance(x, (list, tuple)) else [x]
    try:
        if len(x) % 2:
            raise ValueError
        return {str(a).strip().upper(): float(b) for a, b in zip(x[0::2], x[1::2])}
    except (TypeError, ValueError):
        raise InputError(f"{words_spec.label('fe_factors')}: give pairs of a property and a factor.",
                         field_name="fe_factors", hint="fe_factors E:1, 1.05, T:3, 0.97") from None


def measured_frequencies(v) -> list:
    """``measured_frequencies 1, 9.6, 2, 38.2`` -> [(1, 9.6), (2, 38.2)] (mode number, Hz)."""
    x = v.get("measured_frequencies")
    x = [] if x in (None, "", "none", []) else x if isinstance(x, (list, tuple)) else [x]
    try:
        out = [(int(float(a)), float(b)) for a, b in zip(x[0::2], x[1::2])]
        if len(x) % 2 or any(n < 1 or n != float(a) or not 0 < f < 1e9 for (n, f), a in zip(out, x[0::2])) \
                or len({n for n, _ in out}) < len(out):
            raise ValueError
        return out
    except (TypeError, ValueError):
        raise InputError(f"{words_spec.label('measured_frequencies')}: give pairs of a mode number (each once) and "
                         "its frequency in Hz above 0.", field_name="measured_frequencies",
                         hint="measured_frequencies 1, 9.6, 2, 38.2") from None


def _apply_measured(modal, v, log):
    """Replace mode frequencies by measured ones (shapes and generalized masses stay, so K_i = m_i omega_i^2)."""
    pairs = measured_frequencies(v)
    if not pairs:
        return modal
    if not hasattr(modal, "omega"):
        raise InputError("Measured frequencies need a structure with separate modes; this model has coupled degrees "
                         "of freedom.", field_name="measured_frequencies", hint="Remove measured_frequencies")
    import copy
    f = np.asarray(modal.freq_hz, float)
    modal = copy.copy(modal)
    modal.omega = np.array(modal.omega, float)
    for n, hz in pairs:
        if n > f.size:
            raise InputError(f"Measured frequencies: mode {n} does not exist, the model has {f.size} modes.",
                             field_name="measured_frequencies", hint=f"Use mode numbers from 1 to {f.size}, or raise nmodes")
        if not f[n - 1] > 1e-3:
            raise InputError(f"Measured frequencies: mode {n} is a rigid-body mode of the model.",
                             field_name="measured_frequencies", hint="Give elastic modes only")
        modal.omega[n - 1] = 2 * np.pi * hz
    log("  measured frequencies used: " + ", ".join(f"mode {n} {f[n - 1]:.4g} -> {hz:.4g} Hz" for n, hz in pairs))
    return modal


def _material(v):
    from ..structures.plate import OrthotropicMaterial
    name = v.get("material", "aluminum")
    E, nu, rho = MATERIALS.get(name, MATERIALS["aluminum"])
    E = float(v.get("young", E))
    nu = float(v.get("poisson", nu))
    rho = float(v.get("material_density", rho))
    return OrthotropicMaterial.isotropic(E, nu, rho), (E, nu, rho)


def _clamp(v):
    """``clamp`` -> (axis, coordinate) or None.  Anything else is an error (it used to fall back to
    'y, 0.0' silently, so 'clamp x, 0.2' or 'clamp banana' gave the root-clamped answer)."""
    c = v.get("clamp", "y, 0.0")
    if c in (None, "none", False):
        return None
    if isinstance(c, str):
        c = [p for p in c.replace(",", " ").split() if p]
    if isinstance(c, (list, tuple)) and len(c) == 2 and str(c[0]).lower() in ("x", "y", "z"):
        try:
            return str(c[0]).lower(), float(c[1])
        except (TypeError, ValueError):
            pass
    raise InputError(f"{words_spec.label('clamp')} needs an axis and a coordinate (axis x, y or z), or none.",
                     field_name="clamp", hint="clamp y, 0.0   # or: clamp none")


def _count(x, default: int, key: str) -> int:
    """Panel / node count: None -> default; an explicit value < 1 is an error (it used to be replaced
    by the default silently through 'int(x or default)')."""
    if x is None:
        return default
    n = int(x)
    if n < 1:
        raise InputError(f"{words_spec.label(key)} is {x}; give at least 1.", field_name=key, hint=f"{key} {default}")
    return n


def surfaces_from_values(v: dict):
    """``surfaceN`` / ``controlN`` keys -> list of Surface (None if none given)."""
    from ..geometry import Surface
    idx = sorted(int(k[7:]) for k in v if k.startswith("surface") and k[7:].isdigit())
    if not idx:
        return None
    surfs = []
    spacing = surface_spacings(v)
    for i in idx:
        s = v[f"surface{i}"]
        name = str(s[0])
        sp = spacing.get(name, {})
        cls = Surface if sp.get("chord_tip") is None else TaperedSpacingSurface
        sf = cls(name, (float(s[1]), float(s[2]), float(s[3])), float(s[4]),
                 (float(s[5]), float(s[6]), float(s[7])), float(s[8]), nchord=int(s[9]), nspan=int(s[10]))
        for key, attr in (("chord", "chord_spacing"), ("span", "span_spacing"), ("chord_tip", "chord_spacing_tip")):
            if sp.get(key) is not None:
                setattr(sf, attr, sp[key])
        surfs.append(sf)
    add_controls(surfs, v)
    return surfs


SPACING_WORDS = ("linear", "cosine", "sine")


def _division_list(fields, n: int, key: str):
    """``chord_spacingN`` / ``span_spacingN`` fractions -> spacing for ``n`` boxes: a word (linear | cosine | sine)
    or ``n + 1`` division fractions 0 .. 1 (percent 0 .. 100 when the last value is 100, as a ZAERO AEFACT)."""
    f = list(fields)
    if len(f) == 1 and str(f[0]).lower() in SPACING_WORDS:
        return str(f[0]).lower()
    try:
        a = np.array([float(x) for x in f], float)
    except (TypeError, ValueError):
        raise InputError(f"{words_spec.label(key)}: give linear | cosine | sine or the division fractions "
                         f"0 ... 1 ({f}).", field_name=key, hint=f"{key} wing, 0, 0.25, 0.5, 0.75, 1") from None
    if a.size and abs(a[-1] - 100.0) < 1e-6:
        a = a / 100.0
    if a.size != n + 1:
        raise InputError(f"{words_spec.label(key)}: {a.size} division values for {n} boxes; give {n + 1} (0 ... 1).",
                         field_name=key, hint=f"{key} wing, " + ", ".join(f"{x:g}" for x in np.linspace(0, 1, n + 1)))
    return a


def surface_spacings(v: dict) -> dict:
    """``chord_spacingN surface, d0, ..., dn [, tip, d0, ..., dn]`` and ``span_spacingN surface, d0, ..., dm``
    -> {surface name: {"chord", "chord_tip", "span"}} (box division lines of a surfaceN; ZAERO AEFACT LRCHD /
    LTCHD / LSPAN).  The division counts must match the surface's nchord / nspan."""
    import re
    rows = {}
    for k in v:
        if not isinstance(k, str):
            continue
        m = re.fullmatch(r"(chord|span)_spacing(\d+)", k)
        if m:
            rows[k] = m.group(1)
    if not rows:
        return {}
    counts = {}
    for k in v:
        if isinstance(k, str) and k.startswith("surface") and k[7:].isdigit():
            s = v[k] if isinstance(v[k], list) else [v[k]]
            if len(s) >= 11:
                counts[str(s[0])] = (int(s[9]), int(s[10]))
    out: dict = {}
    for k, what in sorted(rows.items(), key=lambda kv: int(re.sub(r"\D", "", kv[0]) or 0)):
        f = v[k] if isinstance(v[k], list) else [v[k]]
        name = str(f[0])
        if name not in counts:
            raise InputError(f"{words_spec.label(k)}: there is no surface named {name}.", field_name=k,
                             hint=f"{k} <surface name>, 0, 0.5, 1")
        nc, ns = counts[name]
        d = out.setdefault(name, {})
        rest = list(f[1:])
        if what == "span":
            d["span"] = _division_list(rest, ns, k)
            continue
        low = [str(x).lower() for x in rest]
        if "tip" in low:
            i = low.index("tip")
            d["chord"] = _division_list(rest[:i], nc, k)
            d["chord_tip"] = _division_list(rest[i + 1:], nc, k)
        else:
            d["chord"] = _division_list(rest, nc, k)
    return out


from ..geometry import Surface as _Surface, _spacing as _geo_spacing  # noqa: E402


@dataclass
class TaperedSpacingSurface(_Surface):
    """A surfaceN whose chordwise box division differs at the root and at the tip (ZAERO CAERO7 LRCHD /
    LTCHD): the division lines join equal division numbers of root and tip by straight lines; the box
    fractions used for controls and the jig are the root ones (``chord_spacing``)."""
    chord_spacing_tip: object = None

    def corner_grid(self) -> np.ndarray:
        g = _Surface.corner_grid(self)
        if self.chord_spacing_tip is None:
            return g
        eta = _geo_spacing(self.nspan, self.span_spacing)
        xr = _geo_spacing(self.nchord, self.chord_spacing)
        xt = _geo_spacing(self.nchord, self.chord_spacing_tip)
        r = np.asarray(self.root_le, float)
        t = np.asarray(self.tip_le, float)
        # point = (1 - eta) * root division point + eta * tip division point
        pr = r[0] + xr * self.root_chord
        pt = t[0] + xt * self.tip_chord
        g[:, :, 0] = (1 - eta)[:, None] * pr[None, :] + eta[:, None] * pt[None, :]
        return g


def parse_control(c) -> tuple:
    """``controlN`` value -> (name, surface, hinge, eta0, eta1, gain, antisymmetric).

    ``name, surface_name, hinge, eta0, eta1 [, gain] [, antisym]``: entries sharing a ``name`` on several
    surfaces form one linked control (AESLINK); ``gain`` (default 1, may be negative) scales the part,
    ``antisym`` flips the sign on a surface at y < 0.
    """
    c = list(c)
    anti = False
    if len(c) > 5 and str(c[-1]).lower() in ("antisym", "antisymmetric"):
        anti = True
        c = c[:-1]
    gain = float(c[5]) if len(c) > 5 else 1.0
    return str(c[0]), str(c[1]), float(c[2]), float(c[3]), float(c[4]), gain, anti


def add_controls(surfs, v):
    from ..geometry import ControlSurface
    for k in sorted((k for k in v if k.startswith("control") and k[7:].isdigit()), key=lambda s: int(s[7:])):
        name, sname, hinge, e0, e1, gain, anti = parse_control(v[k])
        if surfs and not any(s.name == sname for s in surfs):
            raise InputError(f"{words_spec.label(k)} ({name}): there is no surface named {sname}. Surfaces of this model: "
                             f"{', '.join(s.name for s in surfs)}.", field_name=k,
                             hint=f"{k} {name}, {surfs[0].name}, {hinge:g}, {e0:g}, {e1:g}")
        for s in surfs:
            if s.name == sname:
                s.control_surfaces.append(ControlSurface(name, hinge, (e0, e1), anti, gain))


JIG_KINDS = ("incidence", "twist", "airfoil", "twist_axis")


def jig_entries(v: dict) -> dict:
    """``incidenceN`` / ``twistN`` / ``airfoilN`` / ``twist_axisN`` keys -> {kind: {surface name: [fields]}}."""
    import re
    out = {k: {} for k in JIG_KINDS}
    for key in sorted(v, key=str):
        m = re.fullmatch(r"(incidence|twist|airfoil|twist_axis)(\d+)", str(key))
        if m:
            lst = v[key] if isinstance(v[key], list) else [v[key]]
            out[m.group(1)][str(lst[0])] = list(lst[1:])
    return out


def airfoil_words(v: dict) -> str:
    """The mean lines of the case in words: the key ``airfoil``, or what ``airfoilN`` gives each surface."""
    glob = str(v.get("airfoil", "flat") or "flat").lower()
    own = {nm: " to ".join(dict.fromkeys(Path(str(x)).name for x in f)) for nm, f in jig_entries(v)["airfoil"].items() if f}
    if not own:
        return glob
    said = [f"{nm} {w}" for nm, w in own.items()]
    return ", ".join(said + ([f"others {glob}"] if glob not in ("", "flat", "none", "0") else []))


def _is_body_plate(sf) -> bool:
    kind = str(getattr(sf, "kind", "") or "").lower()
    nm = str(sf.name).lower()
    return kind == "body" or "body" in nm or "fuselage" in nm


def _mean_line_spec(spec, base):
    """flat / nacaMPXX stay as they are; anything else is a file name relative to the config directory."""
    s = str(spec).strip()
    low = s.lower()
    if low in ("", "flat", "none", "0") or (low.startswith("naca") and low[4:].isdigit()):
        return low
    p = Path(s)
    if not p.is_absolute() and base is not None:
        p = Path(base) / p
    return str(p)


def apply_jig(surfs, v: dict, base=None, log=run_log) -> bool:
    """Put the jig shape of the config on the surfaces (before ``build_mesh``): ``incidenceN <surface>, <deg>``,
    ``twistN <surface>, <root deg>, <tip deg>`` or ``eta:deg`` pairs, ``airfoilN <surface>, <root>[, <tip>]``,
    ``twist_axisN <surface>, streamwise|normal[, <chord fraction>]``.  The global ``airfoil`` (route aero) is
    the mean line of every lifting surface without its own ``airfoilN`` except body plates and fins (|dihedral|
    >= 60 deg; give a fin its own ``airfoilN``).  Body plates always stay flat.  Returns True when any surface
    has a jig shape.  Unknown surface names raise ValueError (never a silently flat wing)."""
    from ..geometry import mean_line, parse_twist
    ent = jig_entries(v)
    names = [s.name for s in surfs]
    for kind, d in ent.items():
        for nm in d:
            if nm not in names:
                key = next((k for k in v if str(k).startswith(kind) and str(k)[len(kind):].isdigit()
                            and str(v[k][0] if isinstance(v[k], list) else v[k]) == nm), f"{kind}1")
                raise InputError(f"{words_spec.row_label(key)}: there is no surface named {nm}. Surfaces of this "
                                 f"model: {', '.join(names)}.", field_name=key,
                                 hint="use one of these names, or add a surfaceN row with that name")
    glob = str(v.get("airfoil", "flat") or "flat").strip()     # a key of route aero only (CFG-KEY-003 elsewhere)
    glob_flat = glob.lower() in ("", "flat", "none", "0") or v.get("model", "aero") != "aero"
    default_on = []
    for s in surfs:
        body = _is_body_plate(s)
        if body and any(s.name in d for d in ent.values()):
            raise ValueError(f"surface {s.name!r} is a body plate (fuselage): it stays flat, remove its "
                             "incidence / twist / airfoil keys")
        if s.name in ent["incidence"]:
            f = ent["incidence"][s.name]
            if len(f) != 1:
                raise ValueError(f"incidenceN {s.name}: give one angle [deg]")
            s.incidence = float(f[0])
        if s.name in ent["twist"]:
            s.twist = parse_twist(ent["twist"][s.name])
        if s.name in ent["twist_axis"]:
            f = ent["twist_axis"][s.name]
            ax = str(f[0]).lower() if f else "streamwise"
            if ax not in ("streamwise", "normal"):
                raise ValueError(f"twist_axisN {s.name}: streamwise or normal, got {f[0]!r}")
            s.twist_axis = ax
            if len(f) > 1:
                s.twist_axis_chord = float(f[1])
        if s.name in ent["airfoil"]:
            f = ent["airfoil"][s.name]
            if not 1 <= len(f) <= 2:
                raise ValueError(f"airfoilN {s.name}: give the root mean line and optionally the tip mean line")
            r = _mean_line_spec(f[0], base)
            t = _mean_line_spec(f[1], base) if len(f) > 1 else r
            mean_line(r), mean_line(t)                         # parse now: a bad spec fails here, not later
            s.camber = (r, t)
        elif not glob_flat and not body:
            rr, tt = np.asarray(s.root_le, float), np.asarray(s.tip_le, float)
            dih = float(np.degrees(np.arctan2(abs(tt[2] - rr[2]), abs(tt[1] - rr[1]))))
            if dih < 60.0:
                spec = _mean_line_spec(glob, base)
                mean_line(spec)
                s.camber = (spec, spec)
                default_on.append(s.name)
            else:
                log(f"  airfoil {glob}: not applied to {s.name} (dihedral {dih:.0f} deg, a fin; give it airfoilN)")
    if default_on and len(default_on) < len(surfs):
        log(f"  airfoil {glob} (global): mean line of " + ", ".join(default_on))
    any_jig = any(s.has_jig for s in surfs)
    if any_jig:
        for s in surfs:
            if s.has_jig:
                tw = s.twist_deg(np.array([0.0, 1.0]))
                cam = s.camber if s.camber is not None else ("flat", "flat")
                log(f"  jig shape {s.name}: incidence {s.incidence:g} deg, twist root {tw[0]:.4g} / tip "
                    f"{tw[1]:.4g} deg ({s.twist_axis}), mean line {cam[0]} -> {cam[1]}")
        mirrors = [s.name for s in surfs if s.has_jig and (s.name + "_l") in names
                   and not next(t for t in surfs if t.name == s.name + "_l").has_jig]
        for nm in mirrors:
            log(f"  WARNING: {nm} has a jig shape but its mirror {nm}_l is flat - give {nm}_l the same keys")
        from .specs import JIG_USERS
        model, mode = str(v.get("model", "aero")), v.get("mode")
        use = JIG_USERS.get(model, ())
        if use is not None and mode not in use:
            log(f"  jig shape not used by model {model} mode {mode}: the analysis is linear about the flat planform "
                "(the jig shape only sets the static mean state, see model aero / trim / uvlm steady)")
    return any_jig


def _vis_from_fe(fe, nodes, chain=False):
    """Viewer connectivity ``{"nodes", "quads" / "tris" / "tets" / "edges"}`` of the FE model ``fe``.  A source with
    no element connectivity gets no edges and ``vis_edges "none"`` (the viewer then shows the nodes only; nodes
    chained in file order drew a zigzag line).  ``chain=True`` is for a beam / stick whose nodes follow the
    element chain (the Goland beam): consecutive nodes are its elements."""
    vis = {"nodes": np.asarray(nodes).tolist()}
    if fe is not None:
        el = getattr(fe, "elements", {}) or {}
        for key, out in (("quad4", "quads"), ("quads", "quads"), ("tri3", "tris"), ("tris", "tris"),
                         ("tet4", "tets"), ("edges", "edges"), ("beam2", "edges")):
            if key in el:
                vis[out] = np.asarray(el[key]).astype(int).tolist()
    if len(vis) == 1:
        if chain:                                       # beam / stick: the nodes are the element chain
            n = len(nodes)
            vis["edges"] = [[i, i + 1] for i in range(n - 1)]
        else:
            vis["vis_edges"] = "none"                   # no connectivity in the source: nothing is made up
    return vis


def _surface_tris(vis):
    """Boundary triangles of tets for display."""
    if "tets" in vis and "tris" not in vis:
        tets = np.asarray(vis["tets"])
        faces = np.vstack([tets[:, [0, 1, 2]], tets[:, [0, 1, 3]], tets[:, [0, 2, 3]], tets[:, [1, 2, 3]]])
        key = np.sort(faces, axis=1)
        _, inv, cnt = np.unique(key, axis=0, return_inverse=True, return_counts=True)
        vis["tris"] = faces[cnt[inv.ravel()] == 1].tolist()
        del vis["tets"]
    return vis


def _vis_from_mesh(mm):
    """Viewer connectivity from an FEMesh attached to a ModalModel (shell / solid)."""
    mesh = (getattr(getattr(mm, "fe", None), "elements", None) or {}).get("mesh")
    if mesh is None:
        return _vis_from_fe(None, mm.nodes)
    from ..structures.geometry_modal import surface_triangulation
    return {"nodes": mm.nodes.tolist(), "tris": np.asarray(surface_triangulation(mesh)).astype(int).tolist()}


def _dp_breaks(y, cols, tol):
    """Douglas-Peucker on the spanwise stations: indices where the piecewise-linear planform needs a kink
    so that every column (leading edge, trailing edge, z) stays within ``tol`` of it."""
    keep = {0, len(y) - 1}

    def rec(i, j):
        if j <= i + 1:
            return
        t = (y[i + 1:j] - y[i]) / max(y[j] - y[i], 1e-30)
        err = np.zeros(j - i - 1)
        for c in cols:
            err = np.maximum(err, np.abs(c[i + 1:j] - (c[i] + t * (c[j] - c[i]))))
        m = int(np.argmax(err))
        if err[m] > tol:
            keep.add(i + 1 + m)
            rec(i, i + 1 + m)
            rec(i + 1 + m, j)

    rec(0, len(y) - 1)
    return sorted(keep)


def planform_from_nodes(nodes, symmetry="none", nchord=None, nspan=None, max_stations=40):
    """Aero planform generated from structural nodes (wing-like models: span along y).

    The nodes are cut into spanwise stations; at each the leading edge (min x), trailing edge (max x) and the
    mid-plane z (median) are taken, and the station polyline is reduced to the fewest straight trapezoids that
    stay within 3 % of the mean chord (kinks at chord / sweep / dihedral breaks).  With ``symmetry``
    symmetric / antisymmetric and nodes on both sides of y = 0, the y >= 0 half is used (the solver adds the
    image).  Returns a list of :class:`Surface` (inboard to outboard) or None when the nodes have no span or
    no chordwise extent (a stick / beam model gives no planform: give surface1 ...).
    """
    from ..geometry import Surface
    X = np.asarray(nodes, float)
    if X.ndim != 2 or X.shape[0] < 2:
        return None
    y0, y1 = float(X[:, 1].min()), float(X[:, 1].max())
    if str(symmetry or "none") != "none" and y0 < -0.05 * (y1 - y0) and y1 > 0.05 * (y1 - y0):
        X = X[X[:, 1] >= -1e-9 * (y1 - y0)]
        y0 = 0.0
    if y1 - y0 <= 1e-9 or X.shape[0] < 2:
        return None
    ns = int(np.clip(len(np.unique(np.round((X[:, 1] - y0) / (y1 - y0) * 400))) - 1, 1, max_stations))
    ys = np.linspace(y0, y1, ns + 1)
    h = 0.5 * (y1 - y0) / ns
    le, te, zz = (np.full(ns + 1, np.nan) for _ in range(3))
    ok = np.zeros(ns + 1, bool)
    for i, yk in enumerate(ys):
        sel = X[np.abs(X[:, 1] - yk) <= h * (1 + 1e-9)]
        if len(sel):
            le[i], te[i], zz[i], ok[i] = sel[:, 0].min(), sel[:, 0].max(), np.median(sel[:, 2]), True
    if ok.sum() < 2:
        return None
    for c in (le, te, zz):                                  # empty stations: interpolate
        c[~ok] = np.interp(ys[~ok], ys[ok], c[ok])
    chord = te - le
    span = y1 - y0
    if float(np.max(chord)) <= 1e-3 * span:
        return None                                         # stick model: no chordwise extent
    chord = np.maximum(chord, 0.02 * float(np.max(chord)))
    te = le + chord
    brk = _dp_breaks(ys, (le, te, zz), 0.03 * float(np.mean(chord)))
    nc = _count(nchord, 8, "nchord")
    nsp = _count(nspan, 12, "nspan")
    out = []
    for a, b in zip(brk[:-1], brk[1:]):
        n = max(2, int(round(nsp * (ys[b] - ys[a]) / span))) if len(brk) > 2 else nsp
        out.append(Surface("wing" if len(brk) == 2 else f"wing{len(out) + 1}",
                           (float(le[a]), float(ys[a]), float(zz[a])), float(chord[a]),
                           (float(le[b]), float(ys[b]), float(zz[b])), float(chord[b]), nchord=nc, nspan=n))
    return out


def _auto_surfaces(nodes, v, vis=None, log=None):
    """Default lifting surface(s) for file-based structures.

    With shell connectivity (``vis`` quads / tris) a full-aircraft mesh is split into body, wing, tails and
    control surfaces (:func:`flaap.launcher.auto_aero.decompose`); a single part (a wing) or a mesh without
    elements falls back to the spanwise-station planform of all nodes.
    """
    # Modal analysis accepts arbitrary structures, including fuselage sticks and
    # trusses with no wing planform. Explicit surfaceN rows are handled later.
    if v.get("model") == "modal":
        return None
    if v.get("aero_deck"):                 # the CAERO1 panels of the deck replace any auto planform
        return None
    sym, nc, ns = v.get("symmetry", "none"), v.get("nchord"), v.get("nspan")
    if vis and any(len(vis.get(k, ()) or ()) for k in ("quads", "tris")):
        from .auto_aero import decompose
        try:
            surfs = decompose(nodes, vis, sym, nc, ns, log=log, kmax=float(v.get("kmax", 2.0) or 2.0),
                              bref=v.get("bref"))
        except Exception as e:  # noqa: BLE001 - never block a run on the heuristic
            (log or run_log)(f"  auto aero: part split failed ({e}); spanwise planform of all nodes used")
            surfs = None
        if surfs:
            return surfs
    return planform_from_nodes(nodes, sym, nc, ns)


def spline_subset_mask(modal, extra, max_nodes=600):
    """Boolean node mask of the planform-uniform subset used to spline a large FE model, or ``None`` when the
    model has at most ``max_nodes`` nodes (every node is used).  The one selection shared by the DLM surface
    spline (:func:`_spline_subset`) and the TSD mode functions (``runner._gaf_table``)."""
    n = modal.nodes.shape[0]
    leave = np.asarray(extra.get("spline_leave", ()), int)          # grids kept for a key, not for the spline
    if n <= max_nodes:
        return None if not leave.size else ~np.isin(np.arange(n), leave)
    from ..structures.geometry_modal import planform_nodes
    excl = extra.get("spline_exclude")
    out = excl if not leave.size else np.union1d(leave, np.asarray(() if excl is None else excl, int))
    mask = planform_nodes(modal.nodes, 24, 10, axes=(1, 0), exclude=out)
    if excl is not None and len(excl):
        mask[np.asarray(excl)[::max(1, len(excl) // 8)]] = True      # a few clamped nodes (u = 0)
    return mask


def _spline_subset(modal, extra, max_nodes=600):
    """Planform-uniform node subset for IPS/TPS splining of large FE models (O(n^3))."""
    mask = spline_subset_mask(modal, extra, max_nodes)
    if mask is None:
        return modal.nodes, modal.dof_vectors()
    return modal.nodes[mask], modal.shapes[mask].reshape(-1, modal.shapes.shape[2])


# ----------------------------------------------------------------- structures
from .import_spec import IMPORT_STRUCTURES, import_modal_data  # noqa: E402 - unv / nastran_pch / nastran_op2 / abaqus / modal_txt
_AUTO_SURFACE_STRUCTURES = ("nastran", "ansys", "openradioss", "openradioss_eig", "calculix", "gmsh", "geometry",
                            "stl") + IMPORT_STRUCTURES


def _check_mode_count(v, modal, n_noted, notes, note):
    """nmodes N given but the structure returned fewer modes (a result file with fewer modes, a coarse mesh):
    a FlaapWarning that ends up in results.txt, plus ``n_modes_returned`` (see runner.run).  The FE solvers
    already warned when they clipped the count themselves (``n_noted``)."""
    req = v.get("nmodes")
    got = getattr(modal, "nmodes", None)
    if req is None or got is None or len(notes) > n_noted:
        return
    if int(got) < int(req):
        from ..notices import warn
        warn(f"nmodes {int(req)} requested but structure {v.get('structure', 'goland')} provides only {int(got)} "
             f"modes (n_modes_returned = {int(got)}); the analysis uses those {int(got)}", stacklevel=2)
        note(int(req), int(got))


def build_structure(v: dict, base: Path, log=run_log):
    """Returns (modal, default_surfaces, default_bref, spline_kind, vis, extra).

    The structure is built in its own axes, then re-oriented by ``struct_mirror`` / ``struct_rotate`` /
    ``struct_translate`` (see :mod:`flaap.structures.transform`) into the aerodynamic frame.
    """
    from ..structures.transform import transform_from_values, transform_modal, transform_surface
    from ..structures.modal import MODE_COUNT_NOTES, note_mode_count
    n_noted = len(MODE_COUNT_NOTES)
    modal, surfs, bref0, spl, vis, extra = _build_structure_checked(v, base, log)
    if getattr(modal, "fe", None) is not None and "fe_model" not in extra:
        extra = dict(extra, fe_model=modal.fe)    # FE before transform / body axes drop modal.fe (flaap.loads_net)
    _check_mode_count(v, modal, n_noted, MODE_COUNT_NOTES, note_mode_count)
    modal = _apply_measured(modal, v, log)
    T = transform_from_values(v)
    if T.identity and v.get("aero_deck") and str(v.get("structure", "")).lower() == "nastran":
        from ..io.nastran_aero import acsid_transform     # rotated ACSID: structure into the deck's aero frame
        Ta = acsid_transform(_path(v, "aero_deck", base), float(v.get("length_scale", 1.0)))
        if Ta is not None:
            log("  aero_deck: ACSID rotated - the structure is expressed in the aero frame")
            T = Ta
    if T.identity:
        return modal, surfs, bref0, spl, vis, extra
    s = v.get("structure", "goland")
    if s == "demo_aircraft" or spl == "demo":
        raise ValueError("struct_mirror / struct_rotate / struct_translate do not apply to demo_aircraft "
                         "(free-flying model with its own aero)")
    if s == "legacy" and "surface1" not in v:
        raise ValueError("a legacy deck brings its own aero panels: give surface1 ... to re-orient it")
    modal = transform_modal(modal, T)
    vis = dict(vis)
    vis["nodes"] = modal.nodes.tolist()
    extra = dict(extra, transform=T)
    log(f"  structure transform: {T.describe()}")
    if surfs is not None and "surface1" not in v:
        if s in _AUTO_SURFACE_STRUCTURES:               # planform recomputed from the re-oriented nodes
            surfs = _auto_surfaces(modal.nodes, v, vis, log)
        else:                                           # preset planform follows the transform
            surfs = [transform_surface(sf, T) for sf in surfs]
    return modal, surfs, bref0, spl, vis, extra


_FILE_READERS = ("nastran", "ansys", "openradioss", "openradioss_eig", "calculix", "gmsh", "geometry", "stl",
                 "legacy") + IMPORT_STRUCTURES


def _build_structure_checked(v: dict, base: Path, log=run_log):
    """``_build_structure_raw`` for a structure read from a file: a failure of the reader becomes one
    :class:`~flaap.launcher.structure_probe.StructureReadError` in the wording of the preflight (``.key`` the field
    to change, ``.message``, ``.hint``), without a Python exception class name.  Other structures pass through."""
    s = v.get("structure", "goland")
    if s not in _FILE_READERS or "structure_file" not in v:
        return _build_structure_raw(v, base, log)
    from .structure_probe import StructureReadError, read_error
    try:
        return _build_structure_raw(v, base, log)
    except (StructureReadError, InputError):             # InputError: a setting (nmodes, ...) names its own field
        raise
    except (ValueError, KeyError, OSError, NotImplementedError, IndexError, UnicodeError) as exc:
        raise _at_second_file(v, base, read_error(s, _path(v, "structure_file", base), exc)) from exc
    except Exception as exc:                             # gmsh raises the bare class
        if type(exc) is not Exception:
            raise
        raise read_error(s, _path(v, "structure_file", base), exc) from exc


def _at_second_file(v: dict, base: Path, err):
    """``err`` with the field of the second input file (deck, frequency list) when the reader names that file."""
    first = _path(v, "structure_file", base).name
    for key in ("bulk_file", "frequency_file"):
        name = Path(str(v.get(key) or "")).name
        if name and name != first and f"{name}:" in err.message:
            err.key = key
            err.hint = words_spec.KEY_SYNTAX.get(key) or f"{key} <file of the same model as {first}>"
            full = str(_path(v, key, base))
            err.message = err.message.replace(full, name)
            err.args = (err.message,)
    return err


def preset_defaults(structure: str) -> dict:
    """What a built-in model forces or defaults to where that differs from the general defaults of the config.

    Keys are config keys: ``symmetry`` (forced, the key is not read), ``damping`` (modal damping ratio used when the
    key is 0 / absent), ``bref`` (reference semichord [m] used when the key is absent), ``nchord`` / ``nspan`` (aero
    boxes of the first lifting surface), ``nmodes`` (elastic modes when the key is absent).  Structures read from a
    file or generated from a mesh return ``{}`` (their values follow the file / the mesh).  The values are read from
    the model modules, so they cannot drift from the built case (``tests/test_solver_small4.py`` compares them)."""
    s = str(structure or "goland").lower()
    if s in ("goland", "goland_ctrl"):
        from ..models.goland import CHORD
        return {"bref": CHORD / 2, "nchord": 6, "nspan": 12, "nmodes": 4}
    if s == "beam":
        return {"nchord": 6, "nspan": 12, "nmodes": 4}
    if s == "agard445":
        from ..models.agard445 import B_REF
        return {"bref": B_REF, "nchord": 8, "nspan": 10, "nmodes": 4}
    if s == "plate":
        return {"nchord": 8, "nspan": 12, "nmodes": 4}
    if s == "demo_aircraft":
        from ..models.demo_aircraft import demo_surfaces
        from ..models.goland import CHORD
        w = demo_surfaces()[0]
        return {"symmetry": "symmetric", "damping": 0.02, "bref": CHORD / 2, "nchord": w.nchord, "nspan": w.nspan,
                "nmodes": 4}
    return {}


# structures whose modes are read from a solver result file: without nmodes every mode in the file is used
FILE_MODE_STRUCTURES = ("nastran", "ansys", "calculix", "openradioss_eig", "legacy") + IMPORT_STRUCTURES


def _build_structure_raw(v: dict, base: Path, log=run_log):
    s = v.get("structure", "goland")
    if v.get("nmodes") is not None:
        nm = int(v["nmodes"])
    else:
        nm = None if s in FILE_MODE_STRUCTURES else 4
    zeta = float(v.get("damping", 0.0))
    nchord, nspan = v.get("nchord"), v.get("nspan")
    extra = {}
    if s in ("goland", "goland_ctrl"):
        from ..models.goland import CHORD, goland_modal, goland_surface
        sweep = float(v.get("beam_sweep", 0.0))
        if not abs(sweep) < 80.0:
            raise InputError(f"{words_spec.label('beam_sweep')} is {sweep:g} deg; give a sweep between -80 and 80 deg.",
                             field_name="beam_sweep", hint="beam_sweep 20")
        mm = goland_modal(nm, nelem=int(v.get("nelem", 20)), damping=zeta, sweep_deg=sweep)
        surf = goland_surface(_count(nchord, 6, "nchord"), _count(nspan, 12, "nspan"), sweep_deg=sweep)
        if sweep:
            log(f"  Goland beam swept {sweep:g} deg (elastic axis and planform sheared, streamwise chord kept)")
        if s == "goland_ctrl":
            from ..geometry import ControlSurface
            surf.control_surfaces.append(ControlSurface("aileron", 0.8, (0.6, 1.0)))
        mm.labels = mm.labels or [f"mode {i + 1}" for i in range(mm.omega.size)]
        return mm, [surf], CHORD / 2, "beam", _vis_from_fe(None, mm.nodes, chain=True), extra
    if s == "beam":
        from ..models.uniform_beam import beam_modal, beam_surface
        from . import words_spec as W
        need = ("beam_span", "beam_chord", "beam_ei", "beam_gj", "beam_mass", "beam_inertia", "beam_ea")
        miss = [k for k in need if v.get(k) is None]
        if miss:
            raise InputError(f"{W.label('structure')} 'beam' needs {', '.join(W.label(k).lower() for k in miss)}.",
                             field_name=miss[0], hint=f"{miss[0]} 1.0" + (f"   # also needed: {', '.join(miss[1:])}"
                                                                          if miss[1:] else ""))
        sweep = float(v.get("beam_sweep", 0.0))
        if not abs(sweep) < 80.0:
            raise InputError(f"{words_spec.label('beam_sweep')} is {sweep:g} deg; give a sweep between -80 and 80 deg.",
                             field_name="beam_sweep", hint="beam_sweep 20")
        span, chord = float(v["beam_span"]), float(v["beam_chord"])
        cg = None if v.get("beam_cg") is None else float(v["beam_cg"])
        mm = beam_modal(nm, span, chord, float(v["beam_ei"]), float(v["beam_gj"]), float(v["beam_mass"]),
                        float(v["beam_inertia"]), float(v["beam_ea"]), cg, nelem=_count(v.get("nelem"), 20, "nelem"),
                        damping=zeta, sweep_deg=sweep)
        surf = beam_surface(span, chord, _count(nchord, 6, "nchord"), _count(nspan, 12, "nspan"), sweep_deg=sweep)
        if sweep:
            log(f"  beam swept {sweep:g} deg (elastic axis and planform sheared, streamwise chord kept)")
        mm.labels = mm.labels or [f"mode {i + 1}" for i in range(mm.omega.size)]
        return mm, [surf], chord / 2, "beam", _vis_from_fe(None, mm.nodes, chain=True), extra
    if s == "agard445":
        from ..models.agard445 import B_REF, EXPERIMENT_FREQ_HZ, agard445_modal, agard445_surface
        mm = agard445_modal(nm)
        if v.get("experimental_frequencies", False):
            n = min(4, nm)
            mm.omega[:n] = 2 * np.pi * EXPERIMENT_FREQ_HZ[:n]
        mm.damping[:] = zeta
        return mm, [agard445_surface(_count(nchord, 8, "nchord"), _count(nspan, 10, "nspan"))], B_REF, "ips", \
            _vis_from_fe(mm.fe, mm.nodes), extra
    if s == "plate":
        from ..geometry import Surface
        from ..structures.plate import build_plate_model, plate_mesh_trapezoid
        rle = v.get("plate_root_le", [0.0, 0.0, 0.0])
        tle = v.get("plate_tip_le", [0.2, 1.0, 0.0])
        rc = float(v.get("plate_root_chord", 0.5))
        tc = float(v.get("plate_tip_chord", 0.3))
        _zr = float(rle[2]) if len(rle) > 2 else 0.0
        _zt = float(tle[2]) if len(tle) > 2 else 0.0
        if abs(_zr - _zt) > 1e-6 * max(abs(float(tle[1]) - float(rle[1])), rc, tc):
            from .diagnostics import BuildConsequence
            raise BuildConsequence(
                f"The plate is not built: the two leading-edge corners have different heights (z = {_zr:g} and "
                f"{_zt:g}). The flat plate cannot carry a dihedral; fix the corner heights named by the "
                "diagnostic CFG-PLATE-001.", caused_by="CFG-PLATE-001", field="plate_tip_le",
                hint="plate_tip_le 0.35, 1.0, 0.0   # same z as plate_root_le")
        pnc, pns = _count(v.get("plate_nchord"), 8, "plate_nchord"), _count(v.get("plate_nspan"), 12, "plate_nspan")
        nodes, quads = plate_mesh_trapezoid(rle, rc, tle, tc, pnc, pns)
        mat, (E, nu, rho) = _material(v)
        sup = None
        if v.get("plate_supports") not in (None, "none"):   # edge supports replace clamp / clamp_range / clamp_spring
            from ..structures.plate import parse_edge_supports, trapezoid_edges
            try:
                kinds = parse_edge_supports(v["plate_supports"])
            except ValueError as exc:
                raise InputError(f"{words_spec.label('plate_supports')}: {exc}.", field_name="plate_supports",
                                 hint="plate_supports all, simple") from None
            edges = trapezoid_edges(pnc, pns)
            sup = [(edges[e], k) for e, k in kinds.items()]
            log("  plate edge supports: " + ", ".join(f"{e} {k}" for e, k in kinds.items()))
            v = {k: x for k, x in v.items() if k not in ("clamp_range", "clamp_spring")}
            v["clamp"] = "none"
        cl = _clamp(v)
        if cl is not None and cl[0] == "z":
            raise InputError(f"{words_spec.label('clamp')} on the z axis is not possible: the flat plate lies in a "
                             "plane of constant z. Clamp the plate along x or y.", field_name="clamp",
                             hint="clamp y, 0.0")
        cr = v.get("clamp_range")
        if isinstance(cr, str):
            cr = [float(p) for p in cr.replace(",", " ").split() if p]
        fe = build_plate_model(nodes, quads, float(v.get("thickness", 0.002)), mat,
                               clamp_y=None if cl is None else cl[1], name="plate",
                               clamp_axis="y" if cl is None else cl[0],
                               clamp_range=None if (cl is None or not cr) else (cr[0], cr[1]),
                               clamp_spring=None if (cl is None or v.get("clamp_spring") in (None, "none"))
                               else float(v["clamp_spring"]), supports=sup)
        mm = fe.modes(nm, name="plate", damping=zeta)
        mm.labels = [f"mode {i + 1}" for i in range(mm.omega.size)]
        r3 = list(rle) + [0.0] * (3 - len(rle))
        t3 = list(tle) + [0.0] * (3 - len(tle))
        surf = Surface("plate", tuple(r3), rc, tuple(t3), tc, nchord=_count(nchord, 8, "nchord"), nspan=_count(nspan, 12, "nspan"))
        extra["material"] = {"E": E, "nu": nu, "rho": rho}
        return mm, [surf], None, "ips", _vis_from_fe(fe, nodes), extra       # bref: MAC / 2 (build_case)
    if s == "demo_aircraft":
        from ..models.demo_aircraft import demo_aircraft
        ac, mesh, modes = demo_aircraft(nm, damping=zeta if zeta > 0 else 0.02)
        extra["demo"] = (mesh, modes)
        vis = _vis_from_fe(None, ac.nodes)
        return ac, None, 0.9144, "demo", vis, extra
    if s == "legacy":
        from ..io.legacy import read_case
        case = read_case(str(_path(v, "structure_file", base)))
        mm = case.modal(float(v.get("length_scale", 1.0)), nm)
        mm.damping[:] = zeta
        extra["legacy_case"] = case
        return mm, None, None, "legacy", _vis_from_fe(None, mm.nodes), extra
    if s == "nastran" and nastran_fe_deck(v, base):           # bulk / run deck: modes solved here
        from ..io.nastran_fe import fe_modal_model
        from .node_rules import named_grids
        from .trim_ext_spec import element_labels
        mm, fe = fe_modal_model(str(_path(v, "structure_file", base)), nmodes=nm,
                                length_scale=float(v.get("length_scale", 1.0)),
                                mass_scale=float(v.get("mass_scale", 1.0)),
                                rigid=bool(v.get("rigid_modes", False)), log=log,
                                unsupported=str(v.get("unsupported_cards", "error")),
                                laminate_shear=str(v.get("nastran_laminate_shear", "energy")),
                                corner_thickness=str(v.get("nastran_corner_thickness", "mean")),
                                recover_all=bool(v.get("grid_force_balance", False)),
                                stress=bool(v.get("element_stress", False)) or bool(element_labels(v)),
                                rigid_axes=len(_declared_axes(v)) or None, factors=fe_factors(v),
                                dampers=str(v.get("nastran_dampers", "include")) != "ignore",
                                reduction=str(v.get("nastran_reduction", "none")),
                                spc=None if v.get("spc_set") is None else int(v["spc_set"]),
                                grids=named_grids(v, lambda k: _path(v, k, base)))
        mm.damping[:] = zeta
        extra["nastran_fe"] = fe
        extra["structure_summary"] = {k: fe.info[k] for k in ("skipped_cards", "laminate_shear", "n_modes_requested",
                                                              "n_modes_returned") if k in fe.info}
        if fe.info.get("dampers"):                                # deck dampers -> modal B_hh (results.txt)
            extra["structure_summary"]["deck_dampers"] = (", ".join(f"{k} x{c}" for k, c in fe.info["dampers"].items())
                                                          + ("" if mm.viscous is not None else " (ignored)"))
        vis = {"nodes": mm.nodes.tolist(), **mm.elements}
        if fe.info["named_grids"]:
            leave = np.isin(mm.node_ids, fe.info["named_grids"])
            extra["spline_leave"] = np.where(leave)[0]
            log(f"  nastran FE: {int(leave.sum())} grid(s) off the elements kept because the case names them")
        return mm, _auto_surfaces(mm.nodes, v, vis, log), None, "ips", vis, extra
    if s == "nastran":
        from ..io.nastran import read_f06_modal
        bulk = _path(v, "bulk_file", base) if "bulk_file" in v else None
        f06_kw = dict(nmodes=nm, length_scale=float(v.get("length_scale", 1.0)),
                      mass_scale=float(v.get("mass_scale", 1.0)), rigid=bool(v.get("rigid_modes", False)),
                      subcase=int(v["subcase"]) if v.get("subcase") is not None else None, log=log)
        try:
            mm = read_f06_modal(str(_path(v, "structure_file", base)), None if bulk is None else str(bulk), **f06_kw)
        except ValueError as exc:
            # no bulk_file and no GRIDs in / next to the .f06: the aero deck (a SOL 145 / 146 run deck of the
            # same FE model) holds them
            if bulk is not None or not v.get("aero_deck") or "no grid coordinates" not in str(exc):
                raise
            log("  nastran: GRID coordinates taken from aero_deck (no bulk_file, the .f06 has no GRIDs)")
            mm = read_f06_modal(str(_path(v, "structure_file", base)), str(_path(v, "aero_deck", base)), **f06_kw)
        mm.damping[:] = zeta
        mm = import_modal_data(v, base, mm, extra, log)
        vis = {"nodes": mm.nodes.tolist(), **getattr(mm, "elements", {})}   # CQUAD4 / CTRIA3 / CBAR ... for viewers
        return mm, _auto_surfaces(mm.nodes, v, vis, log), None, "ips", vis, extra
    if s in IMPORT_STRUCTURES:                               # unv / nastran_pch / nastran_op2 / abaqus / modal_txt
        from .import_spec import build_import
        mm, vis = build_import(s, v, base, nm, log)
        mm.damping[:] = zeta
        mm = import_modal_data(v, base, mm, extra, log)
        return mm, _auto_surfaces(mm.nodes, v, vis, log), None, "ips", vis, extra
    if s == "ansys":
        from ..io.ansys import read_ansys_modal
        kw = {}
        if "bulk_file" in v:                                 # .cdb / NLIST node file
            kw["nodes"] = str(_path(v, "bulk_file", base))
        mm = read_ansys_modal(str(_path(v, "structure_file", base)), nmodes=nm,
                              length_scale=float(v.get("length_scale", 1.0)),
                              mass_scale=float(v.get("mass_scale", 1.0)), **kw)
        mm.damping[:] = zeta
        return mm, _auto_surfaces(mm.nodes, v), None, "ips", _vis_from_fe(None, mm.nodes), extra
    if s == "openradioss":
        from ..io.openradioss import radioss_modal
        mm = radioss_modal(str(_path(v, "structure_file", base)), nmodes=nm, damping=zeta)   # SI (/BEGIN units)
        vis = _vis_from_mesh(mm)
        return mm, _auto_surfaces(mm.nodes, v, vis, log), None, "ips", vis, extra
    if s == "openradioss_eig":                               # Radioss /EIG modes (anim_to_vtk files)
        from ..io.openradioss_results import read_radioss_eigen
        opt = {k: str(_path(v, k, base)) for k in ("mode_files", "bulk_file", "frequency_file") if k in v}
        units = v.get("radioss_units")
        mm = read_radioss_eigen(str(_path(v, "structure_file", base)), vtk_files=opt.get("mode_files"),
                                deck=opt.get("bulk_file"), listing=opt.get("frequency_file"), nmodes=nm,
                                units=None if units is None else tuple(str(u) for u in units), damping=zeta)
        # SI already (deck /BEGIN units or radioss_units); length_scale / mass_scale are rejected in preflight
        vis = _vis_from_mesh(mm)
        return mm, _auto_surfaces(mm.nodes, v, vis, log), None, "ips", vis, extra
    if s == "calculix":                                      # CalculiX *FREQUENCY .frd (+ .dat)
        from ..io.calculix import deck_surface, frd_surface, read_calculix_inp, read_calculix_modal, read_frd
        path = str(_path(v, "structure_file", base))
        frd = read_frd(path)
        ff = str(_path(v, "frequency_file", base)) if "frequency_file" in v else None
        deck = read_calculix_inp(str(_path(v, "bulk_file", base))) if v.get("bulk_file") else None
        mm = read_calculix_modal(path, nmodes=nm, frequency_file=ff, frd=frd, deck=deck,
                                 length_scale=float(v.get("length_scale", 1.0)),
                                 mass_scale=float(v.get("mass_scale", 1.0)), damping=zeta)
        vis = {"nodes": mm.nodes.tolist()}
        surf = deck_surface(deck, mm.node_ids) if deck is not None else None
        if surf is not None and (len(surf["quads"]) or len(surf["tris"])):
            if len(surf["quads"]):
                vis["quads"] = surf["quads"].tolist()
            if len(surf["tris"]):
                vis["tris"] = surf["tris"].tolist()
        else:
            surf = frd_surface(frd, mm.node_ids)
            if len(surf["tris"]):
                vis["tris"] = surf["tris"].tolist()
        if len(surf["edges"]):
            vis["edges"] = surf["edges"].tolist()
        if len(vis) == 1:
            vis["vis_edges"] = "none"                    # no element connectivity in the deck / frd
        if deck is not None:
            cl = set(deck["clamped"])
            if cl:
                extra["spline_exclude"] = np.array([i for i, k in enumerate(mm.node_ids) if int(k) in cl], int)
            log(f"  calculix deck: {len(deck['nodes'])} nodes, {len(deck['elements'])} elements, "
                f"{len(cl)} clamped nodes (*BOUNDARY DOF 1-3 = 0); modal model on {mm.nodes.shape[0]} deck nodes")
        return mm, _auto_surfaces(mm.nodes, v, vis, log), None, "ips", vis, extra
    if s == "gmsh":                                          # gmsh .geo / .msh / CAD -> FE mesh
        from ..structures.fem import Material
        from ..structures.gmsh_mesher import gmsh_modal
        _, (E, nu, rho) = _material(v)
        cg = v.get("clamp_group")
        cg = None if cg in (None, "none") else ([str(c) for c in cg] if isinstance(cg, list) else [str(cg)])
        cl = None if cg else _clamp(v)
        gt = v.get("group_thickness")
        gt = gt if isinstance(gt, list) or gt is None else [gt]
        if v.get("mesh_save"):           # gmsh does not create folders: make the target folder of the .msh
            _path(v, "mesh_save", base).parent.mkdir(parents=True, exist_ok=True)
        res = gmsh_modal(str(_path(v, "structure_file", base)), nm,
                         material=Material(E, nu, rho, v.get("material", "custom")),
                         thickness=float(v.get("thickness", 0.002)),
                         group_thickness={str(a): float(b) for a, b in zip(gt[0::2], gt[1::2])} if gt else None,
                         clamp=None if cl is None else dict(below=cl), clamp_group=cg,
                         length_scale=float(v.get("length_scale", 1.0)), damping=zeta,
                         size=v.get("mesh_size"), order=v.get("mesh_order"), recombine=v.get("recombine"),
                         dim=v.get("mesh_dim"), algorithm=v.get("mesh_algorithm"),
                         save=str(_path(v, "mesh_save", base)) if v.get("mesh_save") else None)
        mm = res.modal
        mm.labels = [f"mode {i + 1}" for i in range(mm.omega.size)]
        gm = res.info.pop("gmsh_mesh")
        extra["material"] = {"E": E, "nu": nu, "rho": rho}
        extra["fe_info"] = {k: (float(x) if isinstance(x, (int, float, np.floating)) else x)
                            for k, x in res.info.items()}
        extra["spline_exclude"] = res.clamped
        log(f"  gmsh FE: {gm.info['nodes']} nodes, {gm.info['elements']} {gm.info['kinds']} elements "
            f"({'meshed' if gm.info.get('generated') else 'read'}), groups {sorted(gm.groups)}, "
            f"{res.info['clamped_nodes']} clamped, mass {res.info['mass']:.4g} kg")
        vis = {"nodes": mm.nodes.tolist(), "tris": np.asarray(res.surface).astype(int).tolist()}
        return mm, _auto_surfaces(mm.nodes, v, vis, log), None, "ips", vis, extra
    if s in ("geometry", "stl"):
        from ..structures.fem import Material
        from ..structures.geometry_modal import geometry_modal
        _, (E, nu, rho) = _material(v)
        cl = _clamp(v)
        kind = v.get("fe_type", "shell")
        res = geometry_modal(str(_path(v, "structure_file", base)), nm, kind=kind,
                             element=v.get("element", "tet10"), size=v.get("mesh_size"),
                             thickness=float(v.get("thickness", 0.002)) if kind == "shell" else None,
                             material=Material(E, nu, rho, v.get("material", "custom")),
                             clamp=None if cl is None else dict(below=cl),
                             length_scale=float(v.get("length_scale", 1.0)), damping=zeta)
        mm = res.modal
        mm.labels = [f"mode {i + 1}" for i in range(mm.omega.size)]
        extra["material"] = {"E": E, "nu": nu, "rho": rho}
        extra["fe_info"] = {k: (float(x) if isinstance(x, (int, float, np.floating)) else x)
                            for k, x in res.info.items()}
        extra["spline_exclude"] = res.clamped
        log(f"  geometry FE: {res.info['nodes']} nodes, {res.info['elements']} {res.info['kinds']} elements, "
            f"mass {res.info['mass']:.4g} kg")
        vis = {"nodes": mm.nodes.tolist(), "tris": np.asarray(res.surface).astype(int).tolist()}
        return mm, _auto_surfaces(mm.nodes, v, vis, log), None, "ips", vis, extra
    raise InputError(f"{words_spec.label('structure')} '{s}' is not known.", field_name="structure",
                     hint="structure goland   # run --describe to list the structures")


def panel_node_mask(sf, nodes: np.ndarray, tol_frac: float = 0.15, margin: float = 0.02):
    """Structural nodes lying on a lifting-surface panel.

    A node belongs to the panel if its projection falls inside the planform (extended by ``margin`` of
    the span / local chord) and it is at most ``tol_frac`` of the mean chord away from the panel plane
    (the plane of a vertical or canted surface is handled through the panel's own axes).
    Returns ``(mask, s, x)``: boolean (Nn,), in-plane spanwise coordinate and chordwise x of all nodes.
    """
    r, t = np.asarray(sf.root_le, float), np.asarray(sf.tip_le, float)
    d = t - r
    span = float(np.hypot(d[1], d[2]))
    es = np.array([0.0, d[1], d[2]]) / span
    nrm = np.array([0.0, -es[2], es[1]])                    # (0, -sin g, cos g)
    P = np.asarray(nodes, float) - r
    s, n = P @ es, P @ nrm
    eta = s / span
    xle = r[0] + eta * (t[0] - r[0])
    ch = sf.root_chord + eta * (sf.tip_chord - sf.root_chord)
    x = np.asarray(nodes, float)[:, 0]
    mean_chord = 0.5 * (sf.root_chord + sf.tip_chord)
    mask = ((eta >= -margin) & (eta <= 1 + margin) & (x >= xle - margin * ch) & (x <= xle + ch * (1 + margin))
            & (np.abs(n) <= tol_frac * mean_chord))
    return mask, s, x


def spline_set_id(name: str):
    """CAERO id of the ``spline_bulk`` set a surface uses, from its name: the digits after the last ``_``
    (``bl15_78001`` -> 78001, the explicit form) or, for a name without ``_``, its trailing digits
    (``caero1001`` / ``1001`` -> 1001).  None when there is none."""
    import re
    s = str(name or "")
    if "_" in s:
        last = s.rsplit("_", 1)[1]
        return int(last) if last.isdigit() else None
    m = re.search(r"(\d+)$", s)
    return int(m.group(1)) if m else None


def _row_names(v: dict, kind: str):
    import re
    rx = re.compile(rf"^{kind}(\d+)$")
    return sorted((k for k in v if isinstance(k, str) and rx.match(k)), key=lambda k: int(rx.match(k).group(1)))


def _match_surfaces(pattern: str, names) -> list:
    from fnmatch import fnmatchcase
    p = str(pattern)
    return [n for n in names if (n == p or (any(c in p for c in "*?[") and fnmatchcase(n, p)))]


def surface_attachments(v: dict, surfaces) -> dict:
    """``attachN grid, surface [, surface ...]`` -> {surface name: (grid token, key)}: those surfaces move rigidly
    with one structural grid (ZAERO ATTACH; fins of a store or missile).  Surface names may use ``*`` / ``?``.
    Grid ``none``: the surface is at rest (a fixed root fairing, a tunnel wall piece); its token is None.
    A carry-through piece that ``body_carry`` added to such a surface moves with it."""
    names = [sf.name for sf in surfaces]
    out = {}
    for k in _row_names(v, "attach"):
        f = v[k] if isinstance(v[k], list) else [v[k]]
        if len(f) < 2:
            raise InputError(f"{words_spec.label(k)}: give the structural grid and at least one surface name.",
                             field_name=k, hint=f"{k} 30007, fin1, fin2")
        for pat in f[1:]:
            hit = _match_surfaces(pat, names)
            if not hit:
                raise InputError(f"{words_spec.label(k)}: there is no surface named {pat}.", field_name=k,
                                 hint=f"{k} {f[0]}, <surface name>")
            for n in hit:
                out[n] = (None if str(f[0]).strip().lower() == "none" else f[0], k)
    for sf in surfaces:
        parent = getattr(sf, "carry_of", None)
        if parent in out and sf.name not in out:
            out[sf.name] = out[parent]
    return out


def splined_boxes(mesh, v: dict):
    """Mask of the boxes that a spline moves: all but those of the ``attachN`` surfaces; None when there are none."""
    surfs = getattr(mesh, "surfaces", None) or []
    if getattr(mesh, "surface_id", None) is None or not any(True for _ in _row_names(v, "attach")):
        return None
    att = surface_attachments(v, surfs)
    if not att:
        return None
    return ~np.isin(mesh.surface_id, [k for k, sf in enumerate(surfs) if sf.name in att])


def spline_axes(v: dict, names) -> dict:
    """``spline_axisN surface, ax, ay, az`` -> {surface name: unit axis}: a beam spline along that axis (ZAERO
    SPLINE2 with its CID: a chordwise launcher rail) instead of the plate spline of the surface."""
    out = {}
    for k in _row_names(v, "spline_axis"):
        f = v[k] if isinstance(v[k], list) else [v[k]]
        try:
            a = np.array([float(x) for x in f[1:4]], float)
        except (TypeError, ValueError):
            a = np.zeros(0)
        if a.size != 3 or not np.linalg.norm(a) > 0:
            raise InputError(f"{words_spec.label(k)}: give the surface name and the axis x, y, z.", field_name=k,
                             hint=f"{k} rail, 1, 0, 0")
        hit = _match_surfaces(f[0], names)
        if not hit:
            raise InputError(f"{words_spec.label(k)}: there is no surface named {f[0]}.", field_name=k,
                             hint=f"{k} <surface name>, 1, 0, 0")
        for n in hit:
            out[n] = a / np.linalg.norm(a)
    return out


def _surface_centre(sf) -> np.ndarray:
    r, t = np.asarray(sf.root_le, float), np.asarray(sf.tip_le, float)
    return 0.5 * (r + t) + np.array([0.25 * (sf.root_chord + sf.tip_chord), 0.0, 0.0])


def _rigid_rows(H, rows, mesh, modal, j):
    """Boxes ``rows`` move rigidly with structural node ``j``: h = n.(t + theta x (P - X_j)) at the control /
    force points, dh/dx = n.(theta x e_x) (ZAERO ATTACH)."""
    hc, hx, hf = H
    sh = np.asarray(modal.shapes, float)
    nm = min(sh.shape[2], hc.shape[1])
    t, th = sh[j, 0:3, :nm], sh[j, 3:6, :nm]                         # (3, nm)
    n = mesh.normal[rows]
    X = np.asarray(modal.nodes, float)[j]
    for P, A in ((mesh.colloc[rows], hc), (mesh.force_point[rows], hf)):
        u = t.T[None] + np.cross(th.T[None], (P - X)[:, None, :])     # (nb, nm, 3)
        A[rows, :nm] = np.einsum("bmi,bi->bm", u, n)
    dudx = np.cross(th.T, np.array([1.0, 0.0, 0.0]))                  # (nm, 3)
    hx[rows, :nm] = n @ dudx.T


def _axis_spline(mesh, nodes, box_mask, axis, rotations, label):
    from ..structures.spline import line_beam_spline
    if rotations is False:
        raise InputError(f"{label}: a beam spline along a given axis needs mode shapes with rotations (rx, ry, rz); "
                         "the modes carry translations only.", field_name="spline_axis1",
                         hint="Delete the spline axis row (a plate spline is then used) or give modes with rotations.")
    try:
        return line_beam_spline(mesh, nodes, box_mask, axis=tuple(float(c) for c in axis))
    except ValueError as exc:
        raise InputError(f"{label}: {exc}", field_name="spline_axis1") from None


def _attach_overwrite(md, mesh, modal, v: dict, log=run_log):
    """attachN on a global / volume / beam spline plan: the boxes of those surfaces are replaced by the rigid
    motion of the grid (the surface-scope plan does this per surface)."""
    if not hasattr(mesh, "surface_id") or not getattr(mesh, "surfaces", None) or not hasattr(modal, "shapes"):
        return md
    att = surface_attachments(v, mesh.surfaces)
    if not att:
        return md
    ids = getattr(modal, "node_ids", None)
    for k, sf in enumerate(mesh.surfaces):
        if sf.name not in att:
            continue
        bm = mesh.surface_id == k
        if att[sf.name][0] is None:
            for a in (md.h_c, md.hx_c, md.h_f):
                a[bm] = 0.0
            log(f"  {att[sf.name][1]}: surface {sf.name} ({int(bm.sum())} boxes) is at rest")
            continue
        j = _attach_node(att[sf.name][0], modal.nodes, ids, _surface_centre(sf), att[sf.name][1])
        _rigid_rows((md.h_c, md.hx_c, md.h_f), bm, mesh, modal, j)
        log(f"  {att[sf.name][1]}: surface {sf.name} ({int(bm.sum())} boxes) moves rigidly with structural grid "
            f"{int(ids[j]) if ids is not None else j + 1}")
    return md


def _surface_scope_modes(mesh, modal, kind: str, v: dict, names, log=run_log, sets=None, extra=None):
    """GAF input modes with one spline per lifting surface (Nastran SPLINE4-per-CAERO style).

    Each surface is splined only on the structural nodes that lie on its own panel (``panel_node_mask``),
    thinned to a planform-uniform subset of at most ``spline_nodes`` nodes, so canted / vertical surfaces
    (winglets, V-tail, fins) use their own plane and no node of another panel pollutes the fit.
    ``sets`` ({CAERO1 id: grid ids}, from ``spline_bulk``) replaces that selection for every surface whose
    name ends in a CAERO1 id (:func:`spline_set_id`: ``wing_1001``, ``caero1001``, ``1001``): exactly the SET1 grids
    of the Nastran spline are used (>= 3); when the deck splits the panel into several spline / ATTACH regions
    (:class:`flaap.io.nastran.SplineSets`) and the surface has the panel's box counts, each region gets its own
    spline or rigid motion.  ``attachN`` surfaces move rigidly with their grid; ``spline_axisN`` surfaces get a
    beam spline along the axis; a ``body_carry`` surface without nodes of its own uses its wing's spline nodes.
    """
    import re
    ids = getattr(modal, "node_ids", None)
    pos = {} if ids is None else {int(g): i for i, g in enumerate(ids)}
    from ..aero.gaf import AeroModes
    from ..structures.geometry_modal import planform_nodes
    tol = float(v.get("spline_tol", 0.15))
    cap = int(v.get("spline_nodes", 250))
    shapes = modal.shapes                                    # (Nn, 6, nm)
    N, nm = mesh.n, shapes.shape[2]
    hc, hx, hf = (np.zeros((N, nm)) for _ in range(3))
    mesh.spline_nodes = {}                                   # surface index -> structural nodes of its spline
    attach = surface_attachments(v, mesh.surfaces)
    axes = spline_axes(v, [sf.name for sf in mesh.surfaces])
    rot = None if extra is None else extra.get("spline_rotations")

    def set_rows(grids, what):
        if not pos:
            raise InputError(f"The {words_spec.label('spline_bulk')} needs a structure with grid ids (Structure model: "
                             "Nastran).", field_name="spline_bulk", hint="structure nastran")
        sel = [pos[int(g)] for g in grids if int(g) in pos]
        if len(sel) < 3:
            raise InputError(
                f"Only {len(sel)} grids of the spline set of {what} are in the modal model; the spline needs at least "
                f"3 (not on one line). Check the spline set in the Nastran deck ({words_spec.label('spline_bulk')}).",
                field_name="spline_bulk")
        return np.asarray(sel, int)

    def fit(sel, box_mask, label):
        if label.split("/")[0] in axes:
            sp = _axis_spline(mesh, modal.nodes[sel], box_mask, axes[label.split("/")[0]], rot, label)
        else:
            sp = _plate_spline(mesh, modal.nodes[sel], kind, extra, log, box_mask, label)
        c, xx, f = sp.modal(shapes[sel])
        hc[box_mask], hx[box_mask], hf[box_mask] = c[box_mask], xx[box_mask], f[box_mask]

    for k, sf in enumerate(mesh.surfaces):
        bm = mesh.surface_id == k
        if getattr(sf, "body_at_rest", False):               # carry-through inside a body at rest: no motion
            log(f"  spline[{sf.name}]: {int(bm.sum())} boxes at rest with their body")
            continue
        if sf.name in attach and attach[sf.name][0] is None:
            log(f"  spline[{sf.name}]: {int(bm.sum())} boxes at rest ({attach[sf.name][1]})")
            continue
        if sf.name in attach:                                # rigid with one grid (attachN, ZAERO ATTACH)
            j = _attach_node(attach[sf.name][0], modal.nodes, ids, _surface_centre(sf), attach[sf.name][1])
            _rigid_rows((hc, hx, hf), bm, mesh, modal, j)
            mesh.spline_nodes[k] = np.array([j], int)
            log(f"  spline[{sf.name}]: {int(bm.sum())} boxes move rigidly with structural grid "
                f"{int(ids[j]) if ids is not None else j + 1} ({attach[sf.name][1]})")
            continue
        mask, s, x = panel_node_mask(sf, modal.nodes, tol)
        if extra is not None and len(extra.get("spline_leave", ())):
            mask[extra["spline_leave"]] = False
        idx = np.where(mask)[0]
        own = getattr(sf, "struct_nodes", None)               # auto aero: the nodes of the part itself
        if own is not None and len(own) >= 4:
            idx = np.unique(np.asarray(own, int))
        parent = getattr(sf, "carry_of", None)                # body_carry: the carry-through part of a wing
        if parent is not None and idx.size < 4:
            kp = [i for i, o in enumerate(mesh.surfaces) if o.name == parent and i in mesh.spline_nodes]
            if kp:
                idx = np.union1d(idx, mesh.spline_nodes[kp[0]])
        sid = spline_set_id(sf.name) if sets else None
        if sets and sid is not None and sid in sets:
            pcs = (getattr(sets, "pieces", None) or {}).get(sid) or []
            lay = (getattr(sets, "layout", None) or {}).get(sid)
            split = len(pcs) > 1 or any(p["boxes"] is not None or p["kind"] == "attach" for p in pcs)
            if split and lay is not None and tuple(lay) == (sf.nspan, sf.nchord):
                rows = np.where(bm)[0]
                loc = np.arange(rows.size)
                strip, chord = loc // sf.nchord, loc % sf.nchord
                done = np.zeros(N, bool)
                used = []
                for p in pcs:
                    pm = np.zeros(N, bool)
                    if p["boxes"] is None:
                        pm[rows] = True
                    else:
                        want = {(int(a), int(b)) for a, b in p["boxes"]}
                        pm[rows[[(int(a), int(b)) in want for a, b in zip(strip, chord)]]] = True
                    pm &= ~done
                    if not pm.any():
                        continue
                    if p["kind"] == "attach":
                        j = _attach_node(p["grid"], modal.nodes, ids, _surface_centre(sf), "spline_bulk")
                        _rigid_rows((hc, hx, hf), pm, mesh, modal, j)
                        used.append(np.array([j]))
                        log(f"  spline[{sf.name}]: {int(pm.sum())} boxes move rigidly with grid {p['grid']} "
                            f"(ATTACH {p['eid']} of the {words_spec.label('spline_bulk')})")
                    else:
                        sel = set_rows(p["grids"], f"spline {p['eid']} of surface {sf.name}")
                        fit(sel, pm, f"{sf.name}/spline{p['eid']}")
                        used.append(sel)
                        log(f"  spline[{sf.name}]: spline {p['eid']} on {len(sel)} grids (SET1), {int(pm.sum())} boxes")
                    done |= pm
                rest = bm & ~done
                if rest.any():
                    sel = set_rows(sets[sid], f"surface {sf.name}")
                    fit(sel, rest, sf.name)
                    used.append(sel)
                    log(f"  spline[{sf.name}]: {int(rest.sum())} boxes in no spline region of the deck -> the union "
                        f"of its {len(sel)} spline grids")
                mesh.spline_nodes[k] = np.unique(np.concatenate(used)) if used else np.zeros(0, int)
                continue
            if split:
                log(f"  WARNING spline[{sf.name}]: the {words_spec.label('spline_bulk')} splits panel {sid} into "
                    f"{len(pcs)} spline / attach regions, but "
                    + (f"its {lay[1]} x {lay[0]} boxes (chord x span) differ from the surface's {sf.nchord} x "
                       f"{sf.nspan}" if lay is not None else "the deck gives no box layout of the panel")
                    + ": one spline on the union of the region grids is used")
            sel = set_rows(sets[sid], f"surface {sf.name}")
            mesh.spline_nodes[k] = sel
            fit(sel, bm, sf.name)
            log(f"  spline[{sf.name}]: {len(sel)} structural nodes (SET1 of the Nastran spline {sid}), "
                f"{int(bm.sum())} boxes")
            continue
        if sf.name in axes:
            if idx.size < 2:
                raise InputError(f"Surface {sf.name} has {idx.size} structural node(s) on its panel; the beam spline "
                                 f"along the axis of {axes[sf.name]} needs at least 2.", field_name="spline_tol",
                                 hint="spline_tol 0.3")
            mesh.spline_nodes[k] = idx
            fit(idx, bm, sf.name)
            log(f"  spline[{sf.name}]: beam spline along ({', '.join(f'{c:.3g}' for c in axes[sf.name])}) on "
                f"{idx.size} structural nodes, {int(bm.sum())} boxes")
            continue
        if idx.size < 4:
            raise InputError(
                f"Surface {sf.name} has only {idx.size} structural node(s) close enough to its panel "
                f"({words_spec.label('spline_tol')} = {tol:g} of the chord); the {words_spec.label('spline_scope')} 'surface' spline needs at least 4. "
                f"Raise {words_spec.label('spline_tol')} or choose the 3-D spline for {words_spec.label('spline')}.",
                field_name="spline_tol", hint="spline_tol 0.3   # or: spline volume")
        span = float(np.hypot(*(np.asarray(sf.tip_le, float)[1:] - np.asarray(sf.root_le, float)[1:])))
        ar = max(span / (0.5 * (sf.root_chord + sf.tip_chord)), 0.05)

        def thin(ids, cap_=cap, ar_=ar):
            n2 = int(np.clip(round(np.sqrt(cap_ / ar_)), 3, 20))
            n1 = max(3, cap_ // n2)
            if ids.size > 4:
                sub = planform_nodes(np.c_[s[ids], x[ids]], n1, n2, axes=(0, 1))
                if sub.sum() >= 4:
                    return ids[sub]
            return ids

        # auto aero: the boxes of a control surface are splined on the nodes of the control part only and the
        # rest of the surface on the parent nodes only, so the rotation about the hinge is not smeared out
        cparts = []
        for cname, cid in (getattr(sf, "control_nodes", None) or {}).items():
            cb = bm & np.isfinite(mesh.control.get(cname, np.full(N, np.nan)))
            cid = np.intersect1d(np.asarray(cid, int), idx)
            if cb.any() and cid.size >= 4:
                cparts.append((cname, cb, cid))
        main_b = bm.copy()
        main_idx = idx
        if cparts:
            for _cn, cb, cid in cparts:
                main_b &= ~cb
            main_idx = np.setdiff1d(idx, np.concatenate([cid for *_r, cid in cparts]))
            if main_idx.size < 4:
                cparts, main_b, main_idx = [], bm.copy(), idx
        parts = (extra or {}).get("spline_parts")
        if (parts is not None and not cparts and kind != "volume"
                and str(v.get("spline_parts", "separate")) != "joined"):
            from .spline_parts import split                  # flap / aileron of the FE model on a hinge line
            (_r, m0, main_idx), *rest = split(parts, parts.boxes(mesh)[bm], idx)
            main_b = np.zeros(N, bool)
            main_b[np.where(bm)[0][m0]] = True
            for r, m, nodes in rest:
                cb = np.zeros(N, bool)
                cb[np.where(bm)[0][m]] = True
                cparts.append((f"hinged part {r}" if r else "main part", cb, nodes))
        main_idx = thin(main_idx)
        mesh.spline_nodes[k] = main_idx
        sp = _plate_spline(mesh, modal.nodes[main_idx], kind, extra, log, main_b, sf.name)
        c, xx, f = sp.modal(shapes[main_idx])
        hc[main_b], hx[main_b], hf[main_b] = c[main_b], xx[main_b], f[main_b]
        for cname, cb, cid in cparts:
            cid = thin(cid, max(30, cap // 3), max(ar * 3, 1.0))
            sp = _plate_spline(mesh, modal.nodes[cid], kind, extra, log, cb, f"{sf.name}/{cname}")
            c, xx, f = sp.modal(shapes[cid])
            hc[cb], hx[cb], hf[cb] = c[cb], xx[cb], f[cb]
            mesh.spline_nodes[k] = np.union1d(mesh.spline_nodes[k], cid)
        log(f"  spline[{sf.name}]: {main_idx.size} structural nodes, {int(main_b.sum())} boxes"
            + "".join(f"; {cn}: own spline on {len(cid)} nodes of its part, {int(cb.sum())} boxes"
                      for cn, cb, cid in cparts))
    return AeroModes(hc, hx, hf, list(names))


def _thin3d(P: np.ndarray, cap: int) -> np.ndarray:
    """Indices of at most ~``cap`` points, one per cell of a uniform 3-D grid over the cloud."""
    if len(P) <= cap:
        return np.arange(len(P))
    ext = np.maximum(np.ptp(P, axis=0), 1e-12 * max(float(np.ptp(P)), 1e-300))
    n = 4.0
    for _ in range(40):
        cell = np.floor((P - P.min(axis=0)) / ext * n).astype(np.int64)
        _, first = np.unique(cell, axis=0, return_index=True)
        if len(first) >= cap:
            break
        n *= 1.25
    return np.sort(first)


def _collinear(nodes: np.ndarray):
    """``(point, unit direction)`` of the line through ``nodes`` (2 or more distinct points), else ``None``."""
    c = nodes.mean(axis=0)
    _, s, Vt = np.linalg.svd(nodes - c, full_matrices=False)
    if s[0] <= 1e-12 or (len(s) > 1 and s[1] > 1e-6 * s[0]):
        return None
    e = Vt[0] if Vt[0][int(np.argmax(np.abs(Vt[0])))] > 0 else -Vt[0]
    return c, e


def _line_body_shapes(bp, nodes: np.ndarray, shapes: np.ndarray, c, e):
    """Body mode shapes from grids on one line (the stick model of a fuselage): every section moves rigidly with
    the line.  Translations are interpolated along the line (natural cubic spline, straight beyond the ends), the
    section rotation is the slope of the line and, about the line, the nodal rotation (linear)."""
    from scipy.interpolate import CubicSpline
    from ..aero.zona6 import BodyModes
    s0 = (nodes - c) @ e
    o = np.argsort(s0)
    s, T, r = s0[o], shapes[o, 0:3, :], np.einsum("j,njm->nm", e, shapes[o, 3:6, :])
    keep = np.concatenate([[True], np.diff(s) > 1e-9 * np.ptp(s)])
    s, T, r = s[keep], T[keep], r[keep]
    f = CubicSpline(s, T, axis=0, bc_type="natural")

    def at(Y):
        q = (Y - c) @ e
        qi = np.clip(q, s[0], s[-1])
        slope = f(qi, 1)                                                    # (nq, 3, nm)
        t = f(qi) + slope * (q - qi)[:, None, None]
        roll = np.array([np.interp(qi, s, r[:, m]) for m in range(r.shape[1])]).T
        th = np.cross(e[None, :, None], slope, axis=1) + e[None, :, None] * roll[:, None, :]
        arm = Y - (c + np.outer(q, e))
        return t + np.cross(th, arm[:, :, None], axis=1)

    h = 0.005 * float(np.ptp(s))
    p = bp.centroid
    return BodyModes(at(p), (at(p + [h, 0, 0]) - at(p - [h, 0, 0])) / (2 * h)), len(s), shapes.shape[2]


def body_mode_shapes(bp, nodes: np.ndarray, shapes: np.ndarray, cap: int = 400):
    """Translations of the structural modes at the body panel centroids (and their x-derivative) by a 3-D
    polyharmonic RBF (phi = r) with a linear polynomial, so rigid translations and rotations are exact.
    ``nodes`` (n,3) and ``shapes`` (n,6,nm) are the structural nodes of the body.  Nodes on one line cannot fix
    the rotation about it by their translations: they go to :func:`_line_body_shapes`."""
    from ..aero.zona6 import BodyModes
    line = _collinear(nodes)
    if line is not None:
        return _line_body_shapes(bp, nodes, shapes, *line)
    sel = _thin3d(nodes, cap)
    X, T = nodes[sel], shapes[sel, 0:3, :]
    nm = shapes.shape[2]
    sc = max(float(np.ptp(X, axis=0).max()), 1e-12)
    x0 = X.mean(axis=0)
    Xs = (X - x0) / sc
    nd = len(Xs)
    A = np.linalg.norm(Xs[:, None] - Xs[None], axis=-1)
    Pm = np.hstack([np.ones((nd, 1)), Xs])
    big = np.zeros((nd + 4, nd + 4))
    big[:nd, :nd], big[:nd, nd:], big[nd:, :nd] = A, Pm, Pm.T
    inv = np.linalg.pinv(big, rcond=1e-12)[:, :nd]

    def at(Y):
        Ys = (Y - x0) / sc
        B = np.hstack([np.linalg.norm(Ys[:, None] - Xs[None], axis=-1), np.ones((len(Ys), 1)), Ys])
        G = B @ inv                                             # (nq, nd)
        return np.einsum("qn,nkm->qkm", G, T)

    c = bp.centroid
    h = 0.005 * sc
    d = at(c)
    dx = (at(c + [h, 0, 0]) - at(c - [h, 0, 0])) / (2 * h)
    return BodyModes(d, dx), len(sel), nm


def _attach_node(tok, nodes: np.ndarray, node_ids, centre: np.ndarray, key: str) -> int:
    """Row of the structural grid a bodyN is attached to: ``nearest`` (grid nearest the body centre) or a grid
    id (the model's grid ids when it has them, else the 1-based node number)."""
    s = str(tok).strip().lower()
    if s in ("nearest", "auto"):
        return int(np.argmin(np.linalg.norm(nodes - centre, axis=1)))
    try:
        g = int(float(s))
    except ValueError:
        raise InputError(f"{words_spec.label(key)}: the attachment must be a structural grid id or 'nearest' "
                         f"(not {tok}).", field_name=key, hint="attach nearest   # or a grid id") from None
    if node_ids is not None:
        hit = np.where(np.asarray(node_ids).astype(int) == g)[0]
        if hit.size:
            return int(hit[0])
        raise InputError(f"{words_spec.label(key)}: grid {g} is not a structural grid of the model.",
                         field_name=key, hint="Give a grid of the structural model, or nearest")
    if 1 <= g <= len(nodes):
        return g - 1
    raise InputError(f"{words_spec.label(key)}: node {g} does not exist; the nodes of this model are numbered 1 to "
                     f"{len(nodes)}.", field_name=key, hint=f"Use a node number from 1 to {len(nodes)}")


BODY_SECTION_KINDS = ("profile", "circle", "ellipse", "points")


def body_section_table(val, base=None):
    """``body_sectionsN`` value -> (kind, rows (n, w)).  ``kind, numbers ...`` inline, or the name of a text file
    holding the same (kind first; numbers separated by blanks, commas or new lines; ``%`` / ``#`` / ``$`` start a
    comment).  Rows: profile / circle ``x, r``; ellipse ``x, dy, dz, ry, rz``; points ``n`` then per station
    ``x, y_1 .. y_n, z_1 .. z_n``."""
    import re
    toks = list(val) if isinstance(val, list) else [val]
    if len(toks) == 1 and str(toks[0]).strip().lower() not in BODY_SECTION_KINDS:
        p = Path(str(toks[0]))
        if not p.is_absolute() and base is not None:
            p = Path(base) / p
        if not p.is_file():
            raise ValueError(f"section file {p} not found (or give: kind, x, r, x, r, ...)")
        text = "\n".join(re.split(r"[%#$]", ln, maxsplit=1)[0] for ln in p.read_text(errors="replace").splitlines())
        toks = [t for t in re.split(r"[\s,]+", text) if t]
    if not toks:
        raise ValueError("empty section table")
    kind = str(toks[0]).strip().lower()
    if kind not in BODY_SECTION_KINDS:
        raise ValueError(f"the first value must be the section kind ({' | '.join(BODY_SECTION_KINDS)}), got {toks[0]!r}")
    try:
        nums = [float(t) for t in toks[1:]]
    except (TypeError, ValueError):
        raise ValueError("after the kind every value must be a number") from None
    if kind == "points":
        if not nums or nums[0] != int(nums[0]) or nums[0] < 2:
            raise ValueError("points: the second value is the number of points per section (>= 2)")
        npt = int(nums[0])
        nums = nums[1:]
        w = 1 + 2 * npt
    else:
        w = {"profile": 2, "circle": 2, "ellipse": 5}[kind]
    if len(nums) % w or len(nums) < 2 * w:
        raise ValueError(f"{kind}: {len(nums)} numbers do not make whole rows of {w} for at least 2 stations")
    T = np.array(nums, float).reshape(-1, w)
    if np.any(np.diff(T[:, 0]) <= 0):
        raise ValueError("the station x values must increase")
    if kind in ("profile", "circle") and np.any(T[:, 1] < 0) or kind == "ellipse" and np.any(T[:, 3:5] < 0):
        raise ValueError("radii and half-axes must be >= 0")
    return kind, T


def body_caps_value(v: dict):
    """``body_caps``: auto (None) | True | False."""
    c = v.get("body_caps", "auto")
    if isinstance(c, bool):
        return c
    c = str(c).strip().lower()
    return None if c in ("auto", "") else c in ("yes", "true", "on", "1")


def body_panels(v: dict, k: str, na: int, nc: int, half: bool, body_id: int, base=None):
    """Panels of the body row ``k`` (bodyN): its ``body_sectionsN`` table when given, else the built-in shape.
    Returns (BodyPanels, description)."""
    from ..aero.zona6 import body_from_table, body_of_revolution
    p = v[k] if isinstance(v[k], list) else [v[k]]
    name = str(p[0])
    xn, yn, zn, L, R = (float(x) for x in p[1:6])
    cap = body_caps_value(v)
    sec = v.get(f"body_sections{k[4:]}")
    if sec is not None:
        try:
            kind, T = body_section_table(sec, base)
            b = body_from_table(name, (xn, yn, zn), kind, T, L, na, nc, half, body_id, cap)
        except ValueError as exc:
            raise InputError(f"{words_spec.label('body_sections' + k[4:])}: {exc}", field_name=f"body_sections{k[4:]}",
                             hint=f"body_sections{k[4:]} circle, 0, 0, 0.2, 0.1, 1.0, 0.1") from None
        ends = ("closed" if cap or (cap is None and kind == "profile") else "open")
        return b, f"{kind} section table of {T.shape[0]} stations ({ends} ends)"
    shape = str(p[6]).lower() if len(p) > 6 else "ellipsoid"
    b = body_of_revolution(name, (xn, yn, zn), L, R, na, nc, half, shape, body_id=body_id,
                           cap=True if cap is None else cap)
    return b, f"{shape} body of revolution, length {L:g}, radius {R:g}"


def bodies_with_wake(v: dict, bp, centres, interior, log=run_log):
    """``body_wake tube``: ``(bodies open at their blunt rear ends, wake on/off)``.  ``centres`` / ``interior``: the wing
    box centres and the ones inside a body; a box behind the base would lie inside the tube and is refused."""
    from ..aero.zona6 import BodyPanels, inside_body, open_base, wake_tube
    from ..notices import warn
    if str(v.get("body_wake", "none")).strip().lower() != "tube" \
            or str(v.get("body_method", "zona6")).strip().lower() == "slender" or float(v.get("mach") or 0.0) >= 1.0:
        return bp, False
    ob = open_base(bp)
    w = wake_tube(ob, 0.0)
    if w is None:
        warn(f"{words_spec.label('body_wake')}: no body has a blunt rear end, so there is no wake tube.")
        return bp, False
    tube = w[0]
    if len(centres):
        both = BodyPanels(np.concatenate([bp.corners[~bp.is_cap], tube.corners]),
                          np.concatenate([bp.body_id[~bp.is_cap], tube.body_id]), bp.names, bp.symmetry,
                          np.zeros(int((~bp.is_cap).sum()) + tube.n, int))
        hit = inside_body(centres, both) & ~np.asarray(interior, bool) & (centres[:, 0] > tube.corners[..., 0].min())
        if hit.any():
            x = centres[hit][0]
            raise InputError(f"{words_spec.label('body_wake')}: {int(hit.sum())} panels of the lifting surfaces lie in the "
                             f"wake behind a blunt base (the first at x = {x[0]:.4g}, y = {x[1]:.4g}, z = {x[2]:.4g}).",
                             field_name="body_wake", hint="body_wake none   # or let the body reach behind these surfaces")
    log("  body_wake tube: behind the blunt base of " + ", ".join(repr(bp.names[i]) for i in np.unique(tube.body_id)))
    return ob, True


def body_flows(v: dict, keys, bp, log=run_log):
    """``body_flowN`` of the body rows ``keys`` with their defaults, one entry per body; None when no body has one."""
    from ..aero.inlet_flow import parse_flow, resolve_flow
    out = [None] * (len(bp.names) - len(keys))                 # bodies fitted to structural plates come first
    for i, k in enumerate(keys, len(out)):
        key = f"body_flow{k[4:]}"
        if key not in v:
            out.append(None)
            continue
        try:
            f = resolve_flow(parse_flow(v[key]), bp.sections[i], repr(bp.names[i]))
        except ValueError as exc:
            raise InputError(f"{words_spec.label(key)}: {exc}.", field_name=key,
                             hint=f"{key} inlet=0.8 area=0.3") from None
        out.append(f)
        if f.inlet > 0.0:
            log(f"  bodies: air through body {bp.names[i]!r} from x = {f.x:.4g} to {f.exit:.4g} (from its nose), capture "
                f"area {f.area:.4g} m2, mass-flow ratio {f.inlet:.4g}")
        if f.base_cp is not None:
            log(f"  bodies: base of body {bp.names[i]!r}: Cp {f.base_cp:.4g} on {f.base_area:.4g} m2")
    return out if any(f is not None for f in out) else None


def body_grid_ids(v: dict, k: str):
    """``body_gridsN g1, g2, ... [g THRU g]`` -> list of grid ids (None when not given, [] for ``none``: a body at rest)."""
    val = v.get(f"body_grids{k[4:]}")
    if val is None:
        return None
    toks = [str(t) for t in (val if isinstance(val, list) else [val])]
    if [t.strip().lower() for t in toks] == ["none"]:
        return []
    out, i = [], 0
    while i < len(toks):
        if i + 2 < len(toks) and toks[i + 1].strip().lower() == "thru":
            out += list(range(int(float(toks[i])), int(float(toks[i + 2])) + 1))
            i += 3
        else:
            out.append(int(float(toks[i])))
            i += 1
    return out


def body_side_roots(v: dict, surfs) -> list:
    """(surface, root end 'root' | 'tip', body key, y_body, R) for every surface whose end lies at the side of a
    bodyN (0.7 R <= |y_end - y_body| <= 1.3 R, |z_end - z_body| < R, the end chord inside the body length): the
    condition of CFG-BODY-007."""
    import re
    out = []
    for k in sorted((k for k in v if isinstance(k, str) and re.fullmatch(r"body\d+", k)), key=lambda s: int(s[4:])):
        p = v[k] if isinstance(v[k], list) else [v[k]]
        try:
            xn, yn, zn, L, R = (float(x) for x in p[1:6])
        except (TypeError, ValueError, IndexError):
            continue
        if not (L > 0 and R > 0):
            continue
        for sf in surfs:
            r, t = np.asarray(sf.root_le, float), np.asarray(sf.tip_le, float)
            end, (le, ch) = (("root", (r, sf.root_chord)) if abs(r[1] - yn) <= abs(t[1] - yn)
                             else ("tip", (t, sf.tip_chord)))
            if not (xn <= le[0] <= xn + L and xn <= le[0] + ch <= xn + L and abs(le[2] - zn) < R):
                continue
            if 0.7 * R <= abs(le[1] - yn) <= 1.3 * R:
                out.append((sf, end, k, yn, R))
    return out


def carry_through_surfaces(surfs, v: dict, log=run_log) -> list:
    """``body_carry auto`` (aero_method zona6): a wing whose root lies at the side of a bodyN gets a carry-through
    surface inside the body, from the root section straight in to the body axis (same chord, chordwise division
    and strip width as the wing root; ZAERO CAERO7 ATTCHR).  The boxes inside the body are the existing interior
    boxes of zona6: they carry the wing lift across the body; their load reaches the structure as body pressure.
    ``none`` (default) keeps the surfaces as given (CFG-BODY-007 warns)."""
    if str(v.get("body_carry", "none")).strip().lower() != "auto":
        return surfs
    from ..geometry import Surface
    out = list(surfs)
    for sf, end, k, yn, R in body_side_roots(v, surfs):
        le = np.asarray(sf.root_le if end == "root" else sf.tip_le, float)
        ch = float(sf.root_chord if end == "root" else sf.tip_chord)
        lo, hi = sorted((yn, float(le[1])))
        covered = any(o is not sf and min(o.root_le[1], o.tip_le[1]) <= lo + 1e-9 * R
                      and max(o.root_le[1], o.tip_le[1]) >= hi - 1e-9 * R
                      and min(o.root_le[0], o.tip_le[0]) <= le[0] + 0.5 * ch <= max(o.root_le[0] + o.root_chord,
                                                                                     o.tip_le[0] + o.tip_chord)
                      for o in out)
        if covered:
            log(f"  body_carry: {sf.name} already has a surface inside {k} at its root; no carry-through added")
            continue
        eta = _geo_spacing(sf.nspan, sf.span_spacing)
        w = (eta[1] - eta[0] if end == "root" else eta[-1] - eta[-2]) * max(sf.span, 1e-12)
        ns = max(1, int(round(abs(le[1] - yn) / max(w, 1e-12))))
        c = Surface(f"{sf.name}_carry", (float(le[0]), yn, float(le[2])), ch, tuple(float(x) for x in le), ch,
                    nchord=sf.nchord, nspan=ns, chord_spacing=sf.chord_spacing)
        c.carry_of = sf.name
        c.body_at_rest = body_grid_ids(v, k) == []          # body_gridsN none: these boxes are at rest too
        out.append(c)
        log(f"  body_carry auto: {c.name} from the {k} axis (y = {yn:g}) to the {end} of {sf.name} (y = {le[1]:g}), "
            f"chord {ch:g}, {sf.nchord} x {ns} boxes inside the body (carry-through, ZAERO ATTCHR)")
    return out


def build_bodies(v: dict, plates, modal, mesh, log=run_log, base=None) -> dict:
    """The bodies of zona6 (and of zona7 / sonic from Mach 1 up): the 3-D bodies (auto body plates -> fitted fuselage; explicit bodyN), their mode
    shapes and the wing boxes inside a body (``interior``)."""
    import re
    from ..aero.zona6 import BodyModes, body_from_nodes, body_of_revolution, inside_body, merge_bodies, open_base
    half = mesh.symmetry in ("symmetric", "antisymmetric")
    na = int(v.get("body_n_axial", 16))
    nc = int(v.get("body_n_circ", 12))
    nc = max(3, nc // 2) if half else nc
    shapes = getattr(modal, "shapes", None)
    nodes = getattr(modal, "nodes", None)
    nm = modal.M.shape[0]
    bodies, idxs = [], []
    slender = str(v.get("body_method") or "").lower() == "slender"
    panels = "panels for its shape (slender-body theory)" if slender else "source panels"
    if plates:
        idx = np.unique(np.concatenate([np.asarray(sf.struct_nodes, int) for sf in plates]))
        name = "body"
        b = body_from_nodes(name, nodes[idx], na, nc, half, body_id=len(bodies))
        bodies.append(b)
        idxs.append(idx)
        log(f"  bodies: body plates {', '.join(sf.name for sf in plates)} -> closed 3-D body {name!r} fitted to "
            f"{idx.size} fuselage nodes: {b.n} {panels}, length {np.ptp(nodes[idx][:, 0]):.4g}, "
            f"volume {b.volume:.4g}")
    for k in sorted((k for k in v if re.fullmatch(r"body\d+", k)), key=lambda s: int(s[4:])):
        p = v[k] if isinstance(v[k], list) else [v[k]]
        name = str(p[0])
        xn, yn, zn, L, R = (float(x) for x in p[1:6])
        shape = str(p[6]).lower() if len(p) > 6 else "ellipsoid"
        centre = abs(yn) <= 1e-9 * L
        if half and not centre and abs(yn) < R:
            raise InputError(f"{words_spec.label(k)}: on a half model ({words_spec.label('symmetry')} {mesh.symmetry}) "
                             f"the body crosses the plane y = 0 (y = {yn:g}, radius {R:g}). Put it on y = 0 or clear "
                             "of the plane, or choose Symmetry none.", field_name=k,
                             hint="symmetry none   # or move the body: y = 0")
        # off-centre body (store, nacelle, tip tank) on a half model: a full closed body, its mirror image is
        # the source image of the symmetry
        nc_k = nc if (centre or not half) else max(3, int(v.get("body_n_circ", 12)))
        b, what = body_panels(v, k, na, nc_k, half and centre, len(bodies), base)
        bodies.append(b)
        grids = body_grid_ids(v, k)
        if grids is not None and nodes is not None:          # body_gridsN: the structural grids of its spline
            gid = getattr(modal, "node_ids", None)
            if not grids:                                    # body_gridsN none: a body at rest
                idxs.append(np.zeros(0, int))
            elif len(grids) == 1:
                idxs.append(("attach", _attach_node(grids[0], nodes, gid, np.array([xn + 0.5 * L, yn, zn]),
                                                    f"body_grids{k[4:]}")))
            else:
                rows_ = [_attach_node(g, nodes, gid, np.array([xn + 0.5 * L, yn, zn]), f"body_grids{k[4:]}")
                         for g in grids]
                if len(set(rows_)) < 4 and _collinear(nodes[sorted(set(rows_))]) is None:
                    raise InputError(f"{words_spec.label('body_grids' + k[4:])}: {len(set(rows_))} grids; the body "
                                     "spline needs 4 grids, or 2 and more on one line (a stick fuselage), or 1 grid "
                                     "to attach the body rigidly.",
                                     field_name=f"body_grids{k[4:]}", hint=f"body_grids{k[4:]} <grid id>")
                idxs.append(np.unique(np.asarray(rows_, int)))
                log(f"  bodies: {k} {name}: body spline on the {len(set(rows_))} grids of body_grids{k[4:]}")
        elif len(p) > 7 and nodes is not None:               # attach: rigid motion of one structural grid
            idxs.append(("attach", _attach_node(p[7], nodes, getattr(modal, "node_ids", None),
                                                np.array([xn + 0.5 * L, yn, zn]), k)))
        elif nodes is not None:
            r = np.hypot(nodes[:, 1] - yn, nodes[:, 2] - zn)
            m = (nodes[:, 0] >= xn - 0.05 * L) & (nodes[:, 0] <= xn + 1.05 * L) & (r <= 1.5 * R)
            if half:
                m &= nodes[:, 1] >= -1e-9 * L
            idxs.append(np.where(m)[0])
        else:
            idxs.append(np.zeros(0, int))
        log(f"  bodies: {k} {name}: {what}: {b.n} {panels}")
    if not bodies:
        raise InputError(f"{words_spec.label('aero_method')} zona6 needs a body: an auto-generated fuselage or a "
                         "body row.", field_name="body1",
                         hint="Add a body (nose position, length and radius), or let the fuselage be made from the nodes of the "
                         "structure. (config line: body1 fuselage, 0, 0, 0, 10, 0.5)")
    bp = merge_bodies(bodies)
    if half:
        bp.symmetry = mesh.symmetry      # source image sign must follow the wing (-1 on antisymmetric models)
    interior = inside_body(mesh.center, bp) if mesh.n else np.zeros(0, bool)
    bp, wake = bodies_with_wake(v, bp, mesh.center if mesh.n else np.zeros((0, 3)), interior, log)
    if wake:                             # the rear caps are gone
        bodies = [open_base(b) for b in bodies]
    attach = {i: x[1] for i, x in enumerate(idxs) if isinstance(x, tuple)}
    idxs = [np.array([x[1]], int) if isinstance(x, tuple) else x for x in idxs]
    bp.struct_nodes = idxs
    bp.attach = attach
    d = np.zeros((bp.n, 3, nm))
    dx = np.zeros((bp.n, 3, nm))
    for i, (b, idx) in enumerate(zip(bodies, idxs)):
        rows = bp.body_id == i
        if i in attach and shapes is not None:
            j = attach[i]
            t, th = shapes[j, 0:3, :], shapes[j, 3:6, :]                        # (3, nm) each
            r = bp.centroid[rows] - nodes[j]
            d[rows] = t[None] + np.cross(th.T[None], r[:, None, :]).transpose(0, 2, 1)
            dx[rows] = np.cross(th.T[None], np.array([1.0, 0.0, 0.0])[None, None]).transpose(0, 2, 1) \
                .repeat(int(rows.sum()), 0)
            gid = getattr(modal, "node_ids", None)
            log(f"  bodies: body {b.names[0]!r} attached rigidly to structural grid "
                f"{int(gid[j]) if gid is not None else j + 1} at ({nodes[j][0]:.4g}, {nodes[j][1]:.4g}, "
                f"{nodes[j][2]:.4g}): moves with its 3 translations and 3 rotations")
            continue
        if shapes is None or idx.size < 2 or (idx.size < 4 and _collinear(nodes[idx]) is None):
            log(f"  bodies: body {b.names[0]!r} has {idx.size} structural nodes -> held fixed (aerodynamic "
                "interference only, no modal motion)")
            continue
        bm, nused, _ = body_mode_shapes(b, nodes[idx], shapes[idx])
        d[rows], dx[rows] = bm.d, bm.dx
        log(f"  bodies: body {b.names[0]!r} mode shapes from {nused} structural nodes "
            + ("(on one line: rigid sections)" if _collinear(nodes[idx]) is not None
               else "(3-D RBF, rigid motion exact)"))
    if interior.any():
        log(f"  bodies: {int(interior.sum())} wing boxes lie inside a body "
            + ("(carry-through: they keep the lift interference but their load goes to the structure as body pressure)"
               if float(v.get("mach") or 0.0) < 1.0 else "and carry no load (the panels around the body carry the lift across)"))
    keys = sorted((k for k in v if re.fullmatch(r"body\d+", k)), key=lambda s: int(s[4:]))
    return {"bodies": bp, "body_modes": BodyModes(d, dx), "interior": interior, "wake": wake,
            "flows": body_flows(v, keys, bp, log)}


def body_nodal_loads(bp, nodes, F) -> dict:
    """Body panel forces ``F`` (Nb, 3; aero axes) -> (Nn, 6) loads on the structural nodes, by the transpose of
    the body motion built in :func:`build_bodies` (work-equivalent): a body attached to a grid puts its resultant
    force and moment on that grid; a body fitted to structural nodes spreads its panel forces by the transposed
    3-D RBF (force and moment kept, the RBF reproduces rigid motion).  A body held fixed (fewer than 4 structural
    nodes, no attach) is not part of the structure: its resultant is returned as ``unattached`` (force,
    moment about the origin) and goes to no node."""
    F = np.asarray(F, float)
    G, on = body_force_transfer(bp, nodes)
    free = F[~on]
    return {"F": np.asarray(G @ F.reshape(-1)).reshape(-1, 6), "unattached_force": free.sum(0),
            "unattached_moment": np.cross(np.asarray(bp.centroid, float)[~on], free).sum(0)}


def body_force_transfer(bp, nodes):
    """Linear form of :func:`body_nodal_loads`: sparse ``G_b`` (6 Nn, 3 Nb) with ``F_nodes.ravel() = G_b @ F.ravel()``
    for the body panel forces ``F`` (Nb, 3), and ``on_structure`` (Nb,) bool: the panels of the bodies that are part
    of the structure (attached to a grid or fitted to >= 4 structural nodes).  The panels of a body held fixed have
    zero columns."""
    from scipy import sparse
    nodes = np.asarray(nodes, float)
    nb = len(bp.centroid)
    on = np.zeros(nb, bool)
    rows, cols, vals = [], [], []
    attach = getattr(bp, "attach", {}) or {}
    for i, idx in enumerate(bp.struct_nodes):
        pan = np.where(bp.body_id == i)[0]
        if pan.size == 0:
            continue
        if i in attach:
            j = attach[i]
            on[pan] = True
            d = bp.centroid[pan] - nodes[j]
            for a in range(3):                                    # force on the grid
                rows += [np.full(pan.size, 6 * j + a)]
                cols += [3 * pan + a]
                vals += [np.ones(pan.size)]
            # moment (c - x_j) x F: Mx = dy Fz - dz Fy, My = dz Fx - dx Fz, Mz = dx Fy - dy Fx
            for r_, c_, s_ in ((3, 2, 1), (3, 1, 2), (4, 0, 2), (4, 2, 0), (5, 1, 0), (5, 0, 1)):
                sign = 1.0 if (r_, c_) in ((3, 2), (4, 0), (5, 1)) else -1.0
                rows += [np.full(pan.size, 6 * j + r_)]
                cols += [3 * pan + c_]
                vals += [sign * d[:, s_]]
        elif len(idx) >= 4:
            n = len(idx)
            on[pan] = True
            nd = 6 if _collinear(nodes[idx]) is not None else 3       # grids on one line: their rotation about it too
            probe = np.zeros((n, 6, nd * n))
            for a in range(n):
                probe[a, 0:nd, nd * a:nd * a + nd] = np.eye(nd)
            from types import SimpleNamespace
            bm, _, _ = body_mode_shapes(SimpleNamespace(centroid=bp.centroid[pan]), nodes[idx], probe)
            for k in range(3):                                    # bm.d (nb_i, 3, nd n): panel b, direction k, dof d
                for dd in range(nd * n):
                    rows += [np.full(pan.size, 6 * int(idx[dd // nd]) + dd % nd)]
                    cols += [3 * pan + k]
                    vals += [bm.d[:, k, dd]]
    if not rows:
        return sparse.csr_matrix((6 * len(nodes), 3 * nb)), on
    G = sparse.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                          shape=(6 * len(nodes), 3 * nb)).tocsr()
    return G, on


def _half_of_full_span(modal, sym, extra, log):
    """Full-span modes on a half-model aero mesh: the generalized aerodynamic forces (gaf.py) integrate the
    modelled half only, while the generalized mass / stiffness of a full-span mode cover both halves.  Halve
    them so that M, K, C and Q all refer to the modelled half (frequencies and mode shapes unchanged);
    without this the aerodynamic forces enter at half their size (as if at half the air density)."""
    from ..structures.modal import ModalModel
    extra["half_model_mass_factor"] = 0.5
    log(f"  full-span structure with symmetry {sym} aerodynamics: generalized masses / stiffnesses halved to the "
        "modelled half (the aerodynamic forces are those of the y >= 0 half); frequencies and shapes unchanged")
    vis = getattr(modal, "viscous", None)                     # deck dampers: halved with M and K
    return ModalModel(modal.nodes, modal.shapes, modal.omega, 0.5 * modal.gen_mass, modal.damping, modal.fe,
                      modal.name, list(modal.labels) if modal.labels else None, modal.node_ids,
                      None if vis is None else 0.5 * vis)


def _declared_axes(v) -> list:
    """The rigid-body freedoms the config declares (``rigid_body_axes``), [] when it declares none."""
    a = v.get("rigid_body_axes")
    if a in (None, "none"):
        return []
    return [str(a)] if isinstance(a, str) else [str(x) for x in a]


def _warn_half_without_image(mesh, v, log):
    """symmetry none (the default) with every aero surface on y >= 0 and a root on y = 0 looks like the half
    of a symmetric aircraft modelled without its mirror image: an isolated wing with a free root.  Not for
    model modal: it computes no aerodynamics (the mesh is only drawn)."""
    if str(v.get("symmetry", "none")).lower() != "none" or not getattr(mesh, "n", 0) or v.get("model") == "modal":
        return
    y = np.asarray(mesh.center)[:, 1]
    span = float(np.ptp(y)) or 1.0
    if y.min() >= -1e-6 * span and y.min() <= 0.1 * span:
        log("  WARNING symmetry none (default): all aero boxes lie on y >= 0 with the root at y = 0 - a half model "
            "without a mirror image is an isolated wing with a free root (root vortex, lower lift slope).  For the "
            "half of a symmetric aircraft set symmetry symmetric (or antisymmetric)")


WAKE_METHODS = ("dlm", "zona6", "sonic", "zona7", "uvlm", "auto")     # trailing vortices along the strip edges


def align_wakes(surfs, v, log=run_log, deck=False) -> list[str]:
    """``align_wakes`` auto | yes | no: span divisions of a surface behind another one on the trailing lines of the
    front one (:mod:`flaap.aero.wake_align`; changes ``surfs``, returns the names).  Surfaces with a span_spacingN
    row, meshes of an aero deck and boxes that a file of the user counts stay as they are."""
    c = v.get("align_wakes", "auto")
    c = ("yes" if c else "no") if isinstance(c, bool) else str(c).strip().lower()
    if (c == "no" or deck or not surfs or len(surfs) < 2 or v.get("model") in ("modal", "tsd") or v.get("aic_correction_file")
            or v.get("spline_bulk") or str(v.get("aero_method", "auto")).lower() not in WAKE_METHODS):
        return []
    from ..aero.wake_align import align
    given = [name for name, s in surface_spacings(v).items() if s.get("span") is not None]
    return align(surfs, v.get("symmetry", "none"), always=c == "yes", given=given, log=log)


def checked_surfaces(v: dict):
    """The surfaceN rows as the run divides them (``align_wakes`` applied), for the checks before the run."""
    surfs = surfaces_from_values(v)
    align_wakes(surfs, v, log=lambda *_: None, deck="aero_deck" in v)
    return surfs


def _note_near_wake(mesh, v, log):
    """Notice (no change of the model): collocation points next to another surface's trailing vortex line
    (``flaap.aero.wake_check``)."""
    if not getattr(mesh, "n", 0) or v.get("model") in ("modal", "tsd") \
            or str(v.get("aero_method", "auto")).lower() not in WAKE_METHODS:
        return
    from ..aero.wake_check import near_wake_boxes, report_lines
    for line in report_lines(near_wake_boxes(mesh)):
        log(line)


def zona7_mesh(mesh, v, log=run_log):
    """aero_method zona7: the box mesh with the control / load points of the supersonic constant-pressure
    panel method (``zona7_control``: auto = per strip from the leading-edge Mach number), before the splines
    are built so that the mode shapes, controls and gust use those points.  sonic: the same for the panels at
    Mach 1 (one control fraction).  Other methods: ``mesh``."""
    if str(v.get("aero_method", "")).lower() == "sonic":
        from ..aero.sonic_panel import SONIC_CONTROL, sonic_mesh
        if float(v.get("mach", 0.0)) != 1.0:
            raise InputError(f"{words_spec.label('aero_method')} sonic is for Mach 1 exactly: "
                             f"{words_spec.label('mach')} is {float(v.get('mach', 0.0)):g}.", field_name="mach",
                             hint="Set the Mach number to 1, or choose the automatic method. "
                             "(config line: aero_method auto)")
        log(f"  sonic panels: control points at {SONIC_CONTROL:g} of the box chord, loads at the box centroids")
        return sonic_mesh(mesh)
    if str(v.get("aero_method", "")).lower() != "zona7":
        return mesh
    from ..aero.supersonic_panel import leading_edge_mach, panel_mesh
    mach = float(v.get("mach", 0.0))
    if not mach > 1.0:
        raise InputError(f"{words_spec.label('aero_method')} zona7 is supersonic: {words_spec.label('mach')} must be "
                         f"larger than 1 (it is {mach:g}).", field_name="mach",
                         hint="mach 1.5   # or: aero_method dlm for subsonic flow")
    ctl = v.get("zona7_control", "auto")
    ctl = "auto" if str(ctl).strip().lower() == "auto" else float(ctl)
    pm = panel_mesh(mesh, control=ctl, mach=mach)
    if ctl == "auto":
        nsub = int(np.unique(mesh.strip_id[leading_edge_mach(mesh, mach) < 1.0]).size)
        how = f"auto: {nsub} of {int(np.unique(mesh.strip_id).size)} strips behind a subsonic leading edge"
    else:
        how = "zona7_control"
    log(f"  zona7 panels: control points at {np.min(pm.panel_control):.3g}-{np.max(pm.panel_control):.3g} of the "
        f"box chord ({how}), loads at the box centroids")
    return pm


def section_pairs(mesh, v, base=None, deck=None):
    """Thickness sections of ``thickness_section`` (every lifting surface except body plates) and
    ``thickness_sectionN``: per surface of ``mesh`` None (flat) or the (root, tip) thickness functions."""
    import re as _re
    from ..aero.section_thickness import section, split_tip
    from ..aero.sections import from_deck
    rx = _re.compile(r"^thickness_section(\d+)$")
    idx = sorted((k for k in v if rx.match(k)), key=lambda k: int(rx.match(k).group(1)))
    names = [s.name for s in mesh.surfaces]
    if from_deck(v.get("thickness_section")):
        own = deck_section_pairs(deck, "thickness_section")
        secs = [None if s.name not in own or all(x.thickness is None for x in own[s.name])
                else tuple(x.thickness for x in own[s.name]) for s in mesh.surfaces]
    else:
        g = section(v["thickness_section"], base) if "thickness_section" in v else None
        secs = [None if (g is None or _is_body_plate(s)) else (g, g) for s in mesh.surfaces]
    for k in idx:
        lst = v[k] if isinstance(v[k], list) else [v[k]]
        nm = str(lst[0])
        if nm not in names:
            raise InputError(f"{words_spec.row_label(k)}: there is no surface named {nm}. Surfaces of this model: "
                             f"{', '.join(names)}.", field_name=k)
        sp = [section(s, base) for s in split_tip(lst[1:])]
        for i, s in enumerate(mesh.surfaces):
            if s.name == nm:
                if _is_body_plate(s):
                    raise ValueError(f"{k}: surface {nm!r} is a body plate (fuselage); it stays flat")
                secs[i] = None if all(f is None for f in sp) else (sp[0], sp[-1])
    return secs


def section_thickness_mesh(mesh, v, base=None, log=run_log, deck=None):
    """aero_method zona7 / piston: put the section thickness of ``thickness_section`` (every lifting surface
    except body plates) and ``thickness_sectionN <surface>, <section>[, tip, <section>]`` on the mesh as
    ``mesh.thickness_slope`` (streamwise half-thickness slope Y' per box) and ``mesh.thickness_tan_sweep``
    (:mod:`flaap.aero.section_thickness`).  ``thickness_section deck`` takes the PAFOIL7 cards of the ZAERO deck
    ``deck`` (panel by panel).  No key, other methods or all sections flat: ``mesh`` untouched."""
    import re as _re
    am = str(v.get("aero_method", "")).lower()
    rx = _re.compile(r"^thickness_section(\d+)$")
    idx = sorted((k for k in v if rx.match(k)), key=lambda k: int(rx.match(k).group(1)))
    if am not in ("zona7", "piston") or ("thickness_section" not in v and not idx):
        return mesh
    from ..aero.section_thickness import box_tan_sweep, box_thickness_slope
    names = [s.name for s in mesh.surfaces]
    secs = section_pairs(mesh, v, base, deck)
    if all(s is None for s in secs):
        return mesh
    mesh.thickness_slope = box_thickness_slope(mesh, secs)
    mesh.thickness_tan_sweep = box_tan_sweep(mesh)
    from ..aero.section_thickness import box_le_slope   # Y / x per box: zona7 theta-dot thickness factor H
    mesh.thickness_le_slope = box_le_slope(mesh, secs)
    thick =[n for n, s in zip(names, secs) if s is not None]
    ys = mesh.thickness_slope
    log(f"  section thickness on {', '.join(thick)}: half-thickness slope Y' {ys.min():.4g} .. {ys.max():.4g}")
    return mesh


def _select_parity(modal, v, extra, log):
    """Full-span structure + half-model aerodynamics (symmetry symmetric / antisymmetric): keep only the modes
    whose parity matches the aero symmetry.  A symmetric half model mirrors the right half as symmetric, so an
    antisymmetric mode there gets the wrong (symmetric) aerodynamic forces - and an in-plane antisymmetric
    mode gets almost none, which shows up as a false undamped "weak crossing".  The generalized masses of the
    kept modes are halved to the modelled half (:func:`_half_of_full_span`)."""
    from ..structures.modal import ModalModel, mode_parity, separate_mirror_pairs
    sym = str(v.get("symmetry", "none")).lower()
    want = {"symmetric": "sym", "antisymmetric": "anti"}.get(sym)
    choice = str(v.get("mode_symmetry", "auto")).lower()
    if want is None or not isinstance(modal, ModalModel) or modal.nmodes == 0:
        return modal
    y = modal.nodes[:, 1]
    if not (y.min() < -0.25 * np.ptp(y) and y.max() > 0.25 * np.ptp(y)):
        return modal                                       # half model: nothing to sort
    modal = _half_of_full_span(modal, sym, extra, log)
    if choice == "all":
        return modal
    modal, turned = separate_mirror_pairs(modal)
    if turned:
        log(f"  mode symmetry: {', '.join(turned)} have equal frequencies in pairs and came as mixtures; turned into a "
            "symmetric and an antisymmetric mode each (same frequencies and generalized masses)")
    par, pur, matched = mode_parity(modal.nodes, modal.shapes)
    if matched < 0.5:
        log(f"  mode symmetry: only {matched:.0%} of the nodes have a mirror node about y = 0 - the parity of the "
            "modes cannot be decided, all modes kept (check that the model is symmetric about y = 0)")
        return modal
    labels = modal.labels or [f"mode {i + 1}" for i in range(modal.nmodes)]
    extra["mode_parity"] = {lab: (p, float(q)) for lab, p, q in zip(labels, par, pur)}
    if choice in ("sym", "symmetric", "anti", "antisymmetric"):
        want = "sym" if choice.startswith("sym") else "anti"
    keep = [i for i in range(modal.nmodes) if par[i] == want]
    drop = [i for i in range(modal.nmodes) if par[i] != want]
    mixed = [labels[i] for i in keep if pur[i] < 0.8]
    if not drop:
        return modal
    if not keep:
        other = "antisymmetric" if want == "sym" else "symmetric"
        raise InputError(f"None of the {modal.nmodes} modes is {sym} (all have the other parity), so "
                         f"{words_spec.label('symmetry')} {sym} leaves no mode. Choose {other} or none.",
                         field_name="symmetry", hint=f"symmetry {other}   # or: symmetry none")
    log(f"  mode symmetry: full-span structure with symmetry {sym} aerodynamics - kept the {len(keep)} {sym} modes "
        f"({', '.join(labels[i] for i in keep)}), left out {len(drop)} "
        f"{'anti' if want == 'sym' else ''}symmetric ones ({', '.join(labels[i] for i in drop)}): they need "
        f"symmetry {'antisymmetric' if want == 'sym' else 'symmetric'} (or symmetry none).  mode_symmetry all keeps "
        "every mode")
    if mixed:
        log(f"  mode symmetry: WARNING {', '.join(mixed)} are not clean ({sym} part < 80 %): the model or its "
            "boundary conditions are not symmetric about y = 0, or the mode of equal frequency is not among the "
            "nmodes modes (raise nmodes by one)")
    extra["modes_left_out"] = [labels[i] for i in drop]
    return modal.select(keep)


def control_links(v: dict) -> list:
    """``control_linkN name, control, gain [, control, gain ...]`` -> [(name, [(control, gain), ...])]: one
    control input that moves several existing controls together (Nastran AELINK), e.g. both ruddervators of a
    V-tail for pitch, or imported left / right parts as one aileron (gains +1 / -1)."""
    import re
    keys = sorted((k for k in v if re.match(r"^control_link\d+$", k)), key=lambda k: int(k[12:]))
    links = []
    for k in keys:
        lst = v[k] if isinstance(v[k], list) else [v[k]]
        rest = lst[1:]
        if len(rest) < 2 or len(rest) % 2:
            raise InputError(f"{words_spec.label(k)} needs a name followed by pairs of control and gain.",
                             field_name=k, hint=f"{k} both, aileron, 1.0, flap, 0.5")
        links.append((str(lst[0]), [(str(c), float(g)) for c, g in zip(rest[0::2], rest[1::2])]))
    return links


def _link_controls(case: Case, v: dict, log) -> Case:
    """Append the ``control_linkN`` inputs as new control columns: sum of gain x the linked control columns
    (the parts stay available under their own names)."""
    links = control_links(v)
    if not links or case.modes is None:
        return case
    from ..aero.gaf import AeroModes
    if "hinge_MKC" in case.extra:
        raise InputError(f"Control links cannot be combined with {words_spec.label('hinge_dof')} (the control "
                         "rotations are structural degrees of freedom).", field_name="hinge_dof",
                         hint="hinge_dof no   # or remove the control_link rows")
    n0 = case.modes.nm - len(case.controls)
    for name, parts in links:
        if name in case.controls:
            raise InputError(f"Control link {name}: the name is already a control. Choose a new name.",
                             field_name="control_link1", hint="e.g. a link called both that moves the aileron. "
                             "(config line: control_link1 both, aileron, 1.0)")
        bad = [c for c, _ in parts if c not in case.controls]
        if bad:
            raise InputError(f"Control link {name}: {', '.join(bad)} is not a control of this model; the controls are "
                             f"{', '.join(case.controls) or 'none'}.", field_name="control_link1",
                             hint="control_link1 both, " + (case.controls[0] if case.controls else "aileron") + ", 1.0")
        idx = [n0 + case.controls.index(c) for c, _ in parts]
        g = np.array([gn for _, gn in parts], float)
        m = case.modes
        case.modes = m + AeroModes((m.h_c[:, idx] @ g)[:, None], (m.hx_c[:, idx] @ g)[:, None],
                                   (m.h_f[:, idx] @ g)[:, None], [name])
        case.controls = list(case.controls) + [name]
        log(f"  control link {name} = " + " + ".join(f"{gn:g} x {c}" for c, gn in parts))
    return case


def _canonical_mode_labels(modal) -> None:
    """One form for the default mode label: ``mode 7`` (as the Goland / plate models and the flutter messages
    write it). The readers of ANSYS / Nastran / legacy files name an unlabelled mode ``mode7``; that is renamed
    here, so a flutter branch has the same name in modes.txt, flutter_<method>.txt, the log and the figures.
    Other labels (``rigid1``, ``bending``, ...) are kept."""
    import re
    labs = getattr(modal, "labels", None)
    if labs:
        modal.labels = [f"mode {m.group(1)}" if (m := re.fullmatch(r"mode\s*0*(\d+)", str(x).strip(), re.I)) else x
                        for x in labs]


def modal_draws_aero(v: dict) -> bool:
    """Optional mesh drawn by modal runs and their Studio previews."""
    return any(k.startswith("surface") for k in v) or v.get("structure") in (
        "goland", "goland_ctrl", "beam", "agard445", "plate", "demo_aircraft")


def build_case(v: dict, base: Path, *, need_aero=True, with_controls=False, need_modes=True, log=run_log) -> Case:
    """Structure + aero mesh + mode shapes on the mesh.  ``need_modes=False`` (rigid aerodynamics: static VLM,
    rigid UVLM, TSD mean flow) builds the aero mesh only: from ``surfaceN`` without any structure, or from the
    planform of the structure (preset / generated from the structural nodes) without a spline; ``modes`` then
    holds the control rotations only (``with_controls``) and ``names`` is empty.  ``control_linkN`` inputs are
    appended to the controls (``with_controls``)."""
    case = _build_case(v, base, need_aero=need_aero, with_controls=with_controls, need_modes=need_modes, log=log)
    if isinstance(case.extra, dict):
        from .atmosphere_spec import load
        case.extra["atmosphere"] = load(v, base)             # flaap.margin / nodal_loads take their air from it
        case.extra.setdefault("config_dir", Path(base))     # relative paths of gaf_file / aero_cache ... (aero_db)
    case = _link_controls(case, v, log) if with_controls else case
    if need_modes and v.get("model") in ("gust", "transient", "ase", "maneuver") \
            and (v.get("modes_select") is not None or v.get("modes_omit") is not None):
        from .flutter_ext import select_modes               # flutter calls it itself (stores on one side come first)
        case, *used = select_modes(case, v, log)
        case.extra["modes_in_use"] = tuple(used)
    _set_ground(case, v, log)
    from . import progress as _progress
    act = _progress.active()
    if act is not None:                                     # runner._run reads summary.model from this (model_facts)
        act.case = case
    return case


def _set_ground(case, v: dict, log=run_log):
    """``ground_height``: the ground plane z = -h of the method of images on the aero mesh (DLM / VLM)."""
    h = v.get("ground_height")
    if h in (None, "", "none") or case.mesh is None:
        return
    from ..errors import InputError
    meth, mesh = str(case.values.get("aero_method", "dlm")), case.mesh
    if meth != "dlm" or case.mach >= 1.0:
        raise InputError(f"ground_height is available with the subsonic lattice methods only (aero_method dlm, Mach below 1); "
                         f"this case uses {meth} at Mach {case.mach:g}.", field_name="ground_height",
                         hint="aero_method dlm" if case.mach < 1.0 else "a Mach number below 1")
    z = -float(h)
    low = float(mesh.corners[:, :, 2].min())
    if low <= z:
        raise InputError(f"ground_height {float(h):g} m puts the ground plane z = {z:g} m at or above the lowest aerodynamic "
                         f"box (z = {low:g} m).", field_name="ground_height", hint=f"a height above {-low:g} m")
    for m in (mesh, case.extra.get("aero_mesh_flat") if isinstance(case.extra, dict) else None):
        if m is not None:
            m.ground_z = z
    log(f"  ground effect: ground plane z = {z:g} m (images of the lifting surfaces), lowest box {low - z:.4g} m above it")


def _build_case(v: dict, base: Path, *, need_aero=True, with_controls=False, need_modes=True, log=run_log) -> Case:
    from ..aero.gaf import AeroModes, control_aero_mode
    from ..geometry import build_mesh
    if not need_modes and need_aero and surfaces_from_values(v) is not None:
        return _planform_case(v, surfaces_from_values(v), None, with_controls, log, base=base)
    progress_stage("Structure and modes")
    modal, surfs, bref0, spl, vis, extra = build_structure(v, base, log)
    _canonical_mode_labels(modal)
    if v.get("aero_deck") and need_aero:                   # Nastran aero cards (flaap.io.nastran_aero)
        from ..io.nastran_aero import prepare_deck
        extra["aero_deck"] = prepare_deck(v, _path(v, "aero_deck", base), log)
    if not need_modes and need_aero and "aero_deck" not in extra:
        return _rigid_case(v, modal, surfs, bref0, spl, vis, extra, with_controls, log, base=base)
    nodes0 = np.asarray(getattr(modal, "nodes", np.zeros((0, 3))), float)
    if str(v.get("structure", "")).lower() in FILE_MODE_STRUCTURES and nodes0.size:
        lo_, hi_ = structure_bbox(nodes0)
        ext = hi_ - lo_
        ls, ms = float(v.get("length_scale", 1.0)), float(v.get("mass_scale", 1.0))
        log(f"  structure bounding box {ext[0]:.4g} x {ext[1]:.4g} x {ext[2]:.4g} m (x, y, z; units "
            f"{v.get('units', 'not given')}, length_scale {ls:g}, mass_scale {ms:g})")
        if ls == 1.0 and float(ext.max()) > 200.0 and str(v.get("structure")).lower() != "legacy":
            log(f"  WARNING: the structure spans {float(ext.max()):.4g} length units - read as "
                "metres that is not an aircraft, the file is probably in mm (mm-tonne-s).  FLAAP works in SI: set "
                "units mm_tonne_s (= length_scale 0.001, mass_scale 1000), otherwise the aero geometry, "
                "k = omega b / V and the flutter result are wrong")
        elif float(ext.max()) < 0.05:
            log(f"  WARNING: the structure spans only {float(ext.max()) * 1000:.3g} mm - check units / length_scale")
        mi = structure_mass(v, base)
        if mi.get("solver") is not None:
            kg = structure_mass_kg(mi, ms)
            log(f"  structure mass (grid point weight table of the run): {mi['gpwg_mass']:.6g} input units x WTMASS "
                f"{mi['wtmass']:g} = {mi['solver']:.6g} solver mass units -> {kg:.5g} kg with mass_scale {ms:g}")
            if not 0.02 <= kg / max(float(ext.max()), 1e-9) ** 2 <= 5000.0:
                log(f"  WARNING: {kg:.4g} kg for a structure of {float(ext.max()):.4g} m is implausible - check the "
                    "mass unit (mm_tonne_s vs mm_kg_s differ by 1000)")
    if need_aero:
        modal = _select_parity(modal, v, extra, log)
    if v.get("rigid_body_axes") not in (None, "none"):
        from ..maneuver import body_axes_model
        kinds = v["rigid_body_axes"]
        kinds = [kinds] if isinstance(kinds, str) else [str(k) for k in kinds]
        ref = v.get("rigid_body_ref")
        if ref is not None:
            ref = [float(x) for x in (ref if isinstance(ref, list) else [ref])]
        try:
            modal = body_axes_model(modal, kinds, ref, float(v.get("rigid_hz", 0.5)),
                                    str(v.get("rigid_body_shapes", "ideal")), log)
        except InputError as exc:
            # the same words as the preflight; the Nastran advice only for a Nastran model
            hint, msg = exc.hint, exc.message.removeprefix("rigid_body_axes: ")
            if str(v.get("structure")) == "nastran" and "rigid-body modes" in exc.message:
                hint = ("Set Keep rigid-body modes (Nastran) to Yes for the free-free SOL 103 run of the aircraft "
                        "(rigid_modes true), or remove the rigid_body_axes line for a clamped model.")
            sets = _spc_sets_of(v, base) if "is not spanned" in exc.message else []
            if len(sets) > 1:
                # a half-model deck with one constraint set per half: which set leaves which motions free
                from ..io.nastran_fe import spc_sets_text
                fit = [s for s in sets if set(kinds) <= set(s["free"])]
                msg = f"{msg.rstrip('.')}. {spc_sets_text(sets)}" + (
                    f" Choose SPC {fit[0]['sid']} under “{words_spec.label('spc_set')}” for {', '.join(kinds)}." if fit else "")
                hint = f"spc_set {fit[0]['sid']}" if fit else hint
            raise InputError(f"{words_spec.label('rigid_body_axes')}: {msg}", field_name="rigid_body_axes",
                             hint=hint, caused_by=exc.caused_by) from None
        extra["body_axes"] = modal.extra["body_axes"]
    names = list(getattr(modal, "names", None) or modal.labels or [f"mode {i + 1}" for i in range(modal.M.shape[0])])
    if not need_aero:
        return Case(v, modal, None, None, bref0 or 1.0, float(v.get("mach", 0.0)), names, [], vis, extra)
    progress_stage("Aerodynamic mesh")
    mach = float(v.get("mach", 0.0))
    # aero_method auto (default): 3-D source-panel fuselage (zona6) when the model has one, else flat DLM.
    # Resolved here, in the values the routes read, so no solver ever sees "auto".
    auto_am = v.get("aero_method", "auto") == "auto"
    if auto_am:
        extra["aero_method_auto"] = True                       # mach_list: method per Mach (aero_db.mach_case)
        from .auto_aero import auto_method_for_mach, auto_method_note
        no_aero = v.get("model") == "modal"                 # modal: the aero mesh is only drawn, no solve
        v["aero_method"] = ("zona7" if mach > 1.0 else "dlm") if no_aero else auto_method_for_mach(mach)
        if v["aero_method"] in ("sonic", "zona7") and not no_aero:
            if spl == "demo" or (spl == "legacy" and "surface1" not in v):
                raise InputError(f"{words_spec.label('aero_method')} auto at {words_spec.label('mach')} {mach:g} selects "
                                 f"{v['aero_method']}, which needs the box mesh of a surface row or of a structure planform, not the "
                                 f"fixed aero mesh of the {spl} model.", field_name="surface1",
                                 hint="surface1 wing, 0, 0, 0, 1.0, 0.3, 4.0, 0, 0.6, 4, 6")
            log("  " + auto_method_note(mach))
    controls = []
    if (spl == "demo" or (spl == "legacy" and "surface1" not in v)) and any(jig_entries(v).values()):
        raise ValueError("incidenceN / twistN / airfoilN / twist_axisN need surfaces built by FLAAP (surfaceN or "
                         f"a planform from the structure), not the fixed {spl} aero mesh")
    given_bodies = [k for k in v if k[:4] == "body" and k[4:].isdigit()]
    if spl == "demo":                                      # demo aircraft: modes already built
        mesh, modes = extra["demo"]
        n = modal.M.shape[0]
        controls = list(modes.names[n:])
        if not with_controls:
            modes = modes.select(range(n))
            controls = []
        if mach < 1.0 and (v.get("aero_method") == "zona6" or (given_bodies and auto_am)):
            v["aero_method"] = "zona6"                     # bodyN on the fixed demo mesh: fixed source-panel bodies
            extra["zona6"] = build_bodies(v, [], modal, mesh, log, base)
        return Case(v, modal, mesh, modes, float(v.get("bref", bref0)), mach, names, controls, vis, extra)
    if spl == "legacy" and "surface1" not in v and given_bodies and (auto_am or v.get("aero_method") == "zona6"):
        raise ValueError(f"{', '.join(given_bodies)}: the fixed aero mesh of a legacy deck takes no zona6 bodies; "
                         "give surfaceN for the lifting surfaces, or drop the bodyN keys")
    if spl == "legacy" and "surface1" not in v:
        from ..io.legacy import legacy_aero
        am = legacy_aero(extra["legacy_case"], modal, v.get("spline", "auto") if v.get("spline") != "auto"
                         else "legacy", v.get("mach"))
        return Case(v, modal, am.mesh, am.modes, am.bref, am.mach, names, [], vis, extra)
    user = surfaces_from_values(v)
    if "aero_deck" in extra:                               # CAERO1 panels of the deck replace surfaceN / auto
        from ..io.nastran_aero import scaled_surfaces
        user = scaled_surfaces(extra["aero_deck"], float(v.get("length_scale", 1.0)))
    inherited = False
    if user is not None:
        if surfs is not None and v.get("spline_scope") != "global":
            # surfaces made editable from the auto planform (Studio): a user surface named like an auto part
            # keeps that part's structural nodes, so its spline stays on its own part
            own = {sf.name: getattr(sf, "struct_nodes", None) for sf in surfs}
            kinds = {sf.name: getattr(sf, "kind", None) for sf in surfs}
            cnodes = {sf.name: getattr(sf, "control_nodes", None) for sf in surfs}
            for sf in user:
                if own.get(sf.name) is not None:
                    sf.struct_nodes = own[sf.name]
                    sf.kind = kinds.get(sf.name)
                    if cnodes.get(sf.name):
                        sf.control_nodes = cnodes[sf.name]
            inherited = all(getattr(sf, "struct_nodes", None) is not None for sf in user)
            if inherited:
                log("  user surfaces match the auto-generated parts: each keeps the structural nodes of its part")
        surfs = user
        if v.get("align_controls"):
            from .auto_aero import aligned_spacing
            for sf in surfs:
                if sf.control_surfaces:
                    sf.chord_spacing, sf.span_spacing = aligned_spacing(sf)
                    log(f"  align_controls: {sf.name} box edges on the hinge / eta lines -> "
                        f"{sf.nchord} x {sf.nspan} boxes")
    elif surfs is not None:
        add_controls(surfs, v)
        if v.get("structure") in _AUTO_SURFACE_STRUCTURES:
            log("  aero planform generated from the structural nodes: " + "; ".join(
                f"{sf.name} LE ({sf.root_le[0]:.4g}, {sf.root_le[1]:.4g}, {sf.root_le[2]:.4g}) c {sf.root_chord:.4g}"
                f" -> ({sf.tip_le[0]:.4g}, {sf.tip_le[1]:.4g}, {sf.tip_le[2]:.4g}) c {sf.tip_chord:.4g}"
                for sf in surfs))
    else:
        raise InputError("There is no aero surface: the structural nodes give no planform (a stick or beam model, or "
                         "no span along y). Give the lifting surface as a surface row.", field_name="surface1",
                         hint="surface1 wing, 0, 0, 0, 1.0, 0.3, 4.0, 0, 0.6, 4, 6   # name, xr, yr, zr, c_root, xt, yt, "
                         "zt, c_tip, nchord, nspan")
    if (v.get("align_controls") is not False and str(v.get("spline_parts", "separate")) != "joined"
            and "aero_deck" not in extra and "nastran_fe" in extra
            and (spl if v.get("spline", "auto") == "auto" else v["spline"]) in ("ips", "fps", "tps", "rbf")):
        from .spline_parts import align_boxes                 # hinge line of a flap / aileron of the FE model
        align_boxes(surfs, v, extra, modal, log)
    body_plates = []
    if auto_am:
        import re
        plates = [sf for sf in surfs if getattr(sf, "kind", None) == "body"
                  and getattr(sf, "struct_nodes", None) is not None] if v.get("body_auto", True) else []
        given = [k for k in v if re.fullmatch(r"body\d+", k)]
        if mach < 1.0 and (given or (plates and len(plates) < len(surfs))):
            v["aero_method"] = "zona6"
            how = ("by slender-body theory" if str(v.get("body_method") or "").lower() == "slender"
                   else "as a closed 3-D source-panel body")
            log(f"  aero_method auto -> zona6: fuselage modelled {how} "
                f"({', '.join(sf.name for sf in plates) or ', '.join(given)}) with DLM lifting surfaces "
                "(aero_method dlm for the flat-plate fuselage)")
        elif mach < 1.0:
            log("  aero_method auto -> dlm (no fuselage found)")
    # bodies from Mach 1 up (aero.supersonic_body): bodyN rows with zona7 / sonic; the fuselage plates of the structure
    # with aero_method auto (as below Mach 1) or when body_auto asks for it
    high = str(v.get("aero_method")) in ("zona7", "sonic") and mach >= 1.0 and v.get("model") != "modal"
    corrected = v.get("aic_correction") not in (None, "none") or "zona7_fixed_cylinder" in v or \
        v.get("thickness_section") is not None
    if (v.get("aero_method") == "zona6" and v.get("body_auto", True)) or (
            high and not corrected and v.get("body_auto", auto_am)):
        body_plates = [sf for sf in surfs if getattr(sf, "kind", None) == "body"
                       and getattr(sf, "struct_nodes", None) is not None]
        if body_plates and len(body_plates) < len(surfs):
            surfs = [sf for sf in surfs if sf not in body_plates]
            if high:
                log(f"  fuselage ({', '.join(sf.name for sf in body_plates)}) modelled as a body at Mach {mach:g} "
                    "(body_auto no keeps flat panels)")
        else:
            body_plates = []
    if v.get("aero_method") == "zona6":
        surfs = carry_through_surfaces(surfs, v, log)          # body_carry auto (ZAERO CAERO7 ATTCHR)
    align_wakes(surfs, v, log, deck=extra.get("aero_deck") is not None)
    apply_jig(surfs, v, base, log)
    mesh = build_mesh(surfs, v.get("symmetry", "none"))
    _warn_half_without_image(mesh, v, log)
    _note_near_wake(mesh, v, log)
    if "mach_list" in v and (auto_am or v.get("aero_method") == "zona7"):
        extra["aero_mesh_flat"] = mesh            # aero_db.mach_case: dlm / sonic / zona7 mesh of another Mach
    mesh = zona7_mesh(mesh, v, log)
    mesh = section_thickness_mesh(mesh, v, base, log, extra.get("aero_deck"))
    if getattr(extra.get("aero_deck"), "piston", None):    # CAERO5 / PAERO5 thickness, incidence and sweep
        from ..io.nastran_supersonic import piston_mesh
        mesh = piston_mesh(extra["aero_deck"], mesh, v, log)
    if v.get("gust_x0") is not None:                       # gust reference point (gust route; gaf.gust_origin)
        from .gust_spec import gust_x0_value
        x0 = gust_x0_value(v, extra.get("aero_deck"))
        if x0 is not None:
            for m in (mesh, extra.get("aero_mesh_flat")):
                if m is not None:
                    m.gust_x0 = x0
            xmin = float(mesh.corners[:, :, 0].min())
            vel = float(v.get("velocity") or 0.0)
            log(f"  gust_x0 {v['gust_x0']}: gust front at x = {x0:.6g} m at t = 0 (most upstream box corner x = "
                f"{xmin:.6g} m" + (f": the gust reaches the boxes {(xmin - x0) / vel:+.4g} s later than with the "
                                   "default" if vel > 0 else "") + ")")
            if str(v.get("aero_method")) not in ("dlm", "sonic", "zona7", "tsd"):
                log(f"  WARNING gust_x0 is not used by aero_method {v.get('aero_method')}: its gust column keeps the "
                    "gust front at the most upstream box")
            if x0 > xmin + 1e-9:
                log(f"  WARNING gust_x0 lies {x0 - xmin:.4g} m downstream of the most upstream box: those boxes see the "
                    "gust before t = 0 (a time advance; the RFA of the gust column fits it only approximately)")
            deck = extra.get("aero_deck")
            if str(v["gust_x0"]).strip().lower() == "deck" and deck is not None and vel > 0:
                ls_ = float(v.get("length_scale", 1.0))
                for sid, g in sorted(deck.gusts.items()):
                    if g.get("v") and abs(g["v"] * ls_ - vel) > 1e-3 * vel:
                        log(f"  WARNING GUST {sid} V = {g['v'] * ls_:.6g} m/s, the config velocity is {vel:.6g} m/s")
                    log(f"  GUST {sid}: WG x V = {g['wg'] * (g['v'] or 0.0) * ls_:.6g} m/s x the deck's load "
                        "function (not read: gust_shape / gust_velocity define the gust here)")
    if v.get("aero_method") == "zona6" or (
            high and (body_plates or any(k[:4] == "body" and k[4:].isdigit() for k in v))):
        extra["zona6"] = build_bodies(v, body_plates, modal, mesh, log, base)
    kind = v.get("spline", "auto")
    kind = spl if kind == "auto" else kind
    if "aero_deck" in extra:                               # AESURF / W2GJ on the boxes; SPLINE1/2/4 plan
        from ..io.nastran_aero import apply_to_mesh
        apply_to_mesh(extra["aero_deck"], mesh, float(v.get("length_scale", 1.0)), log)
        plan = ("nastran", None, None)
    elif kind == "beam":
        plan = ("beam", kind, None)
    elif (len(mesh.surfaces) > 1 or "spline_bulk" in v) and (v.get("spline_scope") == "surface" or (
            v.get("spline_scope") is None and (user is None or inherited)
            and all(getattr(sf, "struct_nodes", None) is not None for sf in surfs))):
        if v.get("spline_scope") is None:
            log("  spline: one spline per auto-generated surface on the nodes of its own part "
                "(spline_scope global to override)")
        sets = None
        if "spline_bulk" in v:
            from ..io.nastran import read_spline_sets
            sets = read_spline_sets(str(_path(v, "spline_bulk", base)))
            log(f"  spline_bulk: {len(sets)} SPLINE set(s) read")
        plan = ("surface", "ips" if kind == "legacy" else kind, sets)
    else:
        plan = ("global", "ips" if kind == "legacy" else kind, None)
    from .spline_guard import PLANAR_KINDS, _notice, resolve_spline_plan          # non-coplanar surfaces: no planar spline across them
    plan = resolve_spline_plan(plan, mesh, modal, v, log)
    extra["spline_plan"] = plan
    if plan[0] in ("global", "surface") and plan[1] in PLANAR_KINDS and plan[2] is None:
        from .spline_parts import find_parts, notice_text      # a flap / aileron that hangs on a hinge line
        extra["spline_parts"] = parts = find_parts(extra, modal, mesh, float(v.get("spline_tol", 0.15)))
        if parts is not None:
            _notice("CFG-SPLINE-004", notice_text(parts, str(v.get("spline_parts", "separate")) == "joined"), log)
    progress_stage("Structure-aero coupling")
    modes = elastic_aero_modes(plan, mesh, modal, v, names, extra, log)
    if v.get("hinge_dof") not in (None, "none", "", []):
        from ..hinge import hinge_matrices, hinge_specs
        specs = hinge_specs(v, list(mesh.control))
        C0 = modal.C() if callable(modal.C) else modal.C
        Ma, Ka, Ca, cols, info = hinge_matrices(mesh, modes, specs, np.asarray(modal.M, float),
                                                np.asarray(modal.K, float), np.asarray(C0, float),
                                                str(v.get("control_hinge_axis", "streamwise")), log)
        modes = modes + cols
        names = names + list(cols.names)
        extra["hinge_MKC"] = (Ma, Ka, Ca)
        extra["hinge"] = info
    if with_controls:
        for cname in mesh.control:
            if any(h["name"] == cname for h in extra.get("hinge", [])):
                continue                                   # already an elastic DOF
            modes = modes + control_aero_mode(mesh, cname, str(v.get("control_hinge_axis", "streamwise")))
            controls.append(cname)
    bref = float(v["bref"]) if "bref" in v else bref0
    if bref is None:                                    # b = c_ref / 2 with c_ref = MAC of the main wing
        bref, how = auto_bref(surfs)
        log(f"  bref = {bref:.4g} m (auto: MAC / 2 of {how}; give bref to override)")
    if user is None:                     # surfaceN planforms are checked in the preflight (numerics_rules)
        _mesh_notes(mesh, v, bref, mach, log)
    return Case(v, modal, mesh, modes, bref, mach, names, controls, vis, extra)


_MESH_UNSTEADY = ("flutter", "gust", "ase", "freeplay", "aero", "maneuver")


def _mesh_notes(mesh, v: dict, bref: float, mach: float, log=run_log):
    """DLM box-mesh rules (:func:`flaap.aero.mesh_check.dlm_mesh_checks`, CFG-MESH-00x) for planforms that do
    not come from ``surfaceN`` keys (presets, planforms generated from the structure): logged and recorded as
    FlaapWarning / FlaapNotice, so they reach the results' warnings / notices."""
    model = str(v.get("model", ""))
    if v.get("aero_method") not in ("dlm", "zona6") or mach >= 1.0 or v.get("gaf_file") \
            or model not in _MESH_UNSTEADY + ("trim",):
        return
    from ..aero.mesh_check import dlm_mesh_checks
    from ..notices import warn
    steady = model == "trim" or (model == "aero" and str(v.get("mode", "")) == "steady")
    try:
        kmax = None if steady else float(np.max(k_values(v)))
        notes = dlm_mesh_checks(mesh, kmax, float(bref))
    except Exception as exc:              # a check must never stop a run
        log(f"  (box-mesh check skipped: {exc})")
        return
    for level, code, msg, _ in notes:
        log(f"  {'WARNING' if level == 'warning' else 'note'} {code}: {msg}")
        warn(f"{code}: {msg}", notice=level != "warning")


def elastic_aero_modes(plan, mesh, modal, v: dict, names, extra: dict, log=run_log):
    """Mode shapes of ``modal`` on the aero mesh, splined as ``plan`` = (how, kind, sets) says
    (``Case.extra["spline_plan"]``, set by :func:`build_case`).  ``how``: ``beam`` (beam spline on all nodes),
    ``surface`` (one spline per auto-generated surface on its own nodes) or ``global`` (one surface spline on
    a planform subset of the nodes).  Used again by :mod:`flaap.margin` for a new modal model on the same
    mesh; inside :func:`flaap.structures.spline.spline_cache` the spline matrices are reused."""
    from ..aero.gaf import AeroModes
    from ..structures.spline import beam_spline
    how, kind, sets = plan
    if how == "nastran":                                   # aero_deck SPLINE1 / SPLINE2 / SPLINE4 cards
        from ..io.nastran_aero import deck_spline_modes
        return _attach_overwrite(deck_spline_modes(mesh, modal, extra["aero_deck"], names,
                                                   float(v.get("length_scale", 1.0)), extra, log),
                                 mesh, modal, v, log)
    free = splined_boxes(mesh, v)                            # attachN surfaces take no part in the spline
    if free is not None and not free.any():
        zero = (np.zeros((mesh.n, modal.shapes.shape[2])) for _ in range(3))
        return _attach_overwrite(AeroModes(*zero, list(names)), mesh, modal, v, log)
    if how == "beam":
        snodes, vecs = _spline_subset(modal, extra, len(modal.nodes))
        return _attach_overwrite(AeroModes.from_spline(beam_spline(mesh, snodes), vecs, names), mesh, modal, v, log)
    if how == "beam_surface":                              # spline_guard: stick model on non-flat surfaces
        from .spline_guard import beam_surface_spline
        return _attach_overwrite(AeroModes.from_spline(
            beam_surface_spline(mesh, modal.nodes, float(v.get("spline_tol", 0.15)), free,
                                extra.get("spline_leave", ())), modal.dof_vectors(), names),
            mesh, modal, v, log)
    _note_spline_rotations(modal, extra)
    if how == "surface":
        return _surface_scope_modes(mesh, modal, kind, v, names, log, sets, extra=extra)
    if kind == "volume":                                   # 3-D subset: a planform subset drops a fin
        from .spline_guard import volume_subset
        snodes, vecs = volume_subset(modal, extra, log=log)
        return _attach_overwrite(AeroModes.from_spline(_plate_spline(mesh, snodes, kind, extra, log, free), vecs, names),
                                 mesh, modal, v, log)
    parts = (extra or {}).get("spline_parts")
    if parts is not None and str(v.get("spline_parts", "separate")) != "joined":
        return _attach_overwrite(_parts_modes(parts, mesh, modal, kind, names, extra, log), mesh, modal, v, log)
    snodes, vecs = _spline_subset(modal, extra)
    if snodes.shape[0] < modal.nodes.shape[0]:
        log(f"  spline: {snodes.shape[0]} of {modal.nodes.shape[0]} structural nodes (planform subset)")
    return _attach_overwrite(AeroModes.from_spline(_plate_spline(mesh, snodes, kind, extra, log, free), vecs, names),
                             mesh, modal, v, log)


def _parts_modes(parts, mesh, modal, kind, names, extra, log=run_log):
    """One global plan, but the boxes over each part that hangs on a hinge line use the nodes of that part only
    (:mod:`flaap.launcher.spline_parts`)."""
    from ..aero.gaf import AeroModes
    from .spline_parts import split
    sub = spline_subset_mask(modal, extra)
    idx = np.arange(len(modal.nodes)) if sub is None else np.where(sub)[0]
    few = [r for r in range(len(parts.regions) + 1) if (parts.node_label[idx] == r).sum() < 40]
    if few:                                                  # a small part keeps all its nodes (up to 250)
        more = [n[::max(1, len(n) // 250)] for r in few if len(n := np.where(parts.node_label == r)[0])]
        idx = np.unique(np.concatenate([idx, *more]))
    out = [np.zeros((mesh.n, modal.shapes.shape[2])) for _ in range(3)]
    for r, m, nodes in split(parts, parts.boxes(mesh), idx):
        what = "main part" if r == 0 else f"hinged part {r}"
        op = _plate_spline(mesh, modal.nodes[nodes], kind, extra, log, m, what)
        for a, b in zip(out, op.modal(modal.shapes[nodes])):
            a[m] = b[m]
        log(f"  spline[{what}]: {nodes.size} structural nodes, {int(m.sum())} boxes")
    return AeroModes(*out, list(names))


def _note_spline_rotations(modal, extra: dict):
    """Record once (in ``extra``, from the real modal model) whether the mode shapes carry rotations; the
    nodal-load probes (:mod:`flaap.nodal_loads`) re-spline unit DOF vectors and must make the same choice."""
    if extra is not None and "spline_rotations" not in extra:
        from ..structures.spline import rotations_present
        nodes = np.asarray(modal.nodes, float)
        ext = float(np.max(np.ptp(nodes, axis=0))) if nodes.shape[0] > 1 else 1.0
        extra["spline_rotations"] = rotations_present(modal.shapes, ext)


def _plate_spline(mesh, nodes, kind, extra, log=run_log, box_mask=None, label="", **options):
    """Plate spline, switched to a beam spline along the node line for collinear nodes with rotations
    (:func:`flaap.structures.spline.plate_or_line_spline`); the notice is raised once per case as a
    :class:`flaap.notices.FlaapNotice` (the launcher logs it and writes it to ``results.txt``).
    ``options``: ``dz`` (smoothing), ``radius`` (support of ``wf0`` / ``wf2``), ``plate_mesh`` and ``slopes``
    (finite plate)."""
    from ..structures.spline import plate_or_line_spline
    rot = None if extra is None else extra.get("spline_rotations")
    op, note = plate_or_line_spline(mesh, nodes, kind, box_mask, rotations=rot, label=label, **options)
    if note and extra is not None and note not in extra.setdefault("spline_notices", []):
        from ..notices import warn
        extra["spline_notices"].append(note)
        warn(note, notice=True)
    return op


class _PlanModeSet:
    """The case's own spline (``Case.extra["spline_plan"]``, :func:`elastic_aero_modes`) evaluated at
    arbitrary points of the (planar) aero surface: TSD mode functions ``f(x, y) -> (h, dh/dx)`` identical to
    the DLM ``h_c`` / ``hx_c`` at the box control points, so a beam / stick model keeps its torsion (beam or
    line-beam spline with the nodal rotations) instead of an IPS fit of ``uz`` alone (audit A3/U1).  The
    points form a proxy mesh with the median normal, dihedral and strip chord of the real one (the chord
    drives the collinear-node test of :func:`flaap.structures.spline.plate_or_line_spline`)."""

    def __init__(self, case):
        from ..structures.spline import _strip_chord
        m = case.mesh
        self.case = case
        self.z0 = float(np.median(m.colloc[:, 2]))
        nrm = np.median(np.asarray(m.normal, float), axis=0)
        self.normal = nrm / np.linalg.norm(nrm)
        self.gamma = float(np.median(m.gamma))
        self.chord = _strip_chord(m, np.ones(m.n, bool))
        self.region = np.asarray(m.corners, float).reshape(-1, 3)      # the finite plate covers the whole wing
        self._cache = {}

    def mats(self, x, y):
        from types import SimpleNamespace
        pts = np.column_stack([np.ravel(x), np.ravel(y), np.full(np.size(x), self.z0)])
        key = (pts.shape, hash(pts.tobytes()))
        if key not in self._cache:
            if len(self._cache) > 8:
                self._cache.clear()
            P = pts.shape[0]
            proxy = SimpleNamespace(n=P, colloc=pts, force_point=pts, normal=np.tile(self.normal, (P, 1)),
                                    gamma=np.full(P, self.gamma), chord=np.full(P, self.chord),
                                    strip_id=np.arange(P), spline_region=self.region)
            c = self.case
            md = elastic_aero_modes(c.extra["spline_plan"], proxy, c.modal, c.values, list(c.names), c.extra,
                                    log=lambda *a, **k: None)
            self._cache[key] = (md.h_c, md.hx_c)
        return self._cache[key]


class _PlanMode:
    def __init__(self, owner, col):
        self.owner, self.col = owner, col

    def __call__(self, x, y):
        x, y = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float))
        h, hx = self.owner.mats(x, y)
        return h[:, self.col].reshape(x.shape), hx[:, self.col].reshape(x.shape)


def tsd_mode_funcs(case):
    """``(funcs, names)``: TSD structural mode functions from the case's spline plan (see
    :class:`_PlanModeSet`); a case without a plan falls back to :func:`flaap.aero.tsd.modes_from_structure`
    (IPS of ``uz`` on the planform node subset)."""
    plan = (case.extra or {}).get("spline_plan")
    if plan is None:
        from ..aero.tsd import modes_from_structure
        return modes_from_structure(case.modal, node_idx=spline_subset_mask(case.modal, case.extra))
    if plan[0] in ("surface", "beam_surface"):
        raise InputError("The TSD method needs one spline over the whole wing, not one spline per surface.",
                         field_name="spline_scope", hint="spline_scope global")
    ms = _PlanModeSet(case)
    return [_PlanMode(ms, j) for j in range(len(case.names))], list(case.names)


def _control_modes(v, mesh, with_controls):
    """Empty mode set plus, with ``with_controls``, one rigid rotation column per control surface."""
    from ..aero.gaf import AeroModes, control_aero_mode
    z = np.zeros((mesh.n, 0))
    modes, controls = AeroModes(z, z.copy(), z.copy(), []), []
    if with_controls:
        for cname in mesh.control:
            modes = modes + control_aero_mode(mesh, cname, str(v.get("control_hinge_axis", "streamwise")))
            controls.append(cname)
    return modes, controls


def _planform_case(v, surfs, bref0, with_controls, log, modal=None, vis=None, extra=None, base=None):
    """Rigid aerodynamics: aero mesh from the planform only, no spline and no mode shapes."""
    from ..geometry import build_mesh
    progress_stage("Aerodynamic mesh")
    if v.get("align_controls"):
        from .auto_aero import aligned_spacing
        for sf in surfs:
            if sf.control_surfaces:
                sf.chord_spacing, sf.span_spacing = aligned_spacing(sf)
                log(f"  align_controls: {sf.name} box edges on the hinge / eta lines -> "
                    f"{sf.nchord} x {sf.nspan} boxes")
    align_wakes(surfs, v, log)
    apply_jig(surfs, v, base, log)
    mesh = build_mesh(surfs, v.get("symmetry", "none"))
    _warn_half_without_image(mesh, v, log)
    _note_near_wake(mesh, v, log)
    mesh = zona7_mesh(mesh, v, log)
    mesh = section_thickness_mesh(mesh, v, base, log)
    modes, controls = _control_modes(v, mesh, with_controls)
    bref = float(v["bref"]) if "bref" in v else bref0
    if bref is None:
        bref, how = auto_bref(surfs)
        log(f"  bref = {bref:.4g} m (auto: MAC / 2 of {how}; give bref to override)")
    return Case(v, modal, mesh, modes, bref, float(v.get("mach", 0.0)), [], controls, vis or {}, extra or {})


def _rigid_case(v, modal, surfs, bref0, spl, vis, extra, with_controls, log, base=None):
    """``build_case(need_modes=False)`` with a structure: the planform of the structure (preset, or generated
    from the structural nodes) gives the aero mesh; no spline, no elastic modes."""
    progress_stage("Aerodynamic mesh")
    if (spl == "demo" or (spl == "legacy" and surfs is None)) and any(jig_entries(v).values()):
        raise ValueError("incidenceN / twistN / airfoilN / twist_axisN need surfaces built by FLAAP (surfaceN or "
                         f"a planform from the structure), not the fixed {spl} aero mesh")
    if spl == "demo":
        mesh, _ = extra["demo"]
        modes, controls = _control_modes(v, mesh, with_controls)
        return Case(v, modal, mesh, modes, float(v.get("bref", bref0 or 1.0)), float(v.get("mach", 0.0)), [],
                    controls, vis, extra)
    if spl == "legacy" and surfs is None:
        from ..io.legacy import legacy_aero
        am = legacy_aero(extra["legacy_case"], modal, "legacy", v.get("mach"))
        modes, controls = _control_modes(v, am.mesh, with_controls)
        return Case(v, modal, am.mesh, modes, am.bref, float(v.get("mach", am.mach)), [], controls, vis, extra)
    if surfs is None:
        raise InputError("There is no aero surface: the structural nodes give no planform (a stick or beam model, or "
                         "no span along y). Give the lifting surface as a surface row.", field_name="surface1",
                         hint="surface1 wing, 0, 0, 0, 1.0, 0.3, 4.0, 0, 0.6, 4, 6   # name, xr, yr, zr, c_root, xt, yt, "
                         "zt, c_tip, nchord, nspan")
    add_controls(surfs, v)
    if v.get("structure") in _AUTO_SURFACE_STRUCTURES:
        log("  aero planform generated from the structural nodes: " + "; ".join(
            f"{sf.name} LE ({sf.root_le[0]:.4g}, {sf.root_le[1]:.4g}, {sf.root_le[2]:.4g}) c {sf.root_chord:.4g}"
            f" -> ({sf.tip_le[0]:.4g}, {sf.tip_le[1]:.4g}, {sf.tip_le[2]:.4g}) c {sf.tip_chord:.4g}"
            for sf in surfs))
    else:
        log(f"  aero planform of the structure preset {v.get('structure')}: "
            + ", ".join(sf.name for sf in surfs) + " (no spline: rigid aerodynamics)")
    return _planform_case(v, surfs, bref0, with_controls, log, modal, vis, extra, base=base)


def auto_bref(surfs) -> tuple[float, str]:
    """Reference semi-chord b = MAC / 2 of the main wing: surfaces of kind 'wing' (auto planform) or named
    wing*, else every surface that is not a body / tail / fin, else all surfaces.  A fuselage plate (chord =
    fuselage length) or a tail must not enter the reference chord: k = omega b / V would be wrong."""
    from ..geometry import mean_aerodynamic_chord

    def kind(sf):
        k = getattr(sf, "kind", None)
        if k:
            return str(k).lower()
        n = str(sf.name).lower()
        for key in ("body", "fuselage", "tail", "fin", "canard", "stab", "rudder"):
            if key in n:
                return "body" if key in ("body", "fuselage") else "tail"
        return "wing" if n.startswith("wing") else "other"

    ks = [kind(sf) for sf in surfs]
    for pick, how in ((("wing",), "the wing surface(s)"), (("wing", "other"), "the lifting surfaces without body / tail"),
                      (None, "all aero surfaces")):
        sel = [sf for sf, k in zip(surfs, ks) if pick is None or k in pick]
        if sel:
            return 0.5 * mean_aerodynamic_chord(sel), how + " " + ", ".join(sf.name for sf in sel)
    return 1.0, "default"


def k_values(v: dict) -> np.ndarray:
    if "k_list" in v:
        kl = v["k_list"]
        k = np.atleast_1d(np.asarray(kl if isinstance(kl, list) else [kl], float))
        ks = np.sort(k)                         # the GAF interpolation needs increasing, distinct k
        if ks.size > 1 and np.any(np.diff(ks) <= 1e-12 * max(1.0, float(np.abs(ks).max()))):
            raise InputError(f"{words_spec.label('k_list')} has a value more than once.", field_name="k_list",
                             hint="k_list 0.01, 0.1, 0.5, 1.0")
        if np.any(ks < 0):
            raise InputError(f"{words_spec.label('k_list')} has a negative value; reduced frequencies are 0 or larger.",
                             field_name="k_list", hint="k_list 0.01, 0.1, 0.5, 1.0")
        return ks
    kmax, nk = float(v.get("kmax", 2.0)), int(v.get("nk", 20))
    return np.r_[0.0, np.geomspace(min(0.01, kmax / 100), kmax, nk - 1)]


GUST_PHASE_STEP = 1.5          # rad between neighbouring tabulated k over the length of the aircraft
GUST_K_MOST = 60               # most reduced frequencies of a list that is filled up for a gust


def case_k_values(case) -> np.ndarray:
    """The reduced frequencies of a case.  A gust reaches the rear of the aircraft with the phase
    ``exp(-i k (x - x0) / b)``: without a ``k_list`` of the user, points are added where the automatic list
    leaves steps that turn it by more than GUST_PHASE_STEP (a long aircraft with a tail).  Not for the TSD
    solver, whose time grows with every point; the run then warns (runner._note_gust_phase)."""
    v = case.values
    k = k_values(v)
    if v.get("model") != "gust" or "k_list" in v or v.get("aero_method") == "tsd" or not getattr(case.mesh, "n", 0):
        return k
    x = case.mesh.colloc[:, 0]
    length = float(x.max() - x.min())
    if length <= 0.0:
        return k
    step = GUST_PHASE_STEP * float(case.bref) / length
    parts = np.maximum(1, np.ceil(np.diff(k) / step - 1e-9)).astype(int)
    if 1 + parts.sum() > GUST_K_MOST:
        return k
    return np.r_[k[0], np.concatenate([np.linspace(a, b, n + 1)[1:] for a, b, n in zip(k[:-1], k[1:], parts)])]


def density(v: dict) -> float:
    from ..atmosphere import isa
    if "density" in v:
        return float(v["density"])
    return isa(float(v.get("altitude", 0.0)), float(v.get("isa_delta_temp", 0.0) or 0.0)).density


def velocity_range(v: dict, key="velocities", default=(10.0, 300.0, 146)) -> np.ndarray:
    r = v.get(key, list(default))
    return np.linspace(float(r[0]), float(r[1]), int(r[2]))


def tsd_thickness(name):
    from ..aero import tsd
    name = str(name or "flat").lower()
    if name in ("flat", "none", "0"):
        return None
    if name == "naca65a004":
        return tsd.naca65a004()
    if name.startswith("naca") and name[4:].isdigit():
        return tsd.naca4_thickness(int(name[-2:]) / 100.0)
    if name.startswith("biconvex"):
        return tsd.parabolic_arc(float(name[8:]) / 100.0)
    raise InputError(f"{words_spec.label('tsd_thickness')} '{name}' is not known.", field_name="tsd_thickness",
                     hint="tsd_thickness naca64a006   # or: biconvex6, none")


def tsd_camber(name):
    """``flat`` / ``none`` -> None; ``naca2412`` (or ``naca24``) -> NACA 4-digit mean line."""
    from ..aero.tsd_lifting import naca4_camber
    name = str(name or "flat").lower()
    if name in ("flat", "none", "0"):
        return None
    d = name[4:] if name.startswith("naca") else ""
    if d.isdigit() and len(d) in (2, 4):
        m, p = int(d[0]) / 100.0, int(d[1]) / 10.0
        if m == 0:
            return None
        if p == 0:
            raise InputError(f"{words_spec.label('tsd_camber')} '{name}' has camber but no camber position.",
                             field_name="tsd_camber", hint="tsd_camber naca2412")
        return naca4_camber(m, p)
    raise InputError(f"{words_spec.label('tsd_camber')} '{name}' is not known.", field_name="tsd_camber",
                     hint="tsd_camber naca2412   # or: flat")


def _tsd_is_file(name) -> bool:
    """tsd_thickness / tsd_camber value that is a section file (anything but the analytic names)."""
    from ..aero.sections import is_analytic_name
    return name is not None and not is_analytic_name(name)


def deck_section_pairs(deck, key: str) -> dict:
    """``{surface name: (root, tip) Section}`` of the PAFOIL7 cards of the ZAERO deck ``deck``, for ``key deck``."""
    own = getattr(deck, "sections", None)
    if not own:
        from ..errors import InputError
        raise InputError(f"{key} deck needs a ZAERO deck in aero_deck whose CAERO7 cards name a PAFOIL7 card",
                         field_name=key, hint=f"{key} " + ("naca0004" if key == "thickness_section" else "0 naca0012"))
    return own


def with_deck_sections(v, case, surface):
    """``v`` with the word ``tsd_sections deck`` replaced by the sections of the panels of ``surface``."""
    from ..aero.sections import from_deck, panel_field
    if not from_deck(v.get("tsd_sections")):
        return v
    own = deck_section_pairs(case.extra.get("aero_deck"), "tsd_sections")
    names = [p.name for p in (getattr(surface, "panels", None) or [surface])]
    if not any(n in own for n in names):
        from ..errors import InputError
        raise InputError(f"tsd_sections deck: no PAFOIL7 card belongs to {', '.join(names)} (CAERO7 cards with one: "
                         f"{', '.join(own)})", field_name="tsd_sections", hint="tsd_sections 0 naca0012")
    return dict(v, tsd_sections=panel_field(surface, own))


def tsd_section_field(v, base_dir=None):
    """The TSD sections of a config as a ``SectionField``, or None while only analytic names are given
    (``tsd_thickness`` / ``tsd_camber``: the solvers then take ``thickness=`` / ``camber=`` as before).

    ``tsd_sections`` (pairs span fraction / section) or a section file in ``tsd_thickness`` (its thickness) and / or
    ``tsd_camber`` (its mean line) give a field; relative paths are taken from ``base_dir`` (the config folder).
    With ``tsd_sections`` the route default of ``tsd_thickness`` is not used."""
    from ..aero import sections as sec
    if isinstance(v.get("tsd_sections"), sec.SectionField):      # with_deck_sections
        return v["tsd_sections"]
    if v.get("tsd_sections") is not None:
        return sec.parse_sections_spec(v["tsd_sections"], base_dir)
    th, cam = v.get("tsd_thickness"), v.get("tsd_camber")
    if not (_tsd_is_file(th) or _tsd_is_file(cam)):
        return None
    t = sec.load_section(th, base_dir).thickness if _tsd_is_file(th) else tsd_thickness(th)
    c = sec.load_section(cam, base_dir).camber if _tsd_is_file(cam) else tsd_camber(cam)
    name = "+".join(str(x) for x in (th, cam) if x is not None and str(x).lower() not in ("flat", "none", "0"))
    return sec.SectionField.uniform(sec.Section(name or "flat", t, c, source=name))


def tsd_grid_options(v) -> dict:
    """Numerical controls shared by standalone TSD and any route selecting TSD GAFs."""
    mapping = {"nx": "nchord", "ny": "nspan", "nz": "nz", "n_up": "n_up",
               "n_down": "n_down", "n_out": "n_out", "x_up": "x_up", "x_down": "x_down",
               "y_out": "y_out", "z_top": "z_top", "pml": "pml", "gamma": "gamma",
               "edge_quadrature": "edge_quadrature", "coefficients": "coefficients", "flux_scheme": "flux_scheme", "conservative_thickness": "conservative_thickness",
               "pml_frac": "pml_frac", "pml_sigma": "pml_sigma", "far_growth": "far_growth", "far_cell": "far_cell", "le_refine": "le_refine", "section2d": "section2d"}
    return {dest: v[f"tsd_{src}"] for src, dest in mapping.items() if f"tsd_{src}" in v}


def tsd_viscous_options(v):
    """Boundary layer of the TSD flow (``tsd_reynolds`` ...), or None for inviscid flow.  Kept out of
    ``tsd_grid_options``: the flat-plate reference of a TSD increment is inviscid."""
    if v.get("tsd_reynolds") is None:
        return None
    from ..aero.tsd_viscous import ViscousOptions
    return ViscousOptions(**{dest: float(v[src]) for src, dest in (
        ("tsd_reynolds", "reynolds"), ("tsd_reynolds_length", "length"), ("tsd_transition", "transition"))
        if v.get(src) is not None})


def tsd_steady_options(v) -> dict:
    return {dest: v[src] for src, dest in (("tsd_tol", "tol"), ("tsd_maxiter", "maxiter"),
                                          ("tsd_ptc", "ptc"), ("tsd_ptc_maxiter", "ptc_maxiter")) if src in v}


def tsd_alpha(v) -> float:
    """TSD mean-flow incidence [deg]: ``tsd_alpha``, else ``alpha`` (default 0)."""
    return float(v.get("tsd_alpha", v.get("alpha", 0.0)))


def tsd_beta(v) -> float:
    """Sideslip [deg] of the TSD mean flow of ``tsd_increment`` surfaces, wind from the right positive (default 0)."""
    return float(v.get("tsd_beta") or 0.0)


def tsd_lifting(v, base_dir=None) -> bool:
    """True when the TSD mean flow is non-symmetric (incidence or camber, from a name, a file or ``tsd_sections``)."""
    if tsd_alpha(v) != 0.0:
        return True
    fld = tsd_section_field(v, base_dir)
    if fld is not None:
        return fld.has_camber
    return tsd_camber(v.get("tsd_camber")) is not None
