"""Keys and preflight rules of the unsteady-aerodynamics database: GAF table save / reuse (``gaf_save``,
``gaf_file``), Nastran QHH import (``qhh_file``), the on-disk AIC / GAF cache (``aero_cache``) and the steady
AIC correction (``aic_correction*``).

Registered in :mod:`flaap.launcher.specs`::

    AERO_KEYS.update(AERO_DB_KEYS)              # every route that reads the aero keys knows them
    AERO_METHOD_KEYS.update(AERO_DB_METHOD_KEYS) # aic_correction*: dlm, zona6, zona7
    COMMON_VALIDATORS + (aero_db_rules,)
    register_mode_keys(ROUTES)                   # after the routes: which (model, mode) reads which key

Run-time side: :mod:`flaap.launcher.aero_db`; the numerics are :mod:`flaap.aero.aic_correction` and
:mod:`flaap.aero.gaf_io`.
"""
from __future__ import annotations

from pathlib import Path

from .diagnostics import Severity
from . import words_spec as W

CORRECTION_METHODS = ("none", "pressure", "downwash", "additive")
CORRECTION_SOURCES = ("file", "tsd")
CORRECTION_LEVELS = ("box", "strip")

AERO_DB_KEYS: dict[str, tuple[str, str]] = {
    "gaf_save": ("write the GAF tables Q(k) (+ gust column) of the run to a file for reuse with gaf_file: auto (or "
                 "true / yes / on) = gaf_tables.txt in output_dir, false / no / off / none = not written; else a "
                 "path relative to the config, .npz = binary (exact), any "
                 "other suffix = text in the output grammar (full precision). One set per Mach number with nmodes, "
                 "names, bref, k list, symmetry, aero method, aero-mesh and mode-shape hashes and the structural "
                 "frequencies. The panel pressures go into the .npz, or beside a text file into "
                 "<name>_pressures.npz (default: not written)", "path"),
    "gaf_file": ("read the GAF tables from this file (gaf_save output, or the gaf_table.npz of a flutter run) "
                 "instead of computing them; mode count, bref, mach, k list, symmetry, aero mesh and mode shapes "
                 "are checked against the case (error on a mismatch). The k list of the file is used (an explicit "
                 "k_list must equal it; kmax / nk are ignored). Models flutter / gust / tsd (flutter, gaf). "
                 "The loads of a gust run need the panel pressures, which gaf_save stores with the tables: in the .npz, "
                 "or beside a text file in <name>_pressures.npz (keep the two files together); a file without them "
                 "gives the motion only (default: computed)", "path"),
    "gaf_mach_interp": ("gaf_file at a Mach number the file does not hold (mach, mach_list): none (error) | "
                        "linear (Q(k) linear in Mach between the two stored Mach numbers that bracket it, real "
                        "and imaginary parts at each stored k; both sets need the same k list, bref, modes, aero "
                        "method, mesh and mode shapes; never across M = 1, never outside the stored range) "
                        "(default none)", "str"),
    "qhh_file": ("Nastran generalized aerodynamic matrices as the GAF table: OUTPUT4 file, binary (dense / sparse "
                 "/ BIGMAT, either byte order) or formatted dense, with QHH001, QHH002 ... (one nm x nm matrix per "
                 "k; Q0000001 ... when nk > 999) and optional QHG001 ... (gust column), or one QHHL / QHH of nm x "
                 "nm*nk (k blocks side by side, qhh_k_list order; Nastran's MKAERO1 order for one Mach). Q per unit "
                 "dynamic pressure, k = omega bref / V: bref = REFC / 2. The OUTPUT4 reader is checked against "
                 "Nastran-written files; the QHH block layout against FLAAP's own export only. Same models as "
                 "gaf_file (default: not used)", "path"),
    "qhh_k_list": ("qhh_file: reduced frequencies of the QHH matrices in file order, k = omega bref / V with the "
                   "bref of this config (required with qhh_file)", "list"),
    "qhh_mach": ("qhh_file: Mach number of the QHH matrices; must equal mach (default: mach)", "float"),
    "gaf_replace_file": ("your own generalized aerodynamic matrices in place of the computed ones; what the file does not "
                         "hold stays computed. One file or several, separated by commas: OUTPUT4 (binary or text) or DMI "
                         "cards with the names of ZAERO (QHHS0102 = symmetric, Mach number 1, reduced frequency 2; A = "
                         "antisymmetric) or of Nastran (QHH002), QHH = modes x modes, QHC = modes x control surfaces, "
                         "QHG = gust; or a text table gaf with the columns mach k row column re im for single entries "
                         "(row / column: number of the mode, or the name of a control surface, or gust). Generalized force "
                         "= q Q eta, exp(+iwt), k = omega bref / V, controls per radian, gust per w_g / V at the gust "
                         "reference point; modes and units of the structure file. Pressures and loads found from them stay "
                         "computed (default: not used)", "path"),
    "gaf_replace_k": ("gaf_replace_file with matrix names: the reduced frequencies of the numbers 1, 2, ... in the names "
                      "(ZAERO puts k = 0 first when its list has no zero)", "list"),
    "gaf_replace_mach": ("gaf_replace_file with matrix names: the Mach numbers of the numbers 1, 2, ... in the names "
                         "(default: number 1 is the Mach number of the run)", "list"),
    "aero_cache": ("directory of an on-disk aerodynamic cache (relative to the config; auto / true / on = aero_cache next to "
                   "output_dir): DLM influence matrices D(k) keyed by aero mesh, symmetry, Mach and bref, and GAF "
                   "tables of sonic / zona7 / machbox / piston / tsd keyed by aero mesh, mode shapes, modal model, Mach, "
                   "bref, k list and every aero key; a changed input gives a new key, so nothing stale is reused "
                   "(default: no cache)", "path"),
    "aic_correction": ("steady correction of the DLM influence matrix to a target steady loading (Giesing, Kalman "
                       "& Rodden 1976, Nastran WKK / FA2J / W2GJ type): none | pressure (dCp = W dCp_DLM at "
                       "every k) | downwash (normalwash w -> W w at every k) | additive (D(k) + (W^-1 - 1) D(0): "
                       "the steady increment carried unchanged to every k). Every column (modes, controls, jig, "
                       "gust) sees the corrected operator, or those of aic_correction_modes. aero_method dlm (M < 1) or zona7 (M > 1, file target "
                       "only), also with bodies (zona6 / zona7, file target only: the loading of the wing in the "
                       "presence of the body; strips inside a body stay uncorrected and the body sees the "
                       "corrected wing pressures); not available for sonic / machbox / piston / strip "
                       "(default none)", "str"),
    "aic_correction_source": ("target of the AIC correction: file (aic_correction_file) | tsd (FLAAP's TSD steady "
                              "solution of the planform at this Mach, strip level; one planar half wing, M < 1) "
                              "(default file)", "str"),
    "aic_correction_file": ("AIC-correction target file (kind aic_correction_target): table boxes (mach, box, "
                            "dcp_alpha) and/or table strips (mach, surface, eta or y, cl_alpha, x_cp or cm_alpha) "
                            "per unit of aic_correction_motion: per radian of the angle of attack, sideslip or control "
                            "deflection, or per unit generalized coordinate of a mode; key alpha_deg a = the values are "
                            "those at a degrees, key amplitude q = at the amplitude q of the motion; rows of several "
                            "Mach numbers allowed, the set at mach is used", "path"),
    "aic_correction_motion": ("motion the target loading of aic_correction_file belongs to: pitch (steady angle of "
                              "attack) | sideslip | the number of a mode (its order in the mode table, 1 = first) or the "
                              "name of a mode or control surface. The factors make the computed loading of this motion "
                              "equal the target; pitch and sideslip are solved with their own symmetry, whatever the "
                              "symmetry of the run. aic_correction_source tsd gives pitch only (default pitch)", "str"),
    "aic_correction_modes": ("columns of the aerodynamics that use the corrected matrix, the others stay as computed: all | "
                             "a list of elastic, rigid (rigid-body motions and rates, trim angles, built-in twist and camber, "
                             "modes at zero frequency), controls, gust, mode numbers, names of modes or controls, or single "
                             "rigid columns (alpha, beta, pitch_rate, roll_rate, yaw_rate, jig, plunge, pitch, roll, sway, "
                             "yaw). Not with tsd_interaction (default all)", "str"),
    "aic_correction_level": ("fit of the correction factors: strip (sectional cl_alpha and x_cp of every strip, "
                             "minimum-change factors) | box (every box matches its target dCp exactly; needs table "
                             "boxes) (default strip)", "str"),
    "aic_correction_min": ("lower limit of the correction factors W (default 0.2); factors at a limit are "
                           "reported in aic_correction.txt and as a warning", "float"),
    "aic_correction_max": ("upper limit of the correction factors W (default 5)", "float"),
    "aic_correction_thickness": ("aic_correction_source tsd: thickness of the TSD target, as tsd_thickness (flat | "
                                 "naca65a004 | nacaMPXX | biconvexXX; default flat)", "str"),
    "aic_correction_tsd_grid": ("aic_correction_source tsd: TSD grid points chordwise, spanwise, normal on the "
                                "wing (default 24, 10, 22, as tsd_nx / tsd_ny / tsd_nz)", "list"),
    "aic_correction_unsteady": ("frequency dependence of the correction factors: none (real W from the steady "
                                "target, the same at every k) | linear (FLAAP's own generalisation: complex W(k_i) "
                                "fitted to an unsteady target - the loading of a harmonic unit pitch - at each "
                                "target k_i, linear in k between them and held beyond the ends; aic_correction "
                                "pressure or downwash only; target from table boxes_unsteady / strips_unsteady of "
                                "aic_correction_file or from the TSD harmonic solution at aic_correction_k_list) "
                                "(default none)", "str"),
    "aic_correction_k_list": ("aic_correction_unsteady linear with aic_correction_source tsd: reduced frequencies "
                              "k = omega bref / V of the TSD harmonic target, increasing, >= 0 (required there)",
                              "list"),
}
_CORR_KEYS = tuple(k for k in AERO_DB_KEYS if k.startswith("aic_correction"))
# flutter speed index of the boundary versus Mach (model flutter, mach_list): a key group of the flutter route
FSI_KEYS: dict[str, tuple[str, str]] = {
    "fsi_omega_alpha": ("mach_list: reference circular frequency omega_alpha [rad/s] of the flutter speed index "
                        "FSI = V_f / (b omega_alpha sqrt(mu)) and of omega_f / omega_alpha, written per Mach to "
                        "curves_machlist_<method>.txt with a figure (AGARD 445.6: 239.3, Yates 1987) (default: no "
                        "FSI)", "float"),
    "fsi_mass_density": ("mach_list with fsi_omega_alpha: structural mass per reference volume [kg/m^3] of the "
                         "model analysed, mu = fsi_mass_density / rho at the density of each boundary (AGARD "
                         "445.6: panel mass / frustum volume) (required with fsi_omega_alpha)", "float"),
    "fsi_b": ("mach_list with fsi_omega_alpha: reference semichord b [m] of the flutter speed index (AGARD 445.6: "
              "root semichord 0.2794) (default bref)", "float"),
}
# aic_correction*: DLM and zona7; zona6 = wing with bodies (auto picks it for a fuselage)
AERO_DB_METHOD_KEYS: dict[str, tuple[str, ...]] = {k: ("auto", "dlm", "zona6", "zona7") for k in _CORR_KEYS}

# (model, mode) that build GAF tables: model -> {key: modes that read it}; a route not listed reads none.
# gaf_file / qhh_file: flutter and gust (gust loads need the panel pressures stored with the tables).
_ALL = None
_GAF_USE: dict[str, dict[str, tuple[str, ...] | None]] = {
    "flutter": {k: _ALL for k in AERO_DB_KEYS},
    "gust": {k: _ALL for k in AERO_DB_KEYS},
    "trim": {**{k: _ALL for k in AERO_DB_KEYS}, **{k: () for k in ("gaf_file", "qhh_file", "qhh_k_list",
                                                                     "qhh_mach", "gaf_mach_interp")}},
    "maneuver": {**{k: _ALL for k in AERO_DB_KEYS}, **{k: () for k in ("gaf_file", "qhh_file", "qhh_k_list",
                                                                         "qhh_mach", "gaf_mach_interp")}},
    "transient": {**{k: _ALL for k in AERO_DB_KEYS}, **{k: () for k in ("gaf_file", "qhh_file", "qhh_k_list",
                                                                          "qhh_mach", "gaf_mach_interp")}},
    "ase": {**{k: _ALL for k in AERO_DB_KEYS}, **{k: () for k in ("gaf_file", "qhh_file", "qhh_k_list",
                                                                    "qhh_mach", "gaf_mach_interp")}},
    "tsd": {**{k: ("gaf", "flutter") for k in ("gaf_save", "gaf_file", "qhh_file", "qhh_k_list", "qhh_mach",
                                               "aero_cache", "gaf_mach_interp", "gaf_replace_file", "gaf_replace_k",
                                               "gaf_replace_mach")}, **{k: () for k in _CORR_KEYS}},
    "uvlm": {**{k: () for k in AERO_DB_KEYS}, "gaf_save": ("flutter",)},
}
REUSE_MODELS = ("flutter", "gust", "tsd")


def register_mode_keys(routes: dict) -> None:
    """Add the (model, mode) use of the database keys to ``RouteSpec.mode_keys`` of every route that knows them
    (CFG-KEY-003 for a key outside its modes; Studio hides it there)."""
    for name, spec in routes.items():
        if not any(k in spec.known_keys for k in AERO_DB_KEYS):
            continue
        if name == "flutter" and not any(k in spec.known_keys for k in FSI_KEYS):
            object.__setattr__(spec, "key_groups", tuple(spec.key_groups) + (FSI_KEYS,))   # frozen RouteSpec
            ml = spec.mode_keys.get("mach_list")
            if ml is not None:
                spec.mode_keys.update({k: tuple(ml) for k in FSI_KEYS})
        use = _GAF_USE.get(name, {k: () for k in AERO_DB_KEYS})
        for k in AERO_DB_KEYS:
            if k not in spec.known_keys or k in spec.mode_keys:
                continue
            modes = use.get(k, ())
            if modes is not None:
                spec.mode_keys[k] = tuple(modes)


def replace_files(vals) -> list[str]:
    """The files of ``gaf_replace_file`` (one path, or several separated by commas)."""
    return [p.strip() for p in str(vals.get("gaf_replace_file") or "").split(",") if p.strip()]


def _replace_rules(pc, vals, base, err):
    """``gaf_replace_*``: CFG-AERODB-026 ... 029."""
    key = "gaf_replace_file"
    if key not in pc.values:
        for k in ("gaf_replace_k", "gaf_replace_mach"):
            if k in pc.values:
                err("CFG-AERODB-026", k, f"{W.label(k)} is only read with {W.label(key)}; it is ignored.", f"remove {k}",
                    Severity.WARNING)
        return
    if not _reads(vals, key):
        return
    if vals.get("mode") in ("uq", "margin"):
        err("CFG-AERODB-027", key, f"{W.label(key)} is not available in this analysis: the modes change from run to run.",
            f"remove {key}")
        return
    from ..aero.gaf_replace import read_blocks
    from ..errors import InputError
    lists = {}
    for k in ("gaf_replace_k", "gaf_replace_mach"):
        try:
            lists[k] = None if vals.get(k) is None else [float(x) for x in _floats(vals[k])]
        except (TypeError, ValueError):
            err("CFG-AERODB-028", k, f"{W.label(k)} takes numbers separated by commas; got '{vals[k]}'.")
            return
        if lists[k] is not None and (min(lists[k], default=0.0) < 0 or len(set(lists[k])) < len(lists[k])):
            err("CFG-AERODB-028", k, f"{W.label(k)}: the values must be different and not negative.")
            return
    for f in replace_files(vals):
        try:
            read_blocks(base / f, lists["gaf_replace_k"], lists["gaf_replace_mach"])
        except InputError as e:
            err("CFG-AERODB-029", e.field_name or key, str(e), getattr(e, "hint", None))


def _floats(x):
    xs = x if isinstance(x, (list, tuple)) else [x]
    try:
        return [float(y) for y in xs]
    except (TypeError, ValueError):
        return None


def needs_pressures(vals) -> str | None:
    """The key of a gust run that asks for loads integrated from the panel pressures (None: no such key)."""
    if str(vals.get("model")) != "gust":
        return None
    on = lambda k: str(vals.get(k) or "none").strip().lower() not in ("none", "false", "no", "off", "0")   # noqa: E731
    for k in sorted(k for k in vals if k.startswith("station") and k[7:].isdigit()):
        return k
    return next((k for k in ("loads_output", "element_stress", "initial_trim") if on(k)), None)


def no_pressures(key: str, file_name: str, note: str | None, want: str | None) -> tuple[str, str]:
    """``(message, hint)`` for a gust run whose stored aerodynamics (``key``) hold no panel pressures."""
    why = f" ({note})" if note else ""
    text = f"The {W.label(key)} {file_name} holds no panel pressures{why}, and "
    text += (f"{W.label(want)} needs them: gust loads are integrated from the pressures." if want else
             "the loads along the span are integrated from them: this run gives the motion only, without span loads.")
    if key == "qhh_file":
        return text, (f"remove {want}, or remove qhh_file so that FLAAP computes the aerodynamics" if want else
                      "remove qhh_file so that FLAAP computes the aerodynamics")
    return text, "write the file again with gaf_save in a gust run (the pressures are stored with it), or remove gaf_file"


def _reads(vals, key) -> bool:
    use = _GAF_USE.get(str(vals.get("model")), {})
    if key not in use:
        return False
    m = use[key]
    return m is None or vals.get("mode") in m


def _preflight_boxes(vals):
    """Box count of the aero mesh when it is defined by surfaceN keys (buildable at preflight), else None
    (structure planforms are built with the case; the run checks the count then)."""
    if not any(k.startswith("surface") and k[7:].isdigit() for k in vals):
        return None
    try:
        from ..geometry import build_mesh
        from .builder import surfaces_from_values
        return int(build_mesh(surfaces_from_values(vals), vals.get("symmetry", "none")).n)
    except Exception:            # noqa: BLE001 - malformed surfaceN keys are reported by their own rules
        return None


def _fsi_rules(pc, vals, rep):
    given = [k for k in FSI_KEYS if k in pc.values]
    if not given:
        return

    def add(code, key, msg, sev=Severity.ERROR, hint=None):
        rep.add(code, sev, msg, field_name=key, location=pc.location(key), hint=hint)
    for k in given:
        x = vals.get(k)
        if not isinstance(x, (int, float)) or not x > 0:
            add("CFG-VALUE-001", k, f"{k} must be a number > 0 (got {x!r}).")
    if "mach_list" not in vals:
        add("CFG-AERODB-020", given[0], f"{given[0]} is only read with mach_list (flutter boundary versus Mach); "
            "it is ignored.", Severity.WARNING, hint="Give a list of Mach numbers, or clear the mass density and reference frequency of the flutter "
            "speed index. (config line: mach_list 0.5, 0.7, 0.9)")
    elif "fsi_omega_alpha" in vals and "fsi_mass_density" not in vals:
        add("CFG-REQ-002", "fsi_omega_alpha", "fsi_omega_alpha needs fsi_mass_density (mu = fsi_mass_density / "
            "rho).", hint="fsi_mass_density 13.1   # model mass / reference volume [kg/m^3]")
    elif "fsi_omega_alpha" not in vals:
        add("CFG-AERODB-020", given[0], f"{given[0]} is only read with fsi_omega_alpha; it is ignored.",
            Severity.WARNING)


def aero_db_rules(pc, vals, rep):
    """Preflight of the aero-database keys (CFG-AERODB-00x)."""
    _fsi_rules(pc, vals, rep)
    if "gaf_mach_interp" in pc.values:
        gi = str(vals.get("gaf_mach_interp")).lower()
        if gi not in ("none", "linear"):
            rep.add("CFG-VALUE-001", Severity.ERROR, W.choice_message("gaf_mach_interp", vals.get("gaf_mach_interp")),
                    field_name="gaf_mach_interp", location=pc.location("gaf_mach_interp"),
                    hint="gaf_mach_interp none")
        elif gi == "linear" and "gaf_file" not in vals:
            rep.add("CFG-AERODB-003", Severity.WARNING, "gaf_mach_interp is only read with gaf_file; it is "
                    "ignored.", field_name="gaf_mach_interp", location=pc.location("gaf_mach_interp"),
                    hint="remove the gaf_mach_interp line")
    given = [k for k in AERO_DB_KEYS if k in pc.values]
    if not given:
        return
    base = pc.base_dir

    def err(code, key, msg, hint=None, sev=Severity.ERROR):
        rep.add(code, sev, msg, field_name=key, location=pc.location(key), hint=hint)

    def path(key):
        p = Path(str(vals[key]))
        return p if p.is_absolute() else base / p

    _replace_rules(pc, vals, base, err)
    am = str(vals.get("aero_method", "auto")).lower()
    m = vals.get("mach", 0.0)
    # ---------------------------------------------------------------- GAF reuse / import
    src = [k for k in ("gaf_file", "qhh_file") if k in pc.values and _reads(vals, k)]
    if len(src) == 2:
        err("CFG-AERODB-001", "qhh_file", f"give the {W.label('gaf_file')} or the {W.label('qhh_file')}, not both.")
    for k in src:
        if isinstance(vals[k], str) and not path(k).is_file():
            err("CFG-AERODB-002", k, f"{W.label(k)} {vals[k]}: file not found (relative paths are relative to the config).")
    for k in ("kmax", "nk"):
        if src and k in pc.values:
            err("CFG-AERODB-003", k, f"{k} is not used with {src[0]}: the stored k list is used.",
                hint=f"remove the {k} line", sev=Severity.WARNING)
    if "gaf_save" in pc.values and src and _reads(vals, "gaf_save"):
        err("CFG-AERODB-001", "gaf_save", f"{W.label('gaf_save')} together with the {W.label(src[0])}: the tables are read, not computed; "
            "remove the save (copy the file instead).", sev=Severity.WARNING)
    if "qhh_file" in src and str(vals.get("model")) == "gust" and isinstance(vals.get("qhh_file"), str):
        want = needs_pressures(vals)
        msg, hint = no_pressures("qhh_file", path("qhh_file").name, None, want)
        err("CFG-AERODB-032", "qhh_file", msg, hint=hint, sev=Severity.ERROR if want else Severity.WARNING)
    if "qhh_file" in src:
        ks = _floats(vals.get("qhh_k_list")) if "qhh_k_list" in vals else None
        if "qhh_k_list" not in vals:
            err("CFG-AERODB-003", "qhh_file", f"The {W.label('qhh_file')} needs the {W.label('qhh_k_list')} (the reduced frequencies of the QHH "
                "matrices, file order).", hint="qhh_k_list 0.0, 0.05, 0.1   # as in the Nastran run")
        elif ks is None or not ks or any(b <= a for a, b in zip(ks, ks[1:])) or min(ks) < 0:
            err("CFG-AERODB-003", "qhh_k_list", "qhh_k_list must be increasing reduced frequencies >= 0.")
        qm = vals.get("qhh_mach")
        if qm is not None and isinstance(m, (int, float)) and abs(float(qm) - float(m)) > 1e-9:
            err("CFG-AERODB-004", "mach", f"The {W.label('qhh_mach').lower()} {qm} differs from the "
                f"{W.label('mach').lower()} {m}: the QHH matrices hold at their own Mach number.",
                hint=f"mach {qm}   # the Mach number of the Nastran run")
        p = path("qhh_file") if isinstance(vals.get("qhh_file"), str) else None
        if p is not None and p.is_file():
            try:
                from ..aero.gaf_io import read_op4_any
                mats = read_op4_any(p)
            except NotImplementedError as exc:
                err("CFG-AERODB-005", "qhh_file", f"{W.label('qhh_file')}: {exc} (formatted OUTPUT4 is read dense only; binary also sparse).")
                mats = None
            except Exception as exc:           # noqa: BLE001 - reported, the run would fail the same way
                from ..io.bad_fields import explain
                err("CFG-AERODB-005", "qhh_file", f"{W.label('qhh_file')}: cannot read the OUTPUT4 file "
                    f"({explain(p, exc) or exc}).")
                mats = None
            if mats is not None and ks:
                from ..aero.gaf_io import _QHH
                per = [n for n in mats if _QHH.match(n.upper())]
                if per and len(per) != len(ks):
                    err("CFG-AERODB-003", "qhh_k_list", f"The {W.label('qhh_file')} has {len(per)} QHH matrices, the {W.label('qhh_k_list')} "
                        f"{len(ks)} values.")
                elif not per and not {"QHH", "QHHL"} & {n.upper() for n in mats}:
                    err("CFG-AERODB-005", "qhh_file", "qhh_file has no QHH matrix (QHH001 ..., QHHL or QHH); found "
                        + ", ".join(mats) + ".")
    elif "qhh_k_list" in pc.values or "qhh_mach" in pc.values:
        k0 = "qhh_k_list" if "qhh_k_list" in pc.values else "qhh_mach"
        if _reads(vals, k0):
            err("CFG-AERODB-003", k0, f"{k0} is only read with qhh_file.", sev=Severity.WARNING)
    if "gaf_file" in src and isinstance(vals.get("gaf_file"), str) and path("gaf_file").is_file():
        try:
            from ..aero.gaf_io import load_gaf
            sets = load_gaf(path("gaf_file"))
            ms = [float(t.mach) for t, _ in sets]
            mlist = [float(m)] if isinstance(m, (int, float)) else []
            if "mach_list" in vals:
                mlist += _floats(vals["mach_list"]) or []
            miss = [x for x in mlist if not any(abs(x - y) <= 1e-9 for y in ms)]
            bare = [m_ for t, m_ in sets if t.cp is None and (len(sets) == 1 or not mlist or any(
                abs(float(t.mach) - x) <= 1e-9 for x in mlist))]
            if bare and not miss and str(vals.get("model")) == "gust":
                want = needs_pressures(vals)
                msg, hint = no_pressures("gaf_file", path("gaf_file").name, bare[0].get("pressures_note"), want)
                err("CFG-AERODB-032", "gaf_file", msg, hint=hint, sev=Severity.ERROR if want else Severity.WARNING)

            def _mach_key(xs):                 # the Mach setting the user has to change
                listed = _floats(vals.get("mach_list")) or [] if "mach_list" in vals else []
                return "mach_list" if any(abs(x - y) <= 1e-9 for x in xs for y in listed) else "mach"
            if miss and str(vals.get("gaf_mach_interp", "none")).lower() == "linear":
                out_ = [x for x in miss if not any(a < x < b and (a - 1.0) * (b - 1.0) > 0.0 and x != 1.0
                                                   for a in ms for b in ms)]
                if out_:
                    err("CFG-AERODB-004", _mach_key(out_), f"With linear {W.label('gaf_mach_interp').lower()} the "
                        f"Mach number {', '.join(f'{x:g}' for x in out_)} must lie between two Mach numbers of the "
                        f"{W.label('gaf_file').lower()} on the same side of Mach 1; the file has "
                        f"{', '.join(f'{x:g}' for x in ms)}. There is no extrapolation and no interpolation across "
                        "Mach 1.", hint=f"mach {ms[0]:g}   # or any Mach number inside the stored range")
                miss = []
            if miss:
                err("CFG-AERODB-004", _mach_key(miss), f"The {W.label('gaf_file').lower()} has no table at the "
                    f"Mach number {', '.join(f'{x:g}' for x in miss)}; it has {', '.join(f'{x:g}' for x in ms)}.",
                    hint=f"mach {ms[0]:g}   # a stored Mach number, or add gaf_mach_interp linear")
            if "bref" in vals and isinstance(vals["bref"], (int, float)):
                bad = [float(t.bref) for t, _ in sets if abs(float(t.bref) - float(vals["bref"])) > 1e-9 * max(
                    abs(float(vals["bref"])), 1.0)]
                if bad:
                    err("CFG-AERODB-004", "bref", f"The {W.label('gaf_file').lower()} was computed with the "
                        f"{W.label('bref').lower()} {bad[0]:g}, the config has {vals['bref']}.",
                        hint=f"bref {bad[0]:g}")
        except Exception as exc:               # noqa: BLE001
            err("CFG-AERODB-005", "gaf_file", f"{W.label('gaf_file')}: cannot read it ({type(exc).__name__}: {exc}).")
    # ---------------------------------------------------------------- AIC correction
    meth = str(vals.get("aic_correction", "none")).lower()
    if "aic_correction" in pc.values and meth not in CORRECTION_METHODS:
        err("CFG-VALUE-001", "aic_correction", W.choice_message("aic_correction", vals["aic_correction"], CORRECTION_METHODS))
        return
    others = [k for k in _CORR_KEYS if k != "aic_correction" and k in pc.values and _reads(vals, k)]
    if meth == "none":
        if others:
            err("CFG-AERODB-010", others[0], f"{others[0]} is only read with aic_correction pressure / downwash / "
                "additive; it is ignored.", hint=f"remove the {others[0]} line", sev=Severity.WARNING)
        return
    if not _reads(vals, "aic_correction"):
        return                                  # CFG-KEY-003 from the mode_keys
    src_k = str(vals.get("aic_correction_source", "file")).lower()
    lvl = str(vals.get("aic_correction_level", "strip")).lower()
    if src_k not in CORRECTION_SOURCES:
        err("CFG-VALUE-001", "aic_correction_source", W.choice_message("aic_correction_source", vals.get("aic_correction_source"), CORRECTION_SOURCES))
    if lvl not in CORRECTION_LEVELS:
        err("CFG-VALUE-001", "aic_correction_level", W.choice_message("aic_correction_level", vals.get("aic_correction_level"), CORRECTION_LEVELS))
    sup = isinstance(m, (int, float)) and m > 1.0
    bodies = any(k.startswith("body") and k[4:].isdigit() for k in vals)
    if not isinstance(m, (int, float)) or m == 1.0 or not (am in ("auto", "dlm", "zona6") and m < 1.0
                                                          or am in ("auto", "zona7") and sup):
        err("CFG-AERODB-011", "aic_correction", f"aic_correction corrects the box influence matrix of dlm / zona6 "
            f"(mach < 1) or of zona7 (mach > 1); it is not available for aero_method {am} at mach {m} (machbox / "
            "piston / strip have no such matrix).",
            hint="aero_method auto, or remove aic_correction")
    elif sup and src_k != "file":
        err("CFG-AERODB-011", "aic_correction_source", "aic_correction above mach 1 (zona7) needs "
            "aic_correction_source file: the TSD target is subsonic.", hint="aic_correction_source file")
    elif bodies and src_k != "file":
        err("CFG-AERODB-011", "aic_correction_source", "aic_correction with bodies (bodyN) needs "
            "aic_correction_source file with the loading of the wing in the presence of the body: the TSD target is the "
            "wing alone.", hint="aic_correction_source file")
    if bodies and vals.get("tsd_interaction"):
        err("CFG-AERODB-011", "aic_correction", "aic_correction with bodies (bodyN) and tsd_interaction cannot be "
            "combined: use one of them.", hint="remove aic_correction or tsd_interaction")
    motion = str(vals.get("aic_correction_motion", "pitch") or "pitch").strip()
    if len(motion.replace(",", " ").split()) != 1:
        err("CFG-AERODB-030", "aic_correction_motion", f"{W.label('aic_correction_motion')} is one motion: pitch, sideslip, "
            f"a mode number or the name of a mode or control (got {motion}).", hint="aic_correction_motion pitch")
    elif src_k == "tsd" and motion.lower() != "pitch":
        err("CFG-AERODB-030", "aic_correction_motion", "The transonic target solution is the loading of an angle of attack: "
            f"{W.label('aic_correction_motion')} {motion} needs a target file.", hint="aic_correction_motion pitch")
    picked = vals.get("aic_correction_modes", "all") or "all"
    picked = [str(p) for p in picked] if isinstance(picked, (list, tuple)) else str(picked).replace(",", " ").split()
    if [p.lower() for p in picked] != ["all"]:
        if any(p.lower() == "all" for p in picked):
            err("CFG-AERODB-031", "aic_correction_modes", f"{W.label('aic_correction_modes')}: all already holds every "
                "column.", hint="aic_correction_modes all")
        if vals.get("tsd_interaction"):
            err("CFG-AERODB-031", "aic_correction_modes", "tsd_interaction solves all columns with one matrix: it cannot be "
                "combined with a correction of single columns.", hint="aic_correction_modes all")
    if any(k in vals for k in ("gaf_file", "qhh_file")) and any(_reads(vals, k) for k in ("gaf_file", "qhh_file")):
        err("CFG-AERODB-012", "aic_correction", "aic_correction with stored GAF tables (gaf_file / qhh_file): the "
            "tables are read, nothing is corrected.")
    lo = vals.get("aic_correction_min", 0.2)
    hi = vals.get("aic_correction_max", 5.0)
    if not (isinstance(lo, (int, float)) and isinstance(hi, (int, float)) and 0 < lo < 1 < hi):
        err("CFG-VALUE-001", "aic_correction_min", f"the correction limits need 0 < aic_correction_min < 1 < "
            f"aic_correction_max (got {lo}, {hi}).")
    unst = str(vals.get("aic_correction_unsteady", "none")).lower()
    if "aic_correction_unsteady" in pc.values and unst not in ("none", "linear"):
        err("CFG-VALUE-001", "aic_correction_unsteady", W.choice_message("aic_correction_unsteady", vals.get("aic_correction_unsteady")))
        unst = "none"
    if unst == "linear" and meth == "additive":
        err("CFG-AERODB-015", "aic_correction_unsteady", "aic_correction_unsteady linear needs aic_correction "
            "pressure or downwash (additive carries the steady increment D(0) only).",
            hint="aic_correction pressure")
    if "aic_correction_k_list" in pc.values and not (unst == "linear" and src_k == "tsd"):
        err("CFG-AERODB-010", "aic_correction_k_list", "aic_correction_k_list is only read with "
            "aic_correction_unsteady linear and aic_correction_source tsd (a file gives its own k); it is ignored.",
            hint="remove the aic_correction_k_list line", sev=Severity.WARNING)
    elif unst == "linear" and src_k == "tsd":
        kl = _floats(vals["aic_correction_k_list"]) if "aic_correction_k_list" in vals else None
        if "aic_correction_k_list" not in vals:
            err("CFG-REQ-002", "aic_correction_unsteady", "aic_correction_unsteady linear with "
                "aic_correction_source tsd needs aic_correction_k_list (the k of the TSD harmonic target).",
                hint="aic_correction_k_list 0.0, 0.05, 0.1, 0.2, 0.4")
        elif not kl or any(b <= a for a, b in zip(kl, kl[1:])) or min(kl) < 0:
            err("CFG-VALUE-001", "aic_correction_k_list", "aic_correction_k_list must be increasing reduced "
                "frequencies >= 0.")
    if src_k == "file":
        if "aic_correction_file" not in vals:
            err("CFG-REQ-002", "aic_correction", f"{W.label('aic_correction_source')} 'file' needs the {W.label('aic_correction_file')}.",
                hint="aic_correction_file target.txt   # kind aic_correction_target")
        elif isinstance(vals["aic_correction_file"], str):
            p = path("aic_correction_file")
            if not p.is_file():
                err("CFG-AERODB-002", "aic_correction_file", f"{W.label('aic_correction_file')} {vals['aic_correction_file']}: "
                    "file not found.")
            else:
                try:
                    from ..aero.aic_correction import read_targets, read_unsteady_targets
                    tg = (read_unsteady_targets if unst == "linear" else read_targets)(
                        p, n_boxes=_preflight_boxes(vals))
                    mlist = [float(m)] if isinstance(m, (int, float)) else []
                    if "mach_list" in vals:
                        mlist += _floats(vals["mach_list"]) or []
                    miss = [x for x in mlist if not any(abs(x - y) <= 1e-6 for y in tg)]
                    if miss:
                        err("CFG-AERODB-013", "aic_correction_file", f"{W.label('aic_correction_file')} has no target at mach "
                            + ", ".join(f"{x:g}" for x in miss) + " (it has "
                            + ", ".join(f"{x:g}" for x in sorted(tg)) + ").")
                    if lvl == "box" and any(t.level != "box" for t in tg.values()):
                        err("CFG-AERODB-013", "aic_correction_level", "aic_correction_level box needs table boxes"
                            + ("_unsteady" if unst == "linear" else "")
                            + " (a dCp target per box) in aic_correction_file.")
                except Exception as exc:       # noqa: BLE001
                    err("CFG-AERODB-013", "aic_correction_file", f"{W.label('aic_correction_file')}: {exc}")
        for k in ("aic_correction_thickness", "aic_correction_tsd_grid"):
            if k in pc.values:
                err("CFG-AERODB-010", k, f"{k} is only read with aic_correction_source tsd; it is ignored.",
                    hint=f"remove the {k} line", sev=Severity.WARNING)
    else:
        if "aic_correction_file" in pc.values:
            err("CFG-AERODB-010", "aic_correction_file", "aic_correction_file is not read with "
                "aic_correction_source tsd; it is ignored.", sev=Severity.WARNING)
        if lvl == "box":
            err("CFG-AERODB-014", "aic_correction_level", "aic_correction_source tsd gives a strip target "
                "(sectional cl_alpha and x_cp on the TSD span stations): use aic_correction_level strip.")
        if str(vals.get("symmetry", "none")) != "symmetric":
            err("CFG-AERODB-014", "aic_correction_source", "aic_correction_source tsd needs symmetry symmetric "
                "(TSD solves one planar half wing with its root at y = 0).")
        if "aic_correction_thickness" in vals:
            try:
                from .builder import tsd_thickness
                tsd_thickness(vals["aic_correction_thickness"])
            except ValueError as exc:
                err("CFG-VALUE-001", "aic_correction_thickness", str(exc))
        g = vals.get("aic_correction_tsd_grid")
        if g is not None:
            gi = _floats(g)
            if gi is None or len(gi) != 3 or any(x < 4 or x != int(x) for x in gi):
                err("CFG-VALUE-001", "aic_correction_tsd_grid", "aic_correction_tsd_grid needs 3 integers >= 4: "
                    "chordwise, spanwise, normal grid points.")
