"""Keys and preflight rules of the gust shapes, gust direction and turbulence spectrum (:mod:`flaap.gust_shapes`).

Registered at the end of :mod:`flaap.launcher.specs`::

    from .gust_spec import register as _gust_register
    _gust_register(ROUTES)

The keys carry no entry in ``RouteSpec.defaults`` (the defaults are applied where the keys are read), so a
config without them resolves exactly as before (``config_resolved.txt`` unchanged).
"""
from __future__ import annotations

import dataclasses
from pathlib import Path

from .diagnostics import Severity
from . import words_spec as W

GUST_SHAPE_KEYS: dict[str, tuple[str, str]] = {
    "gust_shape": ("discrete gust profile: 1-cos (default; CS-25 U_ds(H) law over gust_gradients) | sharp "
                   "(sharp-edged step of gust_velocity, needs gust_velocity) | ramp (linear rise over H, then "
                   "constant) | sine (gust_ncycles full sine cycles of wavelength 2H) | table (gust_profile_file). "
                   "ramp / sine sweep gust_gradients like 1-cos; sharp / table are one run. (UVLM route: sharp | "
                   "1-cos)", "str"),
    "gust_ncycles": ("gust_shape sine: number of full sine cycles of wavelength 2H (default 1)", "float"),
    "gust_profile_file": ("gust_shape table: gust velocity profile in the config grammar: 'abscissa time | "
                          "distance' and a table whose first two columns are t [s] or s [m] and w_g; w_g is "
                          "multiplied by gust_velocity (default 1: the table is in m/s); linear between the "
                          "points, zero before / after (a line 'after hold' keeps the last value)", "path"),
    "gust_psd": ("continuous turbulence spectrum: vonkarman (default; 14 CFR 25.341(b)) | dryden (MIL-F-8785C "
                 "form) | table (gust_psd_table / gust_psd_file: one-sided PSD of the gust velocity [(m/s)^2/Hz] "
                 "against f [Hz], as Nastran RANDPS + TABRND1) | deck (RANDPS / TABRND1 of aero_deck, with its "
                 "GUST WG V and RLOAD1 table, deck units converted); turbulence_length is the scale length L of "
                 "vonkarman / dryden", "str"),
    "gust_direction": ("gust velocity direction: vertical (default, +z) | lateral (+y, side gust on fins) | "
                       "gx, gy, gz. Each box takes -(n . g) of its own normal; the half-model symmetry keeps the "
                       "x, z part (symmetric) or the y part (antisymmetric). aero_method dlm / zona6 / sonic / zona7", "str"),
    "gust_x0": ("x [m] of the gust reference point (aero frame): the gust front is there at t = 0 and a box at x "
                "sees the gust (x - gust_x0) / velocity later. Default: the most upstream box corner. 'deck': X0 of "
                "the GUST card of aero_deck (x length_scale; Nastran's gust time origin). aero_method dlm / zona7 / "
                "tsd; continuous turbulence: a pure phase, the spectra do not change", "str"),
}
GUST_SHAPE_USE = {"gust_shape": ("discrete",), "gust_ncycles": ("discrete",), "gust_profile_file": ("discrete",),
                  "gust_psd": ("continuous", "matched_filter"), "gust_direction": ("discrete", "continuous", "matched_filter"),
                  "gust_x0": ("discrete", "continuous", "matched_filter")}
#: aero methods whose gust column takes gust_x0 (AeroModel / flaap.aero.gaf.gust_origin; TSD through the runner)
GUST_X0_METHODS = ("auto", "dlm", "sonic", "zona7", "tsd")

#: tabulated gust PSD, frequency grid, frequency-domain method, structural damping g, node / reaction outputs
GUST_PSD_KEYS: dict[str, tuple[str, str]] = {
    "gust_psd_table": ("gust_psd table: f1, S1, f2, S2, ... - frequency [Hz] and one-sided PSD of the gust velocity "
                       "[(m/s)^2/Hz] (Nastran TABRND1 pairs); f increasing from 0 or above, zero outside the table",
                       "list"),
    "gust_psd_file": ("gust_psd table: file with the PSD table: a 'table ... end' block in the config grammar (first "
                      "column f [Hz], second S [(m/s)^2/Hz]; a line 'interp loglog' optional) or plain lines of two "
                      "numbers", "path"),
    "gust_psd_interp": ("gust_psd table / deck: interpolation of the PSD table: linear (default, as TABRND1) | loglog "
                        "(straight in log f - log S; deck: from the TABRND1 axes LOG/LOG unless given)", "str"),
    "turbulence_frequencies": ("continuous gust: frequency lines f_first, f_last, n [Hz] (evenly spaced, as Nastran "
                               "FREQ1) on which the response is computed and the PSD moments are integrated "
                               "(trapezoid). Default: vonkarman / dryden 4000 lines up to 2.5 x the highest root of "
                               "the state space and 400 more below 20 V / L; table 4000 lines over the table; deck the deck's FREQ set", "list"),
    "turbulence_method": ("continuous gust: frequency response of auto (default: rfa, or direct when the rational fit "
                          "of the gust column misses the table by more than 5 %) | rfa (the Roger state space, also "
                          "used for the time realisation) | direct (the tabulated GAFs Q(k) at every frequency, "
                          "gaf_interp; no RFA fit)", "str"),
    "gaf_interp": ("turbulence_method direct: interpolation of Q(k) between the tabulated k: cubic (default; cubic "
                   "spline, as the flutter solvers) | linear. Below the first tabulated k > 0 both use the symmetric "
                   "low-k extrapolation, above the last k the last value. With few tabulated k (e.g. the 3 of a "
                   "Nastran MKAERO1) the choice matters: add k values (k_list) rather than rely on it", "str"),
    "structural_damping_g": ("structural damping g applied as the complex stiffness K (1 + i g) (Nastran PARAM G / "
                             "TABDMP1 type G, constant): continuous gust frequency response exactly; the time "
                             "integrations (discrete gust, the turbulence realisation, loads_output) take the "
                             "equivalent viscous damping zeta = g / 2 at each natural frequency. On top of damping "
                             "(default 0)", "float"),
    "response_nodes": ("structural node ids whose displacements are outputs (node<ID>.<dof>, case axes, m / rad): "
                       "envelopes / A_bar, N0 and RMS like any output", "list"),
    "response_dofs": ("components of response_nodes: ux, uy, uz, rx, ry, rz (default uz)", "list"),
    "reaction_dofs": ("constraint (SPC) forces as outputs: node, component pairs (e.g. 11, rz; components fx .. mz, "
                      "ux .. rz or 1 .. 6; deck basic axes; N / N m): K u + M u'' at that DOF of the Nastran FE deck "
                      "(structure nastran with a bulk deck), NASTRAN's SPCF without an applied load there", "list"),
}
_CONT = ("continuous", "matched_filter")                  # the modes on a turbulence spectrum
_GUST_ALL = ("discrete",) + _CONT
GUST_PSD_USE = {"gust_psd_table": _CONT, "gust_psd_file": _CONT, "gust_psd_interp": _CONT,
                "turbulence_frequencies": _CONT, "turbulence_method": _CONT,
                "gaf_interp": _GUST_ALL, "structural_damping_g": _GUST_ALL,
                "response_nodes": _GUST_ALL, "response_dofs": _GUST_ALL, "reaction_dofs": _GUST_ALL}
#: frequency-domain discrete gust and the matched filter
GUST_METHOD_KEYS: dict[str, tuple[str, str]] = {
    "gust_method": ("discrete gust: solution of rfa (default; time integration of the Roger state space) | direct (the "
                    "tabulated GAFs at every frequency line and the discrete Fourier transform, no rational "
                    "approximation, as Nastran SOL 146; needs a stable aircraft)", "str"),
    "matched_loads": ("matched filter: the outputs whose worst gust is computed, e.g. root.Mx, root.My (default: every load "
                      "of the stationN rows, else the wing-root shear, bending and torsion)", "list"),
}
GUST_METHOD_USE = {"gust_method": ("discrete",), "matched_loads": ("matched_filter",)}


def gust_x0_value(v: dict, deck=None):
    """``gust_x0`` of the values in metres (aero frame), ``None`` when not given.  ``'deck'``: X0 of the GUST card
    of ``deck`` (:class:`flaap.io.nastran_aero.DeckAero`) x ``length_scale``; one GUST card, or several with the
    same X0.  Raises ValueError when it cannot be resolved."""
    x = v.get("gust_x0")
    if x is None or (isinstance(x, str) and x.strip().lower() in ("", "none", "auto")):
        return None
    if isinstance(x, str) and x.strip().lower() == "deck":
        if deck is None:
            raise ValueError("gust_x0 deck needs aero_deck (a Nastran deck with a GUST card)")
        x0s = sorted({float(g["x0"]) for g in deck.gusts.values()})
        if not x0s:
            raise ValueError(f"gust_x0 deck: the aero_deck {Path(deck.path).name} has no GUST card")
        if len(x0s) > 1:
            raise ValueError(f"gust_x0 deck: the GUST cards of the deck have different X0 ({', '.join(f'{a:g}' for a in x0s)}); "
                             "give gust_x0 in metres")
        return x0s[0] * float(v.get("length_scale", 1.0))
    return float(x)


def gust_shape_rules(pc, vals, rep):
    """CFG-GUST-01x."""
    from ..gust_shapes import GUST_PSDS, GUST_SHAPES, _AEROMODEL_METHODS, direction_from_values, effective_direction, \
        read_profile_file

    def add(code, key, msg, sev=Severity.ERROR, hint=None):
        rep.add(code, sev, msg, field_name=key, location=pc.location(key), hint=hint)
    shape = str(vals.get("gust_shape", "1-cos")).lower()
    if shape not in GUST_SHAPES:
        add("CFG-GUST-010", "gust_shape", W.choice_message("gust_shape", vals.get("gust_shape"), GUST_SHAPES), hint="gust_shape 1-cos")
    if vals.get("mode") == "discrete":
        if shape == "sharp" and vals.get("gust_velocity") is None:
            add("CFG-GUST-011", "gust_velocity", "The sharp-edged gust needs a gust velocity (the CS-25 law of gust velocity "
                "against gradient length is defined for the 1-cos gust only).", hint="gust_velocity 10.0")
        if shape == "table":
            f = vals.get("gust_profile_file")
            if not f:
                add("CFG-GUST-012", "gust_profile_file", "The tabulated gust shape needs a gust profile file.", hint="gust_profile_file <file>")
            else:
                p = Path(str(f))
                if not p.is_absolute():
                    p = Path(pc.base_dir) / p
                if not p.is_file():
                    add("CFG-GUST-012", "gust_profile_file", f"The gust profile file {f!r} was not found ({p}).")
                else:
                    try:
                        read_profile_file(p)
                    except (OSError, ValueError) as exc:
                        add("CFG-GUST-012", "gust_profile_file", f"{exc}{'' if str(exc).endswith('.') else '.'}")
        for k, need in (("gust_ncycles", "sine"), ("gust_profile_file", "table")):
            if k in pc.values and shape != need:
                add("CFG-GUST-013", k, f"{W.label(k)} is only used with the {need} gust shape; it is ignored.", Severity.WARNING,
                    hint=f"{k} is read only with gust_shape {need}")
        if "gust_ncycles" in pc.values:
            try:
                ok = float(vals["gust_ncycles"]) > 0
            except (TypeError, ValueError):
                ok = False
            if not ok:
                add("CFG-GUST-013", "gust_ncycles", f"The number of sine cycles {vals['gust_ncycles']!r} must be a number above 0.", hint="gust_ncycles 1")
    if "gust_x0" in pc.values:
        x = vals.get("gust_x0")
        sx = str(x).strip().lower()
        if sx == "deck":
            if not vals.get("aero_deck"):
                add("CFG-GUST-019", "gust_x0", "gust_x0 deck takes X0 of the GUST card of the Nastran aero deck: give "
                    "aero_deck, or gust_x0 in metres.", hint="gust_x0 0.0")
        elif sx not in ("none", "auto"):
            try:
                float(x)
            except (TypeError, ValueError):
                add("CFG-GUST-019", "gust_x0", f"The gust reference point {x!r} must be an x coordinate in metres or "
                    "'deck'.", hint="gust_x0 0.0")
        am = str(vals.get("aero_method", "auto")).lower()
        if am not in GUST_X0_METHODS:
            add("CFG-GUST-019", "gust_x0", f"gust_x0 is used by aero_method dlm, sonic, zona7 and tsd; the {am} gust column "
                "keeps its gust front at the most upstream box (gust_x0 is ignored).", Severity.WARNING,
                hint="aero_method dlm")
        if any(vals.get(k) for k in ("gaf_file", "qhh_file")):
            add("CFG-GUST-019", "gust_x0", "A stored GAF table keeps the gust reference point it was computed with; "
                "gust_x0 does not change its gust column.", Severity.WARNING, hint="remove gaf_file / qhh_file")
    if "gust_psd" in pc.values and str(vals.get("gust_psd")).lower() not in GUST_PSDS:
        add("CFG-GUST-014", "gust_psd", W.choice_message("gust_psd", vals.get("gust_psd"), GUST_PSDS), hint="gust_psd vonkarman")
    if "gust_direction" in pc.values:
        try:
            g = direction_from_values(vals)
        except ValueError as e:
            add("CFG-GUST-015", "gust_direction", str(e))
            return
        if g is None:
            return
        am = str(vals.get("aero_method", "auto"))
        if am not in _AEROMODEL_METHODS:
            add("CFG-GUST-016", "aero_method", f"A gust direction other than vertical needs the DLM, ZONA6 or ZONA7 aerodynamic method "
                f"(the gust column of the {am} method is vertical only).", hint="aero_method dlm")
        sym = str(vals.get("symmetry", "none"))
        ge = effective_direction(g, sym)
        if not abs(ge).sum() > 1e-12:
            add("CFG-GUST-017", "gust_direction", f"The gust direction {vals.get('gust_direction')!r} has no part that the {sym} model "
                f"represents (a lateral gust is antisymmetric: use an antisymmetric or a full model).",
                hint="symmetry antisymmetric")
        elif sym in ("symmetric", "antisymmetric") and not (abs(ge - g) < 1e-12).all():
            add("CFG-GUST-017", "gust_direction", f"On this {sym} half model only the part ({ge[0]:.3g}, {ge[1]:.3g}, "
                f"{ge[2]:.3g}) of the gust direction acts; the other part excites the other "
                "symmetry.", Severity.WARNING, hint="symmetry none for the full gust")
        if any(vals.get(k) for k in ("gaf_file", "qhh_file")):
            add("CFG-GUST-018", "gust_direction", "A gust direction other than vertical cannot reuse the gust column of a stored GAF "
                "table.", hint="remove gaf_file / qhh_file")


def uvlm_shape_rule(pc, vals, rep):
    """The UVLM route keeps its own two gust shapes."""
    from ..gust_shapes import UVLM_SHAPES
    if "gust_shape" in pc.values and str(vals.get("gust_shape")).lower() not in UVLM_SHAPES:
        rep.add("CFG-GUST-010", Severity.ERROR, f"The gust shape {vals.get('gust_shape')!r} is not available for the UVLM: choose sharp or 1-cos "
                "(the ramp, sine and table shapes are for the gust response analysis).", field_name="gust_shape",
                location=pc.location("gust_shape"), hint="gust_shape 1-cos")


def _zaero_gust_cards(path) -> dict | None:
    """The GLOADS / CGUST ids of ``path`` when it is a ZAERO deck (flaap.io.deck_ase.card_ids), else None."""
    try:
        from ..io.deck_ase import card_ids
        ids = card_ids(path)
    except Exception:                                   # noqa: BLE001 - the deck reader reports an unreadable deck
        return None
    return ids if ids.get("zaero") else None


def gust_psd_rules(pc, vals, rep):
    """CFG-GUST-03x: tabulated gust PSD, frequency lines, frequency-domain method, structural damping g, node and
    reaction outputs."""
    from ..gust import GAF_INTERPS, GUST_METHODS, TURBULENCE_METHODS
    from ..gust_shapes import PSD_INTERPS, psd_from_values, reaction_pairs, MOTION_DOFS

    def add(code, key, msg, sev=Severity.ERROR, hint=None):
        rep.add(code, sev, msg, field_name=key, location=pc.location(key), hint=hint)
    kind = str(vals.get("gust_psd", "vonkarman")).lower()
    cont = vals.get("mode") in _CONT
    if "gust_method" in pc.values and str(vals.get("gust_method")).lower() not in GUST_METHODS:
        add("CFG-GUST-033", "gust_method", W.choice_message("gust_method", vals.get("gust_method"), GUST_METHODS),
            hint="gust_method rfa")
    if cont and kind in ("table", "deck"):
        if kind == "table" and not vals.get("gust_psd_table") and not vals.get("gust_psd_file"):
            add("CFG-GUST-030", "gust_psd", "The tabulated turbulence spectrum needs a PSD table: give the table "
                "inline or a file.", hint="gust_psd_table 0, 1.0, 10, 1.0")
        elif kind == "deck" and not vals.get("aero_deck"):
            add("CFG-GUST-030", "gust_psd", "gust_psd deck reads RANDPS / TABRND1 from the Nastran aero deck: give "
                "aero_deck.", hint="aero_deck <deck.bdf>")
        else:
            f = vals.get("gust_psd_file") if kind == "table" else vals.get("aero_deck")
            p = Path(str(f)) if f else None
            if p is not None and not p.is_absolute():
                p = Path(pc.base_dir) / p
            zcards = _zaero_gust_cards(p) if kind == "deck" and p is not None and p.is_file() else None
            if p is not None and not p.is_file():
                add("CFG-GUST-031", "gust_psd_file" if kind == "table" else "aero_deck",
                    f"The file {f!r} was not found ({p}).")
            elif zcards is not None:                    # a ZAERO deck: its turbulence is a CGUST card of a GLOADS
                g = zcards.get("GLOADS") or []
                # the first clause says what to do (Studio shows it alone under the field)
                add("CFG-GUST-031", "gust_psd",
                    ((f"Leave {W.label('gust_psd')} empty: the {W.label('aero_deck_gloads')} is set"
                      if vals.get("aero_deck_gloads") not in (None, "", "none") else
                      f"Set the {W.label('aero_deck_gloads')} instead") + f" ({p.name} is a ZAERO deck, whose "
                     f"turbulence is the CGUST card of GLOADS {', '.join(map(str, g))}); {W.label('gust_psd')} deck "
                     "reads the Nastran RANDPS / TABRND1 cards." if g else
                     f"{p.name} is a ZAERO deck without a GLOADS card with a CGUST, and {W.label('gust_psd')} deck "
                     "reads the Nastran RANDPS / TABRND1 cards: give the spectrum here."),
                    hint=("aero_deck_gloads auto   # and remove the gust_psd line" if g else
                          "gust_psd dryden   # with turbulence_length and turbulence_intensity"))
            else:
                try:
                    psd_from_values(vals, pc.base_dir)
                except (ValueError, OSError) as e:
                    add("CFG-GUST-031", "gust_psd_table" if kind == "table" and vals.get("gust_psd_table")
                        else "gust_psd_file" if kind == "table" else "gust_psd", str(e))
    for k in ("gust_psd_table", "gust_psd_file", "gust_psd_interp"):
        if k in pc.values and kind not in ("table", "deck") and not (k == "gust_psd_interp" and kind == "deck"):
            add("CFG-GUST-032", k, f"{W.label(k)} is only used with gust_psd table (or deck); it is ignored.",
                Severity.WARNING, hint="gust_psd table")
    for k, ch in (("gust_psd_interp", PSD_INTERPS), ("turbulence_method", ("auto",) + TURBULENCE_METHODS),
                  ("gaf_interp", GAF_INTERPS)):
        if k in pc.values and str(vals.get(k)).lower() not in ch:
            add("CFG-GUST-033", k, W.choice_message(k, vals.get(k), ch), hint=f"{k} {ch[0]}")
    if "gaf_interp" in pc.values and str(vals.get("turbulence_method" if cont else "gust_method", "rfa")).lower() not in ("direct", "auto"):
        add("CFG-GUST-033", "gaf_interp", "The GAF interpolation is only used with the direct frequency response "
            "(the Roger approximation does not interpolate); it is ignored.", Severity.WARNING,
            hint="turbulence_method direct" if cont else "gust_method direct")
    if "turbulence_frequencies" in pc.values:
        tf = vals.get("turbulence_frequencies")
        tf = tf if isinstance(tf, list) else [tf]
        ok = len(tf) == 3
        try:
            a, b, n = (float(x) for x in tf)
            ok = ok and 0 <= a < b and n >= 2 and float(n) == int(n)
        except (TypeError, ValueError):
            ok = False
        if not ok:
            add("CFG-GUST-034", "turbulence_frequencies", "The frequency lines need three numbers: the first and the "
                "last frequency [Hz] (0 <= first < last) and their count (2 or more).",
                hint="turbulence_frequencies 0.0, 10.0, 41")
    if "structural_damping_g" in pc.values:
        try:
            g = float(vals.get("structural_damping_g"))
            bad = not g >= 0
        except (TypeError, ValueError):
            bad, g = True, 0.0
        if bad:
            add("CFG-GUST-035", "structural_damping_g", "The structural damping g must be a number of 0 or more.",
                hint="structural_damping_g 0.03")
        elif g > 0.5:
            add("CFG-GUST-035", "structural_damping_g", f"The structural damping g = {g:g} is unusually large "
                "(g = 2 zeta; typical values 0.01 .. 0.06).", Severity.WARNING)
    rd = vals.get("response_dofs")
    if rd is not None:
        bad = [str(x) for x in (rd if isinstance(rd, list) else [rd]) if str(x).lower() not in MOTION_DOFS]
        if bad:
            add("CFG-GUST-036", "response_dofs", f"Unknown component(s) {', '.join(bad)}: use "
                f"{', '.join(MOTION_DOFS)}.", hint="response_dofs uz")
        if "response_nodes" not in pc.values:
            add("CFG-GUST-036", "response_dofs", "The response components are only used with response nodes; they "
                "are ignored.", Severity.WARNING, hint="response_nodes 1")
    if "reaction_dofs" in pc.values:
        try:
            reaction_pairs(vals.get("reaction_dofs"))
        except ValueError as e:
            add("CFG-GUST-037", "reaction_dofs", str(e), hint="reaction_dofs 11, rz")
        if str(vals.get("structure", "")).lower() != "nastran":
            add("CFG-GUST-037", "reaction_dofs", "Constraint forces need the FE matrices of a Nastran bulk deck "
                "(structure nastran with a .bdf / .dat).", hint="structure nastran")


def register(routes: dict) -> None:
    """Add GUST_SHAPE_KEYS, GUST_PSD_KEYS, their mode use and gust_shape_rules / gust_psd_rules to the gust route;
    the UVLM shape rule."""
    spec = routes.get("gust")
    if spec is not None and "gust_psd" not in spec.known_keys:
        mk = dict(spec.mode_keys)
        mk.update(GUST_SHAPE_USE)
        mk.update(GUST_PSD_USE)
        mk.update(GUST_METHOD_USE)
        routes["gust"] = dataclasses.replace(spec, key_groups=tuple(spec.key_groups) + (GUST_SHAPE_KEYS, GUST_PSD_KEYS, GUST_METHOD_KEYS),
                                             validators=tuple(spec.validators) + (gust_shape_rules, gust_psd_rules),
                                             mode_keys=mk)
    u = routes.get("uvlm")
    if u is not None and uvlm_shape_rule not in u.validators:
        routes["uvlm"] = dataclasses.replace(u, validators=tuple(u.validators) + (uvlm_shape_rule,))
