"""Route ``modal`` / modes ``correlation`` and ``update``: ground vibration test against the model (config keys in
:mod:`flaap.launcher.gvt_spec`, numerics in :mod:`flaap.gvt`).

``gvt.txt`` (kind ``gvt``): ``pairs`` (test mode, model mode, frequencies, error, MAC), ``mac`` (test x model),
``auto_mac`` (test x test), ``points`` (test point, nearest node, distance, agreement per point) and
``measured_frequencies``, a line for the config of any other analysis.  Mode ``update`` adds ``parameters`` and
``sensitivity`` and writes the fitted settings as config lines to ``updated_structure.txt``; its ``modes.txt`` is the
fitted model.
"""
from __future__ import annotations

import warnings

import numpy as np

from .. import gvt as G
from ..errors import InputError
from ..notices import warn
from . import runner as R
from . import words_spec as W
from .builder import (FILE_MODE_STRUCTURES, _material, _path, build_case, build_structure, fe_factors,
                      measured_frequencies)
from .gvt_spec import as_list, is_deck, test_format
from .import_spec import build_import

EXTRA_MODES = 4                                        # model modes beyond the test modes, for a free choice of pairs
MIN_ELASTIC_HZ = 1e-3


def load_test(v, base, log=print) -> tuple[G.TestModes, np.ndarray, np.ndarray]:
    """Test modes of ``test_modes_file`` in the axes of the model, their damping ratios and numbers in the file."""
    from ..structures.transform import transform_from_values, transform_points
    fmt = test_format(v["test_modes_file"])
    src = _path(v, "test_modes_file", base)
    if fmt is None:
        raise InputError(f"{W.label('test_modes_file')}: the ending of {src} is not known.",
                         field_name="test_modes_file", hint=W.KEY_SYNTAX["test_modes_file"])
    tv = {"structure_file": str(src), "modal_mass": "unit"}            # the masses are not used
    if v.get("test_length_scale") is not None:
        tv.update(length_scale=float(v["test_length_scale"]), units="given")
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            mm, _ = build_import(fmt, tv, base, None, log)
            zeta = np.asarray((getattr(mm, "info", None) or {}).get("zeta") or mm.damping, float)
    except InputError:
        raise
    except (ValueError, OSError, KeyError, IndexError) as exc:
        raise InputError(f"The test modes could not be read: {exc}", field_name="test_modes_file") from exc
    sel = [int(float(x)) for x in as_list(v.get("test_modes_select"))]
    if sel:
        if max(sel) > mm.nmodes or min(sel) < 1:
            raise InputError(f"{W.label('test_modes_select')}: the file has {mm.nmodes} modes.",
                             field_name="test_modes_select", hint="test_modes_select 1")
        mm, zeta = mm.select([i - 1 for i in sel]), zeta[[i - 1 for i in sel]]
    T = transform_from_values({"struct_rotate": v.get("test_rotate"), "struct_translate": v.get("test_translate")})
    f = np.asarray(mm.freq_hz, float)
    if np.any(~(f > 0)):
        raise InputError(f"Test mode {int(np.argmax(~(f > 0))) + 1} has no frequency above 0 Hz.",
                         field_name="test_modes_file", hint="Leave it out with test_modes_select")
    sh = np.asarray(mm.shapes)
    test = G.TestModes(transform_points(mm.nodes, T), sh[:, :3, :], f,
                       None if mm.node_ids is None else np.asarray(mm.node_ids), T.matrix, name=str(src),
                       rotations=sh[:, 3:6, :] if sh.shape[1] >= 6 else None)
    log(f"  test: {test.nmodes} modes at {test.points.shape[0]} points, {int(test.measured.sum())} measured directions"
        + (f" and {int(test.measured_rot.sum())} measured rotations" if test.has_rotations else ""))
    return test, zeta, np.array(sel or range(1, test.nmodes + 1), int)


def _model(v, base, log=print):
    """Modal model without a repeat of the warnings and mode-count notes of the first build."""
    from ..structures.modal import MODE_COUNT_NOTES
    n = len(MODE_COUNT_NOTES)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        modal = build_structure(v, base, log)[0]
    del MODE_COUNT_NOTES[n:]
    return modal


def _correlate(test, modal, v):
    nodes, shapes, f, _, _ = R._modal_arrays(modal)
    sh = np.array(shapes, float)
    sh[:, :, ~(np.asarray(f) > MIN_ELASTIC_HZ)] = 0.0                  # rigid-body modes take no part
    far = v.get("test_max_distance")
    return G.correlate(test, nodes, sh, f, float(v["min_mac"]), None if far is None else float(far),
                       dofs=str(v.get("mac_dofs", "measured")), degenerate_tol=float(v.get("degenerate_tol", 1e-4)))


def _check(c: G.Correlation, test, modal, numbers):
    used = test.measured.any(axis=1)
    size = float(np.linalg.norm(np.ptp(np.asarray(modal.nodes, float), axis=0)))
    d = np.where(used, c.distance, 0.0)
    if d.max() > 0.05 * size:
        i = int(np.argmax(d))
        warn(f"test point {test.ids[i]} is {d[i]:.3g} m from the nearest node of the model ({size:.3g} m across): check "
             "the length unit, rotation and shift of the test geometry")
    A = c.auto_mac - np.diag(np.diag(c.auto_mac))
    if A.size and A.max() > 0.5:
        i, j = np.unravel_index(int(np.argmax(A)), A.shape)
        warn(f"test modes {numbers[min(i, j)]} and {numbers[max(i, j)]} look alike at the test points (MAC {A.max():.2f}): too few points or "
             "directions to tell them apart, so their pairs are uncertain")
    if not c.pairs:
        warn("no test mode resembles a mode of the model: check the axes, the length unit and the measured directions")


def _tables(c, test, zeta, numbers, modal, start=None):
    """Result dictionary of a comparison; ``start`` = correlation before the update."""
    of = dict(c.pairs)
    before = dict(start.pairs) if start is not None else {}
    rows = []
    for i in range(test.nmodes):
        j = of.get(i)
        r = {"test_mode": int(numbers[i]), "test_hz": R._num(test.freq_hz[i]),
             "model_mode": None if j is None else j + 1, "model_hz": None if j is None else R._num(c.freq_fe[j]),
             "error_percent": None if j is None else R._num(100 * (c.freq_fe[j] / test.freq_hz[i] - 1), 4),
             "mac": R._num(c.mac[i].max(initial=0.0) if j is None else c.mac_of_pair(i, j), 4)}
        if c.pair_kind:                                  # degenerate groups paired as subspaces: say which pairs
            r["pairing"] = c.pair_kind.get(i, "mode") if j is not None else None
        if start is not None:
            k = before.get(i)
            r["start_error_percent"] = None if k is None else R._num(100 * (start.freq_fe[k] / test.freq_hz[i] - 1), 4)
            r["start_mac"] = None if k is None else R._num(start.mac[i, k], 4)
        if np.any(zeta > 0):
            r["test_damping"] = R._num(zeta[i], 4)
        rows.append(r)
    ids = getattr(modal, "node_ids", None)
    nid = np.arange(1, len(modal.nodes) + 1) if ids is None else np.asarray(ids)
    pts = [{"point": int(test.ids[p]), "x": R._num(test.points[p, 0]), "y": R._num(test.points[p, 1]),
            "z": R._num(test.points[p, 2]), "node": int(nid[c.node[p]]), "distance": R._num(c.distance[p], 4),
            "agreement": None if not np.isfinite(c.comac[p]) else R._num(c.comac[p], 4)}
           for p in range(test.points.shape[0])]
    size = float(np.linalg.norm(np.ptp(np.asarray(modal.nodes, float), axis=0)))
    for r in pts:
        r["distance"] = 0.0 if r["distance"] < 1e-9 * size else r["distance"]
    used = {j for _, j in c.pairs}
    out = {"test_modes": [int(n) for n in numbers], "pairs": rows,
           "model_modes_without_test": [j + 1 for j in range(c.freq_fe.size)
                                        if j not in used and c.freq_fe[j] > MIN_ELASTIC_HZ],
           "mac": R.jlist(c.mac, 4), "auto_mac": R.jlist(c.auto_mac, 4), "points": pts}
    if c.rotations:                                      # only then: translation-only results keep their old file
        out["mac_dofs"] = "translations and rotations"
        out["mac_rotation_length"] = R._num(c.rot_length, 6)
    if c.subspaces:
        out["subspaces"] = [{"test_modes": " ".join(str(int(numbers[i])) for i in g["test"]),
                             "model_modes": " ".join(str(j + 1) for j in g["model"]),
                             "cos2_principal_angles": " ".join(f"{x:.4f}" for x in g["cos2"])} for g in c.subspaces]
    return out


def _summary(out, c, n):
    e = 100 * c.error
    out.summary.update({"gvt_test_modes": int(n), "gvt_pairs": len(c.pairs)})
    if c.pairs:
        k = int(np.argmax(np.abs(e)))
        out.summary.update({"gvt_max_error_percent": R._num(e[k], 4),
                            "gvt_rms_error_percent": R._num(np.sqrt(np.mean(e ** 2)), 4),
                            "gvt_min_mac": R._num(min(c.mac_of_pair(i, j) for i, j in c.pairs), 4)})


def route_gvt(out, v, base):
    v = {k: x for k, x in v.items() if k != "rigid_body_axes"}        # mode numbers = those of measured_frequencies
    update = v.get("mode") == "update"
    test = zeta = numbers = None
    if v.get("test_modes_file"):
        test, zeta, numbers = load_test(v, base, out.log)
    listed = measured_frequencies(v) if update and test is None else []
    if test is None and not listed:
        raise InputError("There are no measured modes to compare with.", field_name="test_modes_file",
                         hint=W.KEY_SYNTAX["test_modes_file"])
    v.pop("measured_frequencies", None)                                # the computed frequencies are what is judged
    if v.get("nmodes") is None and (str(v.get("structure", "goland")) not in FILE_MODE_STRUCTURES or is_deck(v)):
        v["nmodes"] = (test.nmodes if test is not None else max(n for n, _ in listed)) + EXTRA_MODES
    if update:
        return _route_update(out, v, base, test, zeta, numbers, listed)
    case = build_case(v, base, need_aero=False, log=out.log)
    R.write_modes(out, case)
    out.stage("Comparison with the test")
    c = _correlate(test, case.modal, v)
    _check(c, test, case.modal, numbers)
    data = _tables(c, test, zeta, numbers, case.modal)
    data["measured_frequencies"] = [x for i, j in c.pairs for x in (j + 1, R._num(test.freq_hz[i]))]
    out.data("gvt", data, "gvt", "Ground vibration test against the model")
    _summary(out, c, test.nmodes)
    _log_pairs(out, data["pairs"])
    if v.get("plots", True):
        out.stage("Figures")
        _plot_mac(out, c.mac, numbers, "test mode")
    return case


def _log_pairs(out, rows):
    out.log("  test mode      Hz   model mode      Hz   error %    MAC")
    for r in rows:
        if r["model_mode"] is None:
            out.log(f"  {r['test_mode']:9d} {r['test_hz']:7.3f}   no pair (best MAC {r['mac']:.2f})")
        else:
            out.log(f"  {r['test_mode']:9d} {r['test_hz']:7.3f} {r['model_mode']:12d} {r['model_hz']:7.3f} "
                    f"{r['error_percent']:9.2f} {r['mac']:6.3f}")


# ------------------------------------------------------------------------------------------------ updating
def start_value(v, key) -> float:
    """Value of a structure key in the start model, defaults included."""
    if v.get(key) is not None:
        return float(v[key])
    if key in ("young", "poisson", "material_density"):
        return float(_material(v)[1][("young", "poisson", "material_density").index(key)])
    if key == "thickness":
        return 0.002                                                   # default of the plate and mesh structures
    if key == "beam_cg":
        return float(v["beam_ea"])                                     # default: on the elastic axis
    raise InputError(f"{W.label(key)} has no start value.", field_name=key, hint=W.KEY_SYNTAX.get(key))


def _parameters(v):
    """(names, start values, setter(p) -> values of the changed model)."""
    names = [str(x) for x in as_list(v.get("update_parameters"))]
    if not names:
        raise InputError("Model updating needs at least one parameter to fit.", field_name="update_parameters",
                         hint=W.KEY_SYNTAX["update_parameters"])
    if str(v.get("structure")) == "nastran":
        names = [n.upper() for n in names]
        have = fe_factors(v)

        def with_values(p):
            f = {**have, **{n: float(x) for n, x in zip(names, p)}}
            return {"fe_factors": [y for n, x in f.items() for y in (n, x)]}
        return names, np.array([have.get(n, 1.0) for n in names]), with_values
    names = [n.lower() for n in names]
    return names, np.array([start_value(v, n) for n in names]), lambda p: {n: float(x) for n, x in zip(names, p)}


def _route_update(out, v, base, test, zeta, numbers, listed):
    out.stage("Start model")
    names, p0, with_values = _parameters(v)
    m0 = _model(v, base, out.log)
    if not hasattr(m0, "omega"):
        raise InputError("Model updating needs a structure with separate modes.", field_name="structure")
    if test is None:
        n0, s0, f0 = np.asarray(m0.nodes), np.asarray(m0.shapes)[:, :3, :], np.asarray(m0.freq_hz)
        bad = [n for n, _ in listed if n > f0.size or f0[n - 1] <= MIN_ELASTIC_HZ]
        if bad:
            raise InputError(f"Measured frequencies: mode {bad[0]} is not an elastic mode of the model "
                             f"({f0.size} modes).", field_name="measured_frequencies", hint="Raise nmodes")
        numbers = np.array([n for n, _ in listed], int)                # the start modes stand in for the test shapes
        test = G.TestModes(n0, s0[:, :, numbers - 1], [hz for _, hz in listed], getattr(m0, "node_ids", None),
                           name="start model")
        zeta, from_file = np.zeros(len(listed)), False
        c0 = _correlate(test, m0, v)
        pairs = c0.pairs = [(i, n - 1) for i, n in enumerate(numbers)]
    else:
        from_file = True
        c0 = _correlate(test, m0, v)
        _check(c0, test, m0, numbers)
        pairs = c0.pairs
    if len(names) > len(pairs):
        warn(f"{len(names)} parameters are fitted to {len(pairs)} modes: the result is one of many that fit; use fewer "
             "parameters")
    out.stage("Model updating")

    def quiet(*_):
        return None

    def shape_mac(modal):
        c = _correlate(test, modal, v)
        return c.freq_fe, c.mac

    r = G.update_parameters(lambda p: _model({**v, **with_values(p)}, base, quiet), names, p0, test.freq_hz, shape_mac,
                            pairs=pairs, mac_weight=float(v["update_mac_weight"]),
                            regularization=float(v["update_regularization"]),
                            max_change=float(v["update_max_change"]), log=out.log,
                            progress=lambda n: out.log(f"  model {n} solved") if n % 10 == 0 else None)
    new = with_values(r.p)
    case = build_case({**v, **new}, base, need_aero=False, log=out.log)
    R.write_modes(out, case)
    c = _correlate(test, case.modal, v)
    c.pairs = [(i, int(j)) for (i, _), j in zip(pairs, r.mode)]        # the modes the fit followed
    c.comac = G.comac(test.shapes, c.shapes_fe, c.pairs, test.measured)
    data = _tables(c, test, zeta, numbers, case.modal, c0)
    data["target"] = "test modes file" if from_file else "measured frequencies"
    if not from_file:                                                  # shapes compared with the start model: no points
        del data["points"], data["auto_mac"]
    data["measured_frequencies"] = [x for i, j in c.pairs for x in (j + 1, R._num(test.freq_hz[i]))]
    data["parameters"] = [{"name": n, "start": R._num(a), "updated": R._num(b), "change_percent": R._num(100 * (b / a - 1), 4),
                           "remark": "at the limit" if n in r.at_limit else "no influence" if n in r.weak
                           else "not separable" if n in r.inseparable else "ok"} for n, a, b in zip(names, r.p0, r.p)]
    data["sensitivity_modes"] = [int(numbers[i]) for i, _ in pairs]
    data["sensitivity"] = R.jlist(r.sensitivity, 4)
    out.data("gvt", data, "gvt", "Model updated to the test")
    lines = [f"{k} {', '.join(x if isinstance(x, str) else f'{x:.6g}' for x in as_list(y))}" for k, y in new.items()]
    (out.dir / "updated_structure.txt").write_text(
        "% Fitted settings: replace these lines in the config of any analysis of this structure\n" + "\n".join(lines) + "\n",
        encoding="utf-8")
    out.file("updated_structure.txt", "data", "Fitted settings as config lines")
    for n in r.at_limit:
        warn(f"{n} stopped at the largest allowed change: the test may ask for more, or the difference has another cause")
    if r.weak:
        warn(f"{', '.join(r.weak)}: practically no influence on the measured modes, so the value was not identified")
    if r.inseparable:
        warn(f"{', '.join(r.inseparable)}: the measured modes cannot tell these parameters apart; only their combined "
             "effect is identified")
    if not r.converged:
        warn("model updating stopped before it converged; the values are the best found")
    lost = [int(numbers[i]) for (i, j) in c.pairs if c.mac_of_pair(i, j) < float(v["min_mac"])]
    if lost:
        warn(f"after the fit the shapes of test modes {lost} no longer match the paired model modes")
    _summary(out, c, test.nmodes)
    e0 = 100 * c0.error
    out.summary.update({"gvt_start_rms_error_percent": R._num(np.sqrt(np.mean(e0 ** 2)), 4),
                        "gvt_start_max_error_percent": R._num(e0[int(np.argmax(np.abs(e0)))], 4),
                        "gvt_models_solved": int(r.n_builds), "gvt_updated_settings": "; ".join(lines).replace(",", " ")})
    _log_pairs(out, data["pairs"])
    out.log("  " + "\n  ".join(lines))
    if v.get("plots", True):
        out.stage("Figures")
        _plot_mac(out, c.mac, numbers, "test mode" if from_file else "start mode")
        _plot_errors(out, data["pairs"])
    return case


# ------------------------------------------------------------------------------------------------- figures
def _plot_mac(out, M, numbers, what):
    plt = R._plt()
    M = np.asarray(M)
    fig, ax = plt.subplots(figsize=(1.8 + 0.5 * max(M.shape[1], 5), 1.5 + 0.45 * max(M.shape[0], 4)))
    im = ax.imshow(M, vmin=0, vmax=1, cmap="Blues", aspect="auto")
    if M.size <= 400:
        for (i, j), x in np.ndenumerate(M):
            if x >= 0.05:
                ax.text(j, i, f"{x:.2f}", ha="center", va="center", fontsize=7, color="w" if x > 0.6 else "k")
    ax.set_xticks(range(M.shape[1]), [str(j + 1) for j in range(M.shape[1])])
    ax.set_yticks(range(M.shape[0]), [str(n) for n in numbers])
    ax.set_xlabel("model mode")
    ax.set_ylabel(what)
    fig.colorbar(im, ax=ax, label="MAC")
    out.savefig(fig, "gvt_mac.png", "Shape agreement (MAC)")


def _plot_errors(out, rows):
    rows = [r for r in rows if r["model_mode"] is not None and r["start_error_percent"] is not None]
    if not rows:
        return
    plt = R._plt()
    x = np.arange(len(rows))
    fig, ax = plt.subplots(figsize=(6.5, 3.4))
    ax.bar(x - 0.2, [r["start_error_percent"] for r in rows], 0.4, color="0.7", label="start")
    ax.bar(x + 0.2, [r["error_percent"] for r in rows], 0.4, color="C0", label="updated")
    ax.axhline(0, color="0.3", lw=0.8)
    ax.set_xticks(x, [str(r["test_mode"]) for r in rows])
    ax.set_xlabel("measured mode")
    ax.set_ylabel("frequency error [%]")
    ax.legend(frameon=False)
    out.savefig(fig, "gvt_errors.png", "Frequency error before and after the fit")
