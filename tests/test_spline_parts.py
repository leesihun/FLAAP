"""A flap that is a separate part of the finite element model gets its own spline (flaap.launcher.spline_parts)."""
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from flaap.geometry import Surface, build_mesh
from flaap.launcher.builder import build_case, elastic_aero_modes
from flaap.launcher.parser import parse_config
from flaap.launcher.specs import resolve
from flaap.launcher.spline_parts import _pair, align_boxes, find_parts, split, summary

ROOT = Path(__file__).resolve().parents[1]
DECK = (ROOT / "configs" / "freeplay" / "ex10" / "wing_flap_hinge.bdf").as_posix()
BASE = f"""model flutter
mode pk
structure nastran
structure_file {DECK}
units si
nmodes 5
symmetry symmetric
bref 0.25
mach 0.0
density 1.225
velocities 60, 140, 41
"""


def _case(tmp_path, extra, deck=DECK, nmodes=5):
    cfg = tmp_path / "c.txt"
    cfg.write_text(BASE.replace(DECK, deck).replace("nmodes 5", f"nmodes {nmodes}") + extra, encoding="utf-8")
    out = resolve(parse_config(cfg))
    vals = out[0].values if hasattr(out[0], "values") and not isinstance(out[0], dict) else out[0]
    return build_case(dict(vals), tmp_path, with_controls=False, log=lambda *a: None)


ONE = "surface1 wing, 0,0,0,0.5,0,1.0,0,0.5,{},8\n"
TWO = ("surface1 wing, 0,0,0,0.355,0,1.0,0,0.355,6,8\nsurface2 flap, 0.355,0,0,0.145,0.355,1.0,0,0.145,2,8\n"
       "spline_scope surface\n")


def _flap_rotation(case, extra=None):
    """Aero modes of a unit rotation of the flap about its hinge line x = 0.355 (wing at rest)."""
    m = case.modal
    phi = np.zeros((len(m.nodes), 6, 1))
    flap = m.nodes[:, 0] > 0.355
    phi[flap, 2, 0] = -(m.nodes[flap, 0] - 0.355)
    mod = SimpleNamespace(nodes=m.nodes, node_ids=m.node_ids, shapes=phi, dof_vectors=lambda: phi.reshape(-1, 1))
    ex = dict(case.extra, spline_rotations=False)
    return elastic_aero_modes(ex["spline_plan"], case.mesh, mod, case.values, ["flap"], ex, lambda *a: None)


@pytest.mark.parametrize("surfaces", [ONE.format(8), ONE.format(13), TWO])
def test_flap_rotation_is_exact_on_every_box(tmp_path, surfaces):
    case = _case(tmp_path, surfaces)
    reg, = case.extra["spline_parts"].regions
    assert reg.side == 1 and reg.slope * reg.s[0] + reg.mid[0] == pytest.approx(0.355, abs=1e-9)
    edges = np.unique(np.round(case.mesh.corners[:, :, 0], 6))
    assert np.abs(edges - 0.355).min() < 1e-6                     # a row of box edges on the hinge line
    md = _flap_rotation(case)
    aft = case.mesh.colloc[:, 0] > 0.355
    assert np.allclose(md.hx_c[:, 0], np.where(aft, -1.0, 0.0), atol=1e-6)
    assert np.allclose(md.h_f[:, 0], np.where(aft, 0.355 - case.mesh.force_point[:, 0], 0.0), atol=1e-7)


def test_joined_keeps_one_spline_and_the_given_boxes(tmp_path):
    case = _case(tmp_path, ONE.format(8) + "spline_parts joined\n")
    assert np.allclose(np.unique(np.round(case.mesh.corners[:, :, 0], 6)), np.linspace(0, 0.5, 9))
    err = np.abs(_flap_rotation(case).hx_c[:, 0] + (case.mesh.colloc[:, 0] > 0.355))
    assert err.max() > 0.2                                        # the slope jump is smeared


@pytest.mark.parametrize("extra, joined, off", [("", False, 0.0), ("spline_parts joined\n", True, 0.32)])
def test_summary_gives_the_hinge_and_its_distance_to_the_box_edges(tmp_path, extra, joined, off):
    case = _case(tmp_path, ONE.format(8) + extra)
    s = summary(case.extra["spline_parts"], case.mesh, joined)
    row, = s["parts"]
    assert s["joined"] is joined and row["x"] == pytest.approx(0.355, abs=1e-9)
    assert row["edge_off"] == pytest.approx(off, abs=1e-6)        # 8 equal boxes: edge at 0.375, 0.02 / 0.0625


def test_align_controls_no_keeps_the_given_boxes(tmp_path):
    case = _case(tmp_path, ONE.format(8) + "align_controls no\n")
    assert np.allclose(np.unique(np.round(case.mesh.corners[:, :, 0], 6)), np.linspace(0, 0.5, 9))
    assert case.extra["spline_parts"] is not None


def test_connected_model_has_no_parts(tmp_path):
    case = _case(tmp_path, ONE.format(8))
    fe = case.extra["nastran_fe"]
    joined = SimpleNamespace(deck=SimpleNamespace(**{**vars(fe.deck), "rbe2": [(1, int(case.modal.node_ids[0]), "123456",
                             [int(g) for g in case.modal.node_ids])]}))
    assert find_parts({"nastran_fe": joined}, case.modal, case.mesh) is None


def _plate(x0, x1, y0, y1, sweep=0.0, nx=6, ny=9):
    x, y = np.meshgrid(np.linspace(x0, x1, nx), np.linspace(y0, y1, ny))
    return np.c_[(x + sweep * y).ravel(), y.ravel(), np.zeros(x.size)]


@pytest.mark.parametrize("sweep", [0.0, 0.7])
def test_swept_partial_span_flap(sweep):
    wing = np.r_[_plate(0, 1.4, 0, 4, sweep, 8, 17), _plate(1.5, 2.0, 0, 0.9, sweep, 4, 5),
                 _plate(1.5, 2.0, 3.1, 4, sweep, 4, 5)]
    flap = _plate(1.45, 2.0, 1, 3, sweep)
    r = _pair(wing, flap, 0.0)
    assert r is not None and r.side == 1 and r.slope == pytest.approx(sweep, abs=0.02)
    assert (r.s0, r.s1) == pytest.approx((1.0, 3.0))
    P = np.array([[1.8 + 2 * sweep, 2, 0], [1.2 + 2 * sweep, 2, 0], [1.8 + 0.5 * sweep, 0.5, 0]])
    assert r.contains(P).tolist() == [True, False, False]


def test_leading_edge_flap_and_a_tail_far_behind():
    r = _pair(_plate(0.32, 2, 0, 4), _plate(0, 0.3, 0, 4), 0.0)
    assert r.side == -1 and r.contains(np.array([[0.1, 2, 0], [0.5, 2, 0]])).tolist() == [True, False]
    assert _pair(_plate(0, 2, 0, 4), _plate(5, 6, 0, 2), 0.0) is None          # a tail is not a hinged part
    assert _pair(_plate(0, 2, 0, 4), _plate(0.5, 1.5, 0, 4), 0.0) is None      # a doubler lies on the wing


def test_split_keeps_a_part_with_few_nodes_in_the_main_spline():
    parts = SimpleNamespace(node_label=np.array([0] * 6 + [1] * 3))
    out = split(parts, np.array([0, 0, 0, 1]), np.arange(9))
    assert len(out) == 1 and out[0][1].all() and out[0][2].tolist() == list(range(6))


def test_varying_hinge_fraction_is_reported():
    """A constant-chord flap on a tapered wing: equal chord fractions cannot follow its hinge line."""
    from flaap.notices import FlaapNotice
    wing = np.r_[np.c_[np.tile(np.linspace(0, 1, 7), 9) * np.repeat(np.linspace(1.6, 0.6, 9), 7),
                       np.repeat(np.linspace(0, 4, 9), 7), np.zeros(63)]]
    y = np.repeat(np.linspace(0, 4, 9), 4)
    flap = np.c_[1.65 - 0.25 * y + np.tile(np.linspace(0, 0.35, 4), 9), y, np.zeros(36)]
    X = np.r_[wing, flap]
    quads = [(1, 1, (i * 7 + j, i * 7 + j + 1, i * 7 + j + 8, i * 7 + j + 7)) for i in range(8) for j in range(6)]
    quads += [(1, 1, tuple(63 + k for k in (i * 4 + j, i * 4 + j + 1, i * 4 + j + 5, i * 4 + j + 4)))
              for i in range(8) for j in range(3)]
    quads = [(e, p, tuple(g + 1 for g in c)) for e, p, c in quads]
    deck = SimpleNamespace(shells={"quad": quads}, solids=[], shear=[], bars=[], rods=[], rbe2=[], rbar=[])
    modal = SimpleNamespace(nodes=X, node_ids=np.arange(1, len(X) + 1))
    sf = Surface("wing", (0, 0, 0), 2.0, (0, 4, 0), 1.0, 8, 8)
    extra = {"nastran_fe": SimpleNamespace(deck=deck)}
    assert find_parts(extra, modal, build_mesh([sf])) is not None
    with pytest.warns(FlaapNotice, match="CFG-SPLINE-005"):
        align_boxes([sf], {}, extra, modal, lambda *a: None)
    assert sf.chord_spacing == "linear"


@pytest.mark.parametrize("surfaces", [ONE.format(8), TWO])
def test_nodal_loads_keep_force_moment_and_part(tmp_path, surfaces):
    """The spline transpose keeps the resultants of the box loads, and the loads of the flap stay on the flap nodes."""
    from flaap.nodal_loads import force_transfer
    case = _case(tmp_path, surfaces)
    msh = case.mesh
    F = np.random.default_rng(1).uniform(0.5, 1.5, msh.n)
    pts = np.asarray(msh.force_point, float)
    f = (force_transfer(case) @ F).reshape(-1, 6)
    nd = np.asarray(case.modal.nodes, float)

    def resultants(sel, box):
        fz, r = f[sel, 2], nd[sel]
        got = fz.sum(), (r[:, 1] * fz + f[sel, 3]).sum(), (-r[:, 0] * fz + f[sel, 4]).sum()
        return got, (F[box].sum(), (pts[box, 1] * F[box]).sum(), (-pts[box, 0] * F[box]).sum())
    flap_box = msh.corners[:, :, 0].mean(axis=1) > 0.355
    for sel, box in ((nd[:, 0] < 1e9, flap_box | True), (nd[:, 0] > 0.355, flap_box)):
        got, want = resultants(sel, box)
        assert got == pytest.approx(want, rel=1e-8)


def test_margin_analyzer_uses_the_parts(tmp_path):
    """The headless margin splines a new modal model with the same parts as the route."""
    from flaap.margin import FlutterMarginAnalyzer
    case = _case(tmp_path, ONE.format(8))
    h = FlutterMarginAnalyzer(case, log=lambda *a: None).aero_modes(case.modal).h_f
    names = [f"m{i}" for i in range(h.shape[1])]
    ref = elastic_aero_modes(case.extra["spline_plan"], case.mesh, case.modal, case.values, names, case.extra, lambda *a: None).h_f
    joined = _case(tmp_path, ONE.format(8) + "spline_parts joined\nalign_controls no\n")
    assert np.allclose(h, ref, atol=1e-10 * np.abs(ref).max())
    hj = FlutterMarginAnalyzer(joined, log=lambda *a: None).aero_modes(joined.modal).h_f
    assert np.abs(hj - h).max() > 1e-3 * np.abs(ref).max()


def _full_span_deck(path):
    """The flap deck with its mirror image: both halves clamped at y = 0, not connected."""
    def far(g):
        return str(int(g) + 10000)
    out = []
    for ln in Path(DECK).read_text().splitlines():
        if ln.startswith("$"):
            continue
        out.append(ln)
        a = [ln[i:i + 8].strip() for i in range(0, len(ln.rstrip()), 8)] or [""]
        c = a[0]
        if c == "GRID":
            b = [c, far(a[1]), a[2], a[3], "-" + a[4] if float(a[4]) else "0", a[5]]
        elif c == "CQUAD4":
            b = [c, far(a[1]), a[2], far(a[4]), far(a[3]), far(a[6]), far(a[5])]
        elif c == "CONM2":
            b = [c, far(a[1]), far(a[2]), a[3], a[4]]
        elif c == "RBE2":
            b = [c, far(a[1]), far(a[2]), a[3], far(a[4])]
        elif c == "CELAS2":
            b = [c, far(a[1]), a[2], far(a[3]), a[4], far(a[5]), a[6]]
        elif c == "SPC1":
            b = a[:3] + [far(g) for g in a[3:]]
        else:
            continue
        out.append("".join(f"{x:<8}" if i == 0 else f"{x:>8}" for i, x in enumerate(b)))
    text = "\n".join(out) + "\n"
    path.write_text(text.replace("      14\nENDDATA", "      28\nENDDATA"))
    return path.as_posix()


def test_full_span_structure_with_half_span_aerodynamics(tmp_path):
    """The symmetric modes of the full-span deck give the aero modes of the half model: the nodes of the left flap
    enter no spline, and the equal-frequency pairs are separated."""
    half = _case(tmp_path, ONE.format(8))
    deck = _full_span_deck(tmp_path / "full.bdf")
    full = _case(tmp_path, ONE.format(8), deck=deck, nmodes=10)
    lab, y = full.extra["spline_parts"].node_label, full.modal.nodes[:, 1]
    assert (lab == 1).sum() == (lab == -1).sum() == 84
    assert y[lab == -1].max() <= 0.0
    assert full.modal.nmodes == half.modal.nmodes == 5
    assert np.allclose(full.modal.omega, half.modal.omega, rtol=1e-5)
    for k in range(5):                    # generalized masses of both are those of one half
        a, b = full.modes.h_c[:, k], half.modes.h_c[:, k]
        a, b = a / np.sqrt(full.modal.gen_mass[k]), b / np.sqrt(half.modal.gen_mass[k])
        if k == 4:                        # in-plane mode: no motion normal to the wing
            assert np.abs(a).max() < 1e-6 and np.abs(b).max() < 1e-6
        else:
            assert np.linalg.norm(a * np.sign(a @ b) - b) < 1e-3 * np.linalg.norm(b)


def _pairs(mix):
    """Modal model of two halves that do not feel each other: every frequency twice, shapes mixed by ``mix``."""
    from flaap.structures.modal import ModalModel
    y = np.linspace(0.1, 1.0, 10)
    n = np.array([[x, s * yy, 0.0] for s in (1, -1) for x in (0.0, 0.5) for yy in y])
    right = n[:, 1] > 0
    phi = np.zeros((len(n), 6, 4))
    for m, f in enumerate((lambda q: q ** 2, lambda q: q * (n[:, 0] - 0.2))):
        w = f(np.abs(n[:, 1]))
        phi[right, 2, 2 * m] = w[right]
        phi[~right, 2, 2 * m + 1] = w[~right]
    for m in (0, 2):
        phi[:, :, m:m + 2] = phi[:, :, m:m + 2] @ mix
    return ModalModel(n, phi, np.array([10.0, 10.0, 30.0, 30.0]), np.full(4, 2.0))


@pytest.mark.parametrize("angle", [0.0, 0.3, 1.1])
def test_mixed_mirror_pairs_become_symmetric_and_antisymmetric(angle):
    from flaap.structures.modal import mode_parity, separate_mirror_pairs
    c, s = np.cos(angle), np.sin(angle)
    modal = _pairs(np.array([[c, -s], [s, c]]))
    new, changed = separate_mirror_pairs(modal)
    par, pur, _ = mode_parity(new.nodes, new.shapes)
    assert len(changed) == 4 and np.all(pur > 0.999)
    assert list(par) == ["sym", "anti", "sym", "anti"]
    assert np.allclose(new.omega, modal.omega) and np.allclose(new.gen_mass, modal.gen_mass)
    a, b = modal.shapes.reshape(-1, 4), new.shapes.reshape(-1, 4)      # same mass-normalized space
    assert np.allclose(a @ a.T, b @ b.T)


def test_pairs_without_a_partner_are_left_alone():
    from dataclasses import replace
    from flaap.structures.modal import separate_mirror_pairs
    modal = _pairs(np.eye(2))
    cut = replace(modal, shapes=modal.shapes[:, :, :1], omega=modal.omega[:1], gen_mass=modal.gen_mass[:1],
                  damping=modal.damping[:1])
    assert separate_mirror_pairs(cut)[1] == []
    apart = replace(modal, omega=np.array([10.0, 10.1, 30.0, 30.3]))
    assert separate_mirror_pairs(apart)[1] == []
