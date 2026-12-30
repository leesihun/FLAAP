"""Continuous gust: tabulated gust PSD (gust_psd table / deck), structural damping g as K (1 + i g), direct
frequency response on the tabulated GAFs and its k interpolation (fix group gust_psd, 2026-12-14)."""
import numpy as np
import pytest
from scipy.integrate import quad

from flaap import gust as G
from flaap import gust_shapes as GS
from flaap.aero.gaf import GAFTable
from flaap.aero.rfa import fit_roger
from flaap.launcher import parse_text, resolve
from flaap.timedomain import AeroelasticSystem

TWO_PI = 2 * np.pi


def _sdof_table(a=-0.3, qg=0.8):
    """1-mode GAF table with constant Q = a (aerodynamic stiffness) and constant gust column qg."""
    k = np.array([0.0, 0.25, 0.5, 1.0, 2.0])
    Q = np.full((k.size, 1, 1), a, complex)
    Qg = np.full((k.size, 1), qg, complex)
    return GAFTable(k, Q, Qg, 0.0, 0.5, ["mode 1"])


def test_flat_psd_table_sdof_rms_and_n0():
    """1 DOF, viscous damping, flat PSD S0 up to f_max: RMS = sqrt(S0 / (4 k c)), N0 = f_n (white noise)."""
    m, kst, zeta, S0, fmax = 1.0, TWO_PI ** 2, 0.05, 2.0, 200.0
    c = 2 * zeta * np.sqrt(kst * m)
    tb = GS.PsdTable([0.0, fmax], [S0, S0])
    assert tb.rms == pytest.approx(np.sqrt(S0 * fmax), rel=1e-12)
    om = np.linspace(0.0, TWO_PI * fmax, 400001)
    H = 1.0 / (kst - m * om ** 2 + 1j * c * om)
    res = G.turbulence_stats(om, H[:, None], 100.0, ["x"], spectrum=tb.psd_omega)
    rms = float(res["Abar"][0]) * tb.rms
    assert rms == pytest.approx(np.sqrt(S0 / (4 * kst * c)), rel=1e-4)
    assert float(res["N0"][0]) == pytest.approx(np.sqrt(kst / m) / TWO_PI, rel=2e-3)


def test_psd_table_interpolation_and_range():
    tb = GS.psd_table_from_list([1.0, 1.0, 10.0, 0.01], "loglog")           # S = f^-2 between the points
    assert tb(np.array([2.0, 5.0])) == pytest.approx([0.25, 0.04], rel=1e-12)
    assert tb.variance == pytest.approx(0.9, rel=1e-4)                       # int_1^10 f^-2 df
    assert tb(np.array([0.5, 11.0])).tolist() == [0.0, 0.0]                  # zero outside the table
    lin = GS.psd_table_from_list("0, 2, 4, 0, 10, 0")
    assert lin.variance == pytest.approx(4.0, rel=1e-12)                     # triangle 0..4 Hz, peak 2
    assert lin(np.array([2.0]))[0] == pytest.approx(1.0)
    with pytest.raises(ValueError):
        GS.psd_table_from_list([0, 1, 2])                                    # not pairs
    with pytest.raises(ValueError):
        GS.psd_table_from_list([2, 1, 1, 1])                                 # f not increasing


def test_psd_file_both_formats(tmp_path):
    p = tmp_path / "psd.txt"
    p.write_text("% gust psd\ninterp loglog\ntable psd\n  f  S\n  1  1\n  10  0.01\nend\n", encoding="utf-8")
    tb = GS.read_psd_file(p)
    assert tb.interp == "loglog" and tb(np.array([2.0]))[0] == pytest.approx(0.25)
    q = tmp_path / "plain.txt"
    q.write_text("# f S\n0 2\n4 0\n", encoding="utf-8")
    assert GS.read_psd_file(q).variance == pytest.approx(4.0)


def _deck(tmp_path):
    rows = ["SOL 146", "CEND", "RANDOM = 1031", "GUST = 3002", "FREQ = 40", "BEGIN BULK",
            "RANDPS,1031,1,1,1.0,,1032",
            ",".join(["TABRND1", "1032"] + [""] * 8 + ["0.", "2.", "10.", "2.", "ENDT"]),
            "GUST,3002,3002,0.5,0.,20.",
            "RLOAD1,3002,9999,,,1004",
            "DAREA,9999,11,1,2.0",
            ",".join(["TABLED1", "1004"] + [""] * 8 + ["0.", "0.", "0.01", "1.", "100.", "1.", "ENDT"]),
            "FREQ1,40,0.0,0.5,20",
            ",".join(["TABDMP1", "2000", "G"] + [""] * 7 + ["0.", "0.06", "10.", "0.06", "ENDT"]),
            "ENDDATA"]
    p = tmp_path / "deck.bdf"
    p.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return p


def test_deck_psd_units_and_frequency_lines(tmp_path):
    """RANDPS / TABRND1 x (GUST WG V)^2 x |DAREA A x TABLED1|^2, (in/s)^2/Hz -> (m/s)^2/Hz, FREQ1 lines."""
    tb = GS.read_deck_psd(_deck(tmp_path), length_scale=0.0254)
    s5 = 2.0 * (0.5 * 20.0 * 0.0254) ** 2 * 2.0 ** 2
    assert tb(np.array([5.0]))[0] == pytest.approx(s5, rel=1e-12)
    assert tb(np.array([0.0]))[0] == 0.0                                     # TABLED1 1004 is 0 at 0 Hz
    assert tb.freqs == pytest.approx(np.arange(21) * 0.5)
    assert any("TABDMP1 2000" in n for n in tb.notes)


def test_structural_damping_g_against_analytic():
    """K (1 + i g): direct solve, the closed loop on the RFA state space and frequency_response_gust all equal the
    analytic 1-DOF response q Qg / V / (k (1 + i g) - q a - m w^2)."""
    m, kst, g, V, rho = 2.0, 800.0, 0.06, 30.0, 1.2
    a, qg = -0.3, 0.8
    tab = _sdof_table(a, qg)
    q = 0.5 * rho * V * V
    w = TWO_PI * np.array([0.5, 2.0, np.sqrt((kst - q * a) / m) / TWO_PI, 6.0])
    Hx = q * qg / V / (kst * (1 + 1j * g) - q * a - m * w ** 2)
    M, K = np.array([[m]]), np.array([[kst]])
    eta, _ = G.frequency_response_gust(M, K, None, tab, V, rho, w, g=g)
    assert np.allclose(eta[:, 0], Hx, rtol=1e-12)
    sysm = AeroelasticSystem(M, K, fit_roger(tab, 2), names=["mode 1"])
    for method in ("direct", "rfa"):
        H = G.turbulence_frf(sysm, V, rho, w, ["eta:mode 1", "etadd:mode 1"], g=g, method=method, table=tab)
        assert np.allclose(H[:, 0], Hx, rtol=1e-7), method
        assert np.allclose(H[:, 1], -w ** 2 * Hx, rtol=1e-7), method
    # RMS for a flat PSD: the closed loop against the quadrature of the analytic |H|^2
    S0, fmax = 1.5, 10.0
    tb = GS.PsdTable([0.0, fmax], [S0, S0])
    om = np.linspace(1e-6, TWO_PI * fmax, 20001)
    H = G.turbulence_frf(sysm, V, rho, om, ["eta:mode 1"], g=g, method="rfa")
    rms = float(G.turbulence_stats(om, H, V, ["x"], spectrum=tb.psd_omega)["Abar"][0]) * tb.rms
    f_ex = lambda f: abs(q * qg / V / (kst * (1 + 1j * g) - q * a - m * (TWO_PI * f) ** 2)) ** 2 * S0  # noqa: E731
    fn = np.sqrt((kst - q * a) / m) / TWO_PI
    ex = quad(f_ex, 0, fmax, points=[fn], limit=400)[0]
    assert rms == pytest.approx(np.sqrt(ex), rel=1e-4)


def test_structural_damping_in_recovered_elastic_force():
    """A load or reaction recovered from the modal displacement (stiffness rows) carries K (1 + i g) as well, as the
    SPC force of Nastran does (HA146C: the reaction phase was 1.9 deg off at low frequency without it)."""
    m, kst, g, V, rho = 2.0, 800.0, 0.06, 30.0, 1.2
    a, qg = -0.3, 0.8
    tab = _sdof_table(a, qg)
    q = 0.5 * rho * V * V
    w = TWO_PI * np.array([0.5, 2.0, 6.0])
    Hx = q * qg / V / (kst * (1 + 1j * g) - q * a - m * w ** 2)
    expect = (kst * (1 + 1j * g) - m * w ** 2) * Hx                 # stiffness row kst, inertia row m (m eta'' = -m w^2 eta)
    M, K = np.array([[m]]), np.array([[kst]])
    sysm = AeroelasticSystem(M, K, fit_roger(tab, 2), names=["mode 1"])
    sysm.add_aero_output(["R"], tab.k, np.zeros((tab.k.size, 1, 1), complex), np.zeros((tab.k.size, 1), complex),
                         inertia=np.array([[m]]), stiffness=np.array([[kst]]))
    for method in ("direct", "rfa"):
        H = G.turbulence_frf(sysm, V, rho, w, ["R"], g=g, method=method, table=tab)
        assert np.allclose(H[:, 0], expect, rtol=1e-7), method
    eta, loads = G.frequency_response_gust(M, K, None, tab, V, rho, w, g=g, load_rows=(
        np.zeros((tab.k.size, 1, 1), complex), np.zeros((tab.k.size, 1), complex)), inertia=np.array([[m]]),
        stiffness=np.array([[kst]]))
    assert np.allclose(loads[:, 0], expect, rtol=1e-12)


def test_equivalent_viscous_and_gaf_interp():
    M = np.diag([2.0, 1.0])
    K = np.diag([200.0, 900.0])
    C = G.equivalent_viscous(M, K, 0.04)
    assert np.allclose(C, np.diag([0.04 * 10.0 * 2.0, 0.04 * 30.0]))         # g omega_i m_i (zeta = g / 2)
    k = np.array([0.1, 0.2, 0.4])
    Q = (k[:, None, None] ** 2) * np.ones((3, 1, 1)) + 0j
    tab = GAFTable(k, Q, np.ones((3, 1), complex), 0.0, 1.0, ["m"])
    Ql, _ = G.gaf_at(tab, 0.3, "linear")
    Qc, _ = G.gaf_at(tab, 0.3, "cubic")
    assert Ql[0, 0].real == pytest.approx(0.5 * (0.04 + 0.16))
    assert Qc[0, 0] == tab.interp(0.3)[0][0, 0]


def _codes(text):
    pc = parse_text(text)
    _, rep = resolve(pc)
    return {d.code for d in rep.diagnostics if d.severity.name == "ERROR"}


def test_preflight_rules():
    base = "model gust\nmode continuous\nstructure goland\nvelocity 100\n"
    assert "CFG-GUST-030" in _codes(base + "gust_psd table\n")
    assert "CFG-GUST-031" in _codes(base + "gust_psd table\ngust_psd_table 0, 1, 2\n")
    assert not {c for c in _codes(base + "gust_psd table\ngust_psd_table 0, 1, 10, 1\n") if c.startswith("CFG-GUST")}
    assert "CFG-GUST-034" in _codes(base + "turbulence_frequencies 5, 1, 10\n")
    assert "CFG-GUST-033" in _codes(base + "turbulence_method fast\n")
    assert "CFG-GUST-035" in _codes(base + "structural_damping_g -0.1\n")
    assert "CFG-GUST-037" in _codes(base + "reaction_dofs 11, rz\n")           # needs structure nastran


def _direct_load_system():
    """Two modes, six tabulated k and one load row with a strong gust phase that a 2-lag Roger fit cannot follow."""
    from flaap.aero.gaf import GAFTable
    from flaap.aero.rfa import fit_roger
    from flaap.timedomain import AeroelasticSystem
    k = np.linspace(0.0, 1.5, 16)
    Q = np.array([[[0.0, -1.0 + 0.2j * x], [0.1j * x, -0.3 + 0.1j * x]] for x in k])
    Qg = np.array([[-1.0 * np.exp(-6j * x), 0.2 * np.exp(-6j * x)] for x in k])
    tab = GAFTable(k, Q, Qg, 0.0, 1.0, ["m1", "m2"])
    s = AeroelasticSystem(np.eye(2), np.diag([4.0, 25.0]), fit_roger(tab, 2), C=0.2 * np.eye(2))
    rows = np.array([[[0.5 + 0.1j * x, 1.0]] for x in k])
    rows_g = np.array([[2.0 * np.exp(-6j * x)] for x in k])
    s.add_aero_output(["load"], k, rows, rows_g)
    return s, tab, rows, rows_g


def test_direct_turbulence_takes_station_loads_from_the_table():
    from flaap.gust import gust_fit_error, turbulence_frf
    s, tab, rows, rows_g = _direct_load_system()
    V, rho = 10.0, 0.02
    j = [3, 7, 12]
    om = tab.k[j] * V / tab.bref
    H = turbulence_frf(s, V, rho, om, ["load", "eta:m1", "eta:m2"], method="direct", table=tab)
    q = 0.5 * rho * V * V
    for n, i in enumerate(j):
        assert H[n, 0] == pytest.approx(q * (rows[i][0] @ H[n, 1:]) + q * rows_g[i][0] / V, rel=1e-9)
    dense = gust_fit_error(s, tab)
    from flaap.aero.gaf import GAFTable
    from flaap.aero.rfa import fit_roger
    from flaap.timedomain import AeroelasticSystem
    i = slice(None, None, 5)                                 # k 0, 0.5, 1.0, 1.5: 3 rad of gust phase per step
    t2 = GAFTable(tab.k[i], tab.Q[i], tab.Qg[i], 0.0, 1.0, ["m1", "m2"])
    s2 = AeroelasticSystem(np.eye(2), np.diag([4.0, 25.0]), fit_roger(t2, 2), C=0.2 * np.eye(2))
    assert dense < 0.05 < gust_fit_error(s2, t2)             # turbulence_method auto: rfa here, direct there
