"""Key atmosphere_file: the air of the run from a table or an ATMOS card (flaap.atmosphere_table)."""
import math

import numpy as np
import pytest

from flaap import atmosphere as A
from flaap.atmosphere_table import AtmosphereTable, read_atmosphere
from flaap.errors import InputError
from flaap.launcher import run_config
from flaap.launcher.parser import parse_config
from flaap.launcher.specs import ROUTES, resolve

GOLAND = """model flutter
mode pk
structure goland
symmetry symmetric
nmodes 4
mach 0.5
nchord 4
nspan 6
kmax 2.0
nk 8
plots false
"""


def _isa_rows(h):
    return [[x, A.standard(x).speed_of_sound, A.standard(x).density, A.standard(x).temperature] for x in h]


def _write(path, rows, head="# altitude sound density temperature\n"):
    path.write_text(head + "\n".join(" ".join(f"{x:.10g}" for x in r) for r in rows) + "\n")
    return path


def _codes(text, tmp_path):
    p = tmp_path / "c.txt"
    p.write_text(text)
    _, rep = resolve(parse_config(p))
    return {d.code: d for d in rep.diagnostics if d.severity.name in ("ERROR", "WARNING")}


def test_a_table_of_the_standard_atmosphere_gives_it_back(tmp_path):
    t = read_atmosphere(_write(tmp_path / "a.txt", _isa_rows(np.arange(0, 11001, 250.0))))
    for h, dT in ((0.0, 0.0), (1234.0, 0.0), (7900.0, 15.0), (11000.0, -20.0)):
        a, b = t.at(h, dT), A.standard(h, dT)
        for k in ("density", "speed_of_sound", "temperature", "pressure", "viscosity"):
            assert getattr(a, k) == pytest.approx(getattr(b, k), rel=5e-5), (k, h, dT)
    h_isa = A.altitude_from_density(0.7)
    assert A.standard(h_isa).density == pytest.approx(0.7, rel=1e-6)
    with A.using(t):
        assert A.altitude_from_density(0.7) == pytest.approx(h_isa, abs=2.0)
        assert A.limits() == (0.0, 11000.0) and A.standard(0.0).density == pytest.approx(1.225, abs=1e-4)
        with A.using(None):                                     # another run inside: the standard atmosphere again
            assert A.isa(20000.0).density == A.standard(20000.0).density
        with pytest.raises(InputError, match="outside the atmosphere table"):
            A.isa(20000.0)
    assert A.active_table() is None


def test_units_of_an_atmos_card(tmp_path):
    p = tmp_path / "deck.inp"
    p.write_text("$ an ATMOS card in slug, ft, Rankine; continuation lines\nBEGIN BULK\n"
                 "ATMOS   10      SLUG    FT      R                               +A1\n"
                 "+A1     0.0     1116.45 2.3769-3518.67  10000.  1077.39 1.7556-3483.03\nENDDATA\n")
    t = read_atmosphere(p)
    a, b = t.at(0.0), A.standard(0.0)
    assert (a.density, a.speed_of_sound, a.temperature) == pytest.approx(
        (b.density, b.speed_of_sound, b.temperature), rel=2e-4)
    c, d = t.at(3048.0), A.standard(3048.0)
    assert (c.density, c.speed_of_sound, c.temperature) == pytest.approx(
        (d.density, d.speed_of_sound, d.temperature), rel=3e-4)
    p.write_text(p.read_text().replace("SLUG", "LBF/"))
    with pytest.raises(InputError, match="mass unit 'LBF/' is not converted"):
        read_atmosphere(p)
    p.write_text("ATMOS,1,KG,M,K\n,0.,340.,1.2,288.,1000.,336.,1.1,281.\nATMOS,2,KG,M,K\n,0.,340.,1.2,288.,1000.,336.,1.1,281.\n")
    with pytest.raises(InputError, match="2 ATMOS cards"):
        read_atmosphere(p)


@pytest.mark.parametrize("rows, text", [
    ([[0, 340, 1.2, 288]], "at least two rows"),
    ([[0, 340, 1.2, 288], [0, 336, 1.1, 281]], "altitudes must rise"),
    ([[0, 340, 1.2, 15], [1000, 336, 1.1, -5]], "temperature at 1000 m is -5"),
    ([[0, 340, 1.1, 288], [1000, 336, 1.2, 281]], "density must fall"),
])
def test_bad_tables_name_the_problem(tmp_path, rows, text):
    with pytest.raises(InputError, match=text) as e:
        AtmosphereTable(rows)
    assert e.value.field_name == "atmosphere_file"
    _write(tmp_path / "a.txt", rows)
    d = _codes(GOLAND + "altitude 0\nvelocities 60, 260, 10\natmosphere_file a.txt\n", tmp_path)["CFG-ATMOS-001"]
    assert d.field == "atmosphere_file"


def test_the_check_uses_the_table(tmp_path):
    _write(tmp_path / "a.txt", _isa_rows([0, 2000, 4000]))
    sweep = "velocities 60, 260, 10\natmosphere_file a.txt\n"
    assert not _codes(GOLAND + "altitude 1000\n" + sweep, tmp_path)
    d = _codes(GOLAND + "altitude 5000\n" + sweep, tmp_path)["CFG-RANGE-012"]
    assert "0 to 4000 m" in d.message
    d = _codes(GOLAND + "sweep altitude\naltitudes 0, 9000, 10\natmosphere_file a.txt\n", tmp_path)["CFG-RANGE-012"]
    assert "atmosphere table" in d.message
    assert "CFG-ATMOS-001" in _codes(GOLAND + "altitude 0\nvelocities 60, 260, 10\natmosphere_file no.txt\n", tmp_path)
    _write(tmp_path / "a.txt", [[0, 340, 1.2, 330], [2000, 332, 1.0, 320]])          # sound of 288 K air
    assert "CFG-ATMOS-002" in _codes(GOLAND + "altitude 0\n" + sweep, tmp_path)


def test_every_route_with_an_altitude_takes_it():
    for name, r in ROUTES.items():
        assert ("atmosphere_file" in r.known_keys) == ("altitude" in r.known_keys), name


def test_runs_take_their_air_from_the_table(tmp_path):
    """Constant-altitude sweep and matched sweep: the table is seen, an equal density gives an equal answer."""
    from flaap.io.results_txt import read_result
    hot = [[h, A.standard(h, 30.0).speed_of_sound, A.standard(h, 30.0).density, A.standard(h, 30.0).temperature]
           for h in np.arange(0.0, 12001.0, 250.0)]
    _write(tmp_path / "hot.txt", hot)
    res = {}
    for tag, extra in (("table", "atmosphere_file hot.txt\n"), ("offset", "isa_delta_temp 30\n")):
        c = tmp_path / f"{tag}.txt"
        c.write_text(GOLAND + "sweep altitude\naltitudes 0, 11000, 23\n" + extra)
        run_config(c, output_dir=tmp_path / tag, verbose=False)
        r = read_result(tmp_path / tag / "results.txt")
        assert r["status"] == "ok"
        res[tag] = r["summary"]
    assert res["table"]["atmosphere"] == "hot.txt" and "atmosphere" not in res["offset"]
    a, b = (res[t]["flutter_pk_boundary"] for t in ("table", "offset"))
    assert a["V_tas"] == pytest.approx(b["V_tas"], rel=2e-5) and a["altitude"] == pytest.approx(b["altitude"], abs=1.0)
    assert A.active_table() is None


def test_an_altitude_missing_in_the_table_ends_the_run_with_its_field(tmp_path):
    """No altitude and no density: sea level, which this table does not hold."""
    from flaap.io.results_txt import read_result
    _write(tmp_path / "a.txt", _isa_rows([1000, 2000, 4000]))
    c = tmp_path / "c.txt"
    c.write_text(GOLAND + "velocities 60, 260, 10\natmosphere_file a.txt\n")
    run_config(c, output_dir=tmp_path / "o", verbose=False)
    r = read_result(tmp_path / "o" / "results.txt")
    assert r["status"] == "error" and r["error_field"] == "altitude" and "1000 to 4000 m" in r["error"]


def test_the_equivalent_airspeed_and_the_gust_keep_the_standard_sea_level():
    from flaap.gust import cs25_uref, design_gust_velocity
    t = AtmosphereTable([[0, 330, 1.4, 271], [2000, 325, 1.1, 263]])
    with A.using(t):
        u = design_gust_velocity(50.0, 1000.0)
        rho = A.isa(1000.0).density
    assert rho == pytest.approx(math.sqrt(1.4 * 1.1))
    assert u == pytest.approx(cs25_uref(1000.0) * (50 / 107.0) ** (1 / 6) * math.sqrt(A.standard(0).density / rho), rel=2e-3)
