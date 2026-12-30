"""Standard atmosphere and atmosphere_file against the published table of the U.S. Standard Atmosphere 1976.

Source of the numbers: Public Domain Aeronautical Software, "A Sample Atmosphere Table (SI units)",
https://www.pdas.com/atmosTable1SI.html (-2 to 86 km, every 2 km) and https://www.pdas.com/atmosTable2SI.html
(-0.5 to 20 km, every 0.5 km), read on 2026-12-25.  Altitudes are geometric.
"""
import pytest

from flaap import atmosphere as A
from flaap.atmosphere_table import AtmosphereTable

# altitude [km], temperature [K], pressure [Pa], density [kg/m^3], speed of sound [m/s], viscosity [1e-6 kg/(m s)]
EVERY_2KM = [
    (0, 288.1, 101300, 1.225, 340.3, 17.89),
    (2, 275.2, 79500, 1.007, 332.5, 17.26),
    (4, 262.2, 61660, 0.8193, 324.6, 16.61),
    (6, 249.2, 47220, 0.6601, 316.5, 15.95),
    (8, 236.2, 35650, 0.5258, 308.1, 15.27),
    (10, 223.3, 26500, 0.4135, 299.5, 14.58),
    (12, 216.6, 19400, 0.3119, 295.1, 14.22),
    (14, 216.6, 14170, 0.2279, 295.1, 14.22),
    (16, 216.6, 10350, 0.1665, 295.1, 14.22),
    (18, 216.6, 7565, 0.1216, 295.1, 14.22),
    (20, 216.6, 5529, 0.08891, 295.1, 14.22),
]
HIGH = [
    (30, 226.5, 1197, 0.01841, 301.7, 14.75),
    (40, 250.4, 287.1, 0.003995, 317.2, 16.01),
    (50, 270.6, 79.77, 0.001027, 329.8, 17.04),
    (60, 247, 21.96, 0.0003096, 315.1, 15.84),
    (70, 219.6, 5.22, 8.281e-05, 297.1, 14.38),
    (80, 198.6, 1.052, 1.845e-05, 282.5, 13.21),
]
# altitude [km], temperature, pressure, speed of sound: altitudes between the rows above
BETWEEN = [
    (1, 281.7, 89876, 336.4),
    (3, 268.7, 70121, 328.6),
    (5, 255.7, 54048, 320.5),
    (7, 242.7, 41105, 312.3),
    (9, 229.7, 30800, 303.8),
    (11, 216.8, 22699, 295.2),
    (13, 216.6, 16579, 295.1),
    (15, 216.6, 12111, 295.1),
    (17, 216.6, 8849, 295.1),
    (19, 216.6, 6467, 295.1),
]


@pytest.mark.parametrize("row", EVERY_2KM + HIGH, ids=lambda r: f"{r[0]}km")
def test_standard_atmosphere(row):
    km, t, p, rho, a, mu = row
    s = A.standard(1000.0 * km)
    assert s.temperature == pytest.approx(t, rel=5e-4)
    assert s.pressure == pytest.approx(p, rel=1e-3)
    assert s.density == pytest.approx(rho, rel=1e-3)
    assert s.speed_of_sound == pytest.approx(a, rel=5e-4)
    assert s.viscosity * 1e6 == pytest.approx(mu, rel=1e-3)


def test_a_table_every_2_km_between_its_rows():
    table = AtmosphereTable([[1000.0 * km, a, rho, t] for km, t, p, rho, a, mu in EVERY_2KM])
    for km, t, p, a in BETWEEN:
        x = table.at(1000.0 * km)
        assert x.pressure == pytest.approx(p, rel=2e-3)
        if km == 11:            # no row at the tropopause: the kink of the temperature is cut off
            assert 1.010 < x.temperature / t < 1.020
            continue
        assert x.temperature == pytest.approx(t, rel=5e-4)
        assert x.speed_of_sound == pytest.approx(a, rel=5e-4)


def test_a_row_at_the_tropopause_removes_the_error():
    s = A.standard(11019.1)     # 11 km geopotential
    rows = [[1000.0 * km, a, rho, t] for km, t, p, rho, a, mu in EVERY_2KM]
    rows.append([11019.1, s.speed_of_sound, s.density, s.temperature])
    x = AtmosphereTable(sorted(rows)).at(11000.0)
    assert x.temperature == pytest.approx(216.8, rel=5e-4)
    assert x.pressure == pytest.approx(22699, rel=2e-3)
