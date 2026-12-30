"""Flight Mach number of a flutter point: where the speed of sound comes from (flaap.launcher.runner.flight_mach_check)."""
import pytest

from flaap.launcher.runner import flight_mach_check


def test_given_speed_of_sound_wins_and_has_no_standard_atmosphere_note():
    r = flight_mach_check({"speed_of_sound": 150.0}, 60.0, 1.1, 0.4)
    assert r["flight_mach"] == pytest.approx(0.4) and r["speed_of_sound_source"] == "specified sound speed"
    assert "flight_mach_note" not in r


def test_altitude_given_has_no_note():
    r = flight_mach_check({"altitude": 0.0}, 100.0, 1.2, 0.3)
    assert r["speed_of_sound"] == pytest.approx(340.3, abs=0.1) and "flight_mach_note" not in r


def test_density_only_is_labelled_as_standard_atmosphere_display_value():
    """TN1594-like case (density, mach, no altitude, no speed_of_sound): the Mach number is a display value."""
    r = flight_mach_check({"mach": 0.279}, 100.0, 1.1003, 0.279)
    assert r["speed_of_sound_source"].startswith("standard atmosphere at the altitude")
    assert "standard atmosphere" in r["flight_mach_note"] and "speed_of_sound" in r["flight_mach_note"]


def test_next_to_mach_one_the_gap_has_no_size():
    """sqrt|1 - M^2| is zero at Mach 1: no percentage of it is given, and Mach 1 matches Mach 1 from either side."""
    from flaap.atmosphere import mach_gap
    assert mach_gap(1.0584, 1.0) == (False, None) and mach_gap(0.997, 1.0) == (True, None)
    assert mach_gap(0.5, 0.5) == (True, 0.0) and not mach_gap(1.2, 0.8)[0]
    r = flight_mach_check({"speed_of_sound": 300.0}, 317.5, 0.05, 1.0)
    assert not r["mach_matched"] and "mach_difference" not in r
