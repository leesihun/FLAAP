"""CBAR vs CBEAM lumped mass (axial rotational inertia) against MSC / Simcenter Nastran f06 output.

Reference runs (benchmark candidate D6, files in validation/research/benchmark_search_2026-12-14/D6/, see
SOURCE.md there for URLs and SHA-256):

* CoFE ``testing/system_verification/003_svanberg_bar`` (CBAR) and ``002_svanberg_beam`` (CBEAM),
  NASTRAN_CoFE commit be24b924 (MIT licence, Copyright (c) 2013-2022 Anthony Ricciardi), MSC Nastran 2019.0.
  The two decks are the same 5-element cantilever (A 15000, I1 2500, I2 250, J 25000, E 1.44e9, nu 0.33,
  rho 5.37078819, unit-free numbers) and differ only in CBAR/PBAR vs CBEAM/PBEAM.  Lumped mass (no COUPMASS).
  - GPWG (``modes.f06`` PAGE 8): mass 4.028091E+05; MO(4,4) = Ixx about the axis 0.0 (CBAR) and
    7.384834E+04 (CBEAM) = rho (I1 + I2) L, i.e. CBEAM carries rho (I1 + I2) L / 2 per end, CBAR nothing.
  - REAL EIGENVALUES (``modes.f06`` PAGE 12): CBEAM mode 8 = 1.507328E+03 Hz is the torsion mode; the CBAR
    model has none in its first 10 modes.
* pyNastran ``models/beam_modes`` (9 CBAR + 1 CBEAM, PBARL / PBEAML ROD, tip CONM2), Simcenter Nastran 2019.2,
  ``beam_modes.f06``: GPWG PAGE 8, eigenvalues PAGE 12 (mode 5 = 3.554923E+03 Hz torsion: only the one CBEAM and
  the CONM2 carry axial rotational inertia).  Read from the repo folder (skipped when absent; the deck's
  redistribution terms are not stated, so it is not embedded here).  Its bending modes depend on the transverse
  shear: Simcenter replaces PBARL / PBEAML ROD by PBAR / PBEAM with K1 = K2 = 0.9 (f06 PAGE 5, UIM 4379), and
  FLAAP inserts the same factor (``nastran_fe._section_shear``), so all 10 modes agree to the f06's 7 digits.

Tolerance: the f06 prints 7 significant digits, so the relative tolerance is 1e-5.
"""
from pathlib import Path

import numpy as np
import pytest

from flaap.io import nastran_fe as NF

RTOL = 1e-5

# ---- decks of CoFE (MIT), verbatim apart from trailing blanks
_MODES_DAT = """\
SOL 103
CEND
DISPLACEMENT = ALL
SPC = 1
METHOD = 1
BEGIN BULK
MDLPRM,HDF5,0
EIGRL   1                       10                              MASS
PARAM    AUTOSPC NO
PARAM    GRDPNT  0
PARAM    POST    -1
INCLUDE 'svanberg.bdf'
ENDDATA
"""

_SVANBERG = """\
$ Aluminum
MAT1,501,1440.E6,,.33,5.37078819
SPC1,1,123456,1,,,,,,
{elems}
GRID,1,0,0.0,0.0,0.0,0,,,
GRID,2,0,1.0,0.0,0.0,0,,,
GRID,3,0,2.0,0.0,0.0,0,,,
GRID,4,0,3.0,0.0,0.0,0,,,
GRID,5,0,4.0,0.0,0.0,0,,,
GRID,6,0,5.0,0.0,0.0,0,,,
$
FORCE,1,6,,1.0E8,0.25,0.5,-1.0
{props}
"""


def _cofe_deck(tmp_path, kind):
    card = "CBAR" if kind == "bar" else "CBEAM"
    elems = "\n".join(f"{card},{e},{100 + e},{e},{e + 1},0.,1.,0.,," for e in range(1, 6))
    if kind == "bar":      # PBAR PID MID A I1 I2 J NSM / C1..F2 / K1 K2
        head = "PBAR,{pid},501,15000.,2500.,250.,25000.,0.0"
    else:                  # PBEAM PID MID A I1 I2 I12 J NSM / C1..F2 / K1 K2
        head = "PBEAM,{pid},501,15000.,2500.,250.,0.0,25000.,0.0"
    props = "\n".join(head.format(pid=100 + e) + "\n,.1,.1,-0.1,.1,-0.1,-0.1,.1,-0.1\n,0.0,0.0"
                      for e in range(1, 6))
    d = tmp_path / kind
    d.mkdir()
    (d / "svanberg.bdf").write_text(_SVANBERG.format(elems=elems, props=props), encoding="utf-8")
    (d / "modes.dat").write_text(_MODES_DAT, encoding="utf-8")
    return str(d / "modes.dat")


# modes.f06 PAGE 12 (CYCLES column), MSC Nastran 2019.0
F06_HZ = {
    "bar": [4.646440E+01, 1.469333E+02, 2.790229E+02, 7.529903E+02, 8.153514E+02, 8.823479E+02, 1.405450E+03,
            2.059242E+03, 2.366242E+03, 2.381164E+03],
    "beam": [4.646440E+01, 1.469333E+02, 2.790229E+02, 7.529903E+02, 8.153514E+02, 8.823479E+02, 1.405450E+03,
             1.507328E+03, 2.059242E+03, 2.366242E+03],
}
# modes.f06 PAGE 8, GPWG MO matrix about the basic origin (PARAM GRDPNT 0)
F06_MASS = 4.028091E+05
F06_IXX = {"bar": 0.0, "beam": 7.384834E+04}
F06_IYY = 3.423877E+06


def _solve(path, n=10):
    fe = NF.build_nastran_fe(path)
    return fe, fe.modes(n)


@pytest.mark.parametrize("kind", ["bar", "beam"])
def test_cofe_svanberg_gpwg_mass_and_axial_inertia(tmp_path, kind):
    fe, _ = _solve(_cofe_deck(tmp_path, kind))
    assert fe.info["lumped"]
    g = fe.gpwg(0)
    J = g["inertia_ref"]
    assert g["mass"] == pytest.approx(F06_MASS, rel=RTOL)
    assert J[1, 1] == pytest.approx(F06_IYY, rel=RTOL)
    if F06_IXX[kind] == 0.0:
        assert abs(J[0, 0]) <= 1e-12 * F06_IYY          # CBAR lumped: no axial rotational inertia
    else:
        assert J[0, 0] == pytest.approx(F06_IXX[kind], rel=RTOL)


@pytest.mark.parametrize("kind", ["bar", "beam"])
def test_cofe_svanberg_frequencies(tmp_path, kind):
    _, mm = _solve(_cofe_deck(tmp_path, kind))
    np.testing.assert_allclose(mm.freq_hz, F06_HZ[kind], rtol=RTOL)
    # torsion: R1 dominates exactly one mode of the CBEAM model (mode 8) and none of the CBAR model
    sh = mm.shapes                                        # (Nn, 6, nm)
    r1 = np.abs(sh[:, 3, :]).max(0)
    rest = np.abs(np.delete(sh, 3, axis=1)).max((0, 1))
    torsion = np.where(r1 > 1e3 * rest)[0]
    assert list(torsion) == ([] if kind == "bar" else [7])


# ---- pyNastran beam_modes (Simcenter Nastran 2019.2), read from the benchmark folder
_PYN = (Path(__file__).resolve().parents[1] / "validation" / "research" / "benchmark_search_2026-12-14" / "D6"
        / "pyNastran_beam_modes" / "beam_modes.dat")
_needs_pyn = pytest.mark.skipif(not _PYN.is_file(), reason=f"{_PYN} not present")
# beam_modes.f06 PAGE 12 (CYCLES column)
PYN_HZ = [4.566603E+02, 4.566603E+02, 2.674588E+03, 2.674588E+03, 3.554923E+03, 4.507487E+03, 6.626104E+03,
          6.626104E+03, 1.111159E+04, 1.111159E+04]


@_needs_pyn
def test_pynastran_beam_modes_mass_inertia_and_torsion_mode():
    fe, mm = _solve(str(_PYN))
    g = fe.gpwg(0)
    assert g["mass"] == pytest.approx(2.610514E-02, rel=RTOL)                 # beam_modes.f06 PAGE 8
    assert g["inertia_ref"][0, 0] == pytest.approx(3.765757E-03, rel=RTOL)    # MO(4,4), PAGE 8
    assert g["inertia_ref"][1, 1] == pytest.approx(1.049347E+00, rel=RTOL)    # MO(5,5), PAGE 8
    f = mm.freq_hz
    assert f[4] == pytest.approx(3.554923E+03, rel=RTOL)                      # torsion, PAGE 12
    assert f[5] == pytest.approx(4.507487E+03, rel=RTOL)                      # axial, PAGE 12


@_needs_pyn
def test_pynastran_beam_modes_bending_frequencies():
    _, mm = _solve(str(_PYN))
    np.testing.assert_allclose(mm.freq_hz, PYN_HZ, rtol=RTOL)
