"""Assemble dc3_aero_loads.bdf: the aero deck of 42_trim_complex_dc3_sol144 (public LoadsKernel CAERO1 / AELIST / AESURF files,
one SPLINE1 per panel, W2GJ jig twist/camber) + the 32 public monitoring stations (MONPNT1 + AECOMP + SET1 + the two local CORD2R of
fem/export_monitoring-stations.csv, unchanged) + two AELINK cards that copy the wiring of the public efcs_dc3.py
(ELE-RIG = ELE-LFT, AIL-RIG = -AIL-LFT).  usage: python build_aero_loads.py OUT.bdf   (run from the repository root)"""
import sys, pathlib
V = pathlib.Path("validation")
base = (V / "42_trim_complex_dc3_sol144/input/dc3_aero_trim.bdf").read_text().splitlines()
src = V / "input_reselection_2026-12-11/sources/dc3_loadskernel/doc/tutorials/DC3_model/fem/export_monitoring-stations.csv"
mon = [l.rstrip() for l in src.read_text().splitlines() if l.strip() and not l.startswith("$")]
link = ["$ LoadsKernel efcs_dc3.py wiring: elevators move together, ailerons in opposition (rudder single)",
        "AELINK  ALWAYS  ELE-RIG ELE-LFT -1.0", "AELINK  ALWAYS  AIL-RIG AIL-LFT 1.0"]
txt = base + ["$ 32 monitoring stations of the public LoadsKernel DC-3 model (fem/export_monitoring-stations.csv, unchanged)"] + mon + link
pathlib.Path(sys.argv[1]).write_text("\n".join(txt) + "\n")
