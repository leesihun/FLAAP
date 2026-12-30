"""Write input/reference_bscw_tab863.txt from the NASA AePW-2 BSCW Case 1 MAT files (Tab 863, 10 Hz forced pitch, 60 % span).
Run with:  python -I make_reference.py   (the ZIP is untrusted data: only the arrays are read)"""
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile
import hashlib
import numpy as np
from scipy.io import loadmat
here = Path(__file__).resolve().parent
zp = here / "input" / "Case1_ForcedOscMach70.zip"
sha = hashlib.sha256(zp.read_bytes()).hexdigest()
lines = [
    "% Reference: NASA AePW-2 BSCW Case 1 forced oscillation, Tab 863 (experiment), frequency response Cp / pitch angle",
    "% Source: https://nescacademy.nasa.gov/src/Case1_ForcedOscMach70.zip  (files Case1_ForcedOscMach70/FRF_10Hz_M70_60_upper.mat, ..._lower.mat)",
    f"% SHA-256 of the ZIP {sha}",
    "% Values are copied from the arrays FRF_real / FRF_imag / xlocs of the MAT files, per degree of pitch amplitude,",
    "% positive phase = pressure leads the pitch motion (NASA). Mach 0.70, alpha 3 deg mean, 1 deg amplitude, 10 Hz,",
    "% semispan station 60 %, test medium R-134a (gamma 1.113 assumed), chord 0.4064 m, pitch axis 0.30 c.",
    "% Reading uncertainty: none (digital data); measurement uncertainty is not given in the files.",
    "table taps", "  surface   x_c   real   imag   magnitude   phase_deg"]
with ZipFile(zp) as z:
    for side in ("upper", "lower"):
        raw = loadmat(BytesIO(z.read(f"Case1_ForcedOscMach70/FRF_10Hz_M70_60_{side}.mat")), simplify_cells=True)
        assert raw["tab"] == 863 and raw["Mach"] == 0.7 and raw["alpha"] == 3 and raw["freq_osc_ideal"] == 10
        for x, re, im, mg, ph in zip(raw["xlocs"], raw["FRF_real"], raw["FRF_imag"], raw["FRF_mag"], raw["FRF_phdegs"]):
            lines.append(f"  {side}  {x:.6f}  {re:.8f}  {im:.8f}  {mg:.8f}  {ph:.4f}")
lines.append("end")
(here / "input" / "reference_bscw_tab863.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
print(len(lines))
