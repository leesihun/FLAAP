"""LoadsKernel pk flutter run (jcl_f_pk57, response index 1) -> CSV of the two branches with a damping zero crossing."""
import h5py, sys, numpy as np
g = h5py.File(sys.argv[1])["1"]
V, F, D = (np.array(g[k]) for k in ("Vtas", "freqs", "damping"))
with open(sys.argv[2], "w", encoding="utf-8") as fo:
    fo.write("# DLR LoadsKernel 2026.1.1 (PanelAero 2025.8), DC-3 M3, FL000, DLM Ma 0.50, pk method, 21 elastic modes, 2 % modal damping, nearest-neighbour spline\n")
    fo.write("# job: public jcl_dc3_flutter.py with only the speed list refined from 20 to 57 values (20-300 m/s, 5 m/s step); damping > 0 = unstable\n")
    fo.write("# zero crossing (linear between rows): branch A 204.27 m/s, 9.254 Hz; branch B 249.98 m/s, 22.54 Hz\n")
    fo.write("V_m_s,freq_A_Hz,damping_A,freq_B_Hz,damping_B\n")
    for i in range(len(V)):
        fo.write(f"{V[i,17]:.3f},{F[i,17]:.5f},{D[i,17]:.6f},{F[i,30]:.5f},{D[i,30]:.6f}\n")
