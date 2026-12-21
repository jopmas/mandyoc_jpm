"""<T>, Nu (top, bottom) and vrms of a run (zarr outputs), nondimensional as in Davies et al.
python diagnostics.py RUN_DIR"""
import sys
import numpy as np
import zarr

d, R_out, dT, kappa = 1.0e6, 2.22e6, 1000.0, 1.0e-6
rmax, rmin = R_out / d, R_out / d - 1.0
f = rmin / rmax
gT, gv = zarr.open(f"{sys.argv[1]}/temperature.zarr", mode="r"), zarr.open(f"{sys.argv[1]}/velocity.zarr", mode="r")
z = np.asarray(gT["z"][:]); r = (R_out + z) / d
dr = r[1] - r[0]
w = r.copy(); w[0] *= 0.5; w[-1] *= 0.5                       # trapezoid in r, area element r dr dtheta
for k in range(gT["step"].shape[0]):
    T = np.asarray(gT["temperature"][k]) / dT
    u, v = np.asarray(gv["vx"][k]), np.asarray(gv["vz"][k])
    if T.shape[0] != len(z):
        T, u, v = T.T, u.T, v.T
    T, u, v = T[:, :-1], u[:, :-1], v[:, :-1]                   # the last column is the first one
    top = ((3 * T[-1] - 4 * T[-2] + T[-3]) / (2 * dr)).mean()   # second order one sided
    bot = ((-3 * T[0] + 4 * T[1] - T[2]) / (2 * dr)).mean()
    nut, nub = np.log(f) * top / (1 - f), f * np.log(f) * bot / (1 - f)
    Tm = (w @ T.mean(axis=1)) / w.sum()
    vr = np.sqrt((w @ (u**2 + v**2).mean(axis=1)) / w.sum()) / (kappa / d)
    print(f"step {int(gT['step'][k]):7d}  t* {float(gT['time'][k]) * 1e6 * 3.15576e7 / (d**2 / kappa):.4f}  "
          f"<T> {Tm:.4f}  Nu_top {nut:.4f}  Nu_bot {nub:.4f}  vrms {vr:.3f}")
