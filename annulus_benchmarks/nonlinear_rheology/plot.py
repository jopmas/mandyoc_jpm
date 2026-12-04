"""Viscosity, temperature and velocity of the annulus segment (Julia outputs, zarr) in physical coordinates.

python plot.py JULIA_DIR STEP OUT.png
"""
import sys

import matplotlib
import numpy as np
import zarr

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

run, step, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
R, span = 6371.0e3, np.deg2rad(30.0)


def field(name, comp=None):
    g = zarr.open(f"{run}/{name}.zarr", mode="r")
    k = list(g["step"][:]).index(step)
    return np.asarray(g[comp or name][k]), np.asarray(g["x"][:]), np.asarray(g["z"][:])


eta, x, z = field("viscosity")
T, _, _ = field("temperature")
u, _, _ = field("velocity", "vx")
w, _, _ = field("velocity", "vz")
X, Z = np.meshgrid(x, z)
th = (X - x[-1] / 2) / R
r = R + Z
PX, PZ = r * np.sin(th) / 1e3, (r * np.cos(th) - R) / 1e3
yr = 365 * 24 * 3600.0
air = Z > -40.0e3                      # sticky air: left out of the velocity panel
u, w = np.where(air, np.nan, u), np.where(air, np.nan, w)
eta = np.where(eta > 0, eta, np.nan)
fig, ax = plt.subplots(3, 1, figsize=(11, 8.5))
for a, f, cm, lab in ((ax[0], np.log10(eta), "viridis", "log10 viscosity [Pa s]"), (ax[1], T, "inferno", "T [°C]"),
                      (ax[2], np.hypot(u, w) * yr * 100, "plasma", "|v| [cm/ano]")):
    m = a.pcolormesh(PX, PZ, f, cmap=cm, shading="gouraud", rasterized=True)
    a.set_aspect("equal")
    plt.colorbar(m, ax=a, label=lab, shrink=0.8)
    a.set_ylabel("km")
s = (slice(2, None, 6), slice(0, None, 12))
ax[2].quiver(PX[s], PZ[s], (u * np.cos(th) + w * np.sin(th))[s], (-u * np.sin(th) + w * np.cos(th))[s], color="w")
ax[0].set_title(f"setor de 30°, passo {step}")
ax[2].set_xlabel("km")
fig.tight_layout()
fig.savefig(out, dpi=130)
