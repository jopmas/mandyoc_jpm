"""Nu from the total (advective + conductive) heat flux through circles inside the mantle: python nu_flux.py RUN ..."""
import sys, numpy as np, zarr
rmin, rmax = 1.22, 2.22
for run in sys.argv[1:]:
    gT, gv = zarr.open(f"{run}/temperature.zarr", mode="r"), zarr.open(f"{run}/velocity.zarr", mode="r")
    k = gT["step"].shape[0] - 1
    T = np.asarray(gT["temperature"][k])[:, :-1] / 1000.0
    w = np.asarray(gv["vz"][k])[:, :-1] / 1.0e-12
    nz = T.shape[0]; r = np.linspace(rmin, rmax, nz); dr = r[1] - r[0]
    rm = 0.5 * (r[1:] + r[:-1])
    q = rm * (-(T[1:] - T[:-1]).mean(1) / dr + (0.5 * (w[1:] + w[:-1]) * 0.5 * (T[1:] + T[:-1])).mean(1)) * np.log(rmax / rmin)
    s = [q[int(a * (nz - 1))] for a in (0.25, 0.5, 0.75)]
    print(run, "flux Nu at 1/4, 1/2, 3/4 of the depth:", "  ".join(f"{x:.3f}" for x in s), f"| mean over depth {q.mean():.3f}")
