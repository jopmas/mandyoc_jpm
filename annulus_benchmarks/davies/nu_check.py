"""Nu of the last output by several wall stencils (checks the diagnostic): python nu_check.py RUN ..."""
import sys, numpy as np, zarr
rmin, rmax = 1.22, 2.22; f = rmin / rmax; c = np.log(f) / (1 - f)
def nu(T, dr):
    st = {1: [1, -1], 2: [1.5, -2, 0.5], 3: [11 / 6, -3, 1.5, -1 / 3]}
    out = {}
    for o, w in st.items():
        top = sum(a * T[-1 - i] for i, a in enumerate(w)).mean() / dr
        bot = -sum(a * T[i] for i, a in enumerate(w)).mean() / dr
        out[o] = (c * top, f * c * bot)
    return out
n = 129
r = np.linspace(rmin, rmax, 33); Tc = (np.log(rmax / r) / np.log(rmax / rmin))[:, None]
print("conduction (exact 1):", {o: tuple(round(float(x), 5) for x in v) for o, v in nu(Tc, r[1] - r[0]).items()})
for run in sys.argv[1:]:
    g = zarr.open(f"{run}/temperature.zarr", mode="r")
    T = np.asarray(g["temperature"][g["step"].shape[0] - 1])[:, :-1] / 1000.0
    print(run, "  ".join(f"order {o}: top {v[0]:.3f} bot {v[1]:.3f}" for o, v in nu(T, 1.0 / (T.shape[0] - 1)).items()))
