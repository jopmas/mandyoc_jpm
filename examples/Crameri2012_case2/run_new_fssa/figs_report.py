"""Figures for the Crameri 2012 case 2 report: viscosity snapshots with the free surface, and surface profiles.
Usage: python figs_report.py RUN_DIR OUT_DIR
"""
import glob, os, re, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

run, out = sys.argv[1], sys.argv[2]
Nx, Nz, Lx, Lz = 281, 169, 2.8e6, 8.5e5
plt.rcParams.update({"font.family": "serif", "font.size": 10})


def read_vec(path):
    v = [float(l) for l in open(path) if not l.startswith(("Vec", "  type", "Process"))]
    return np.array(v).reshape(Nz, Nx)


def time_myr(s):
    return float(re.search(r"\]\s*\d+:\s*([-+0-9.eE]+)", open(f"{run}/time_{s}.txt").read()).group(1)) / 1e6


steps = sorted(int(re.search(r"_(\d+)\.txt", f).group(1)) for f in glob.glob(f"{run}/time_*.txt"))
tm = {s: time_myr(s) for s in steps}
def at(t):
    return min(steps, key=lambda s: abs(tm[s] - t))

# 1. viscosity snapshots
x = np.linspace(0, Lx, Nx) / 1e3; z = np.linspace(-Lz, 0, Nz) / 1e3
sel = [at(0), at(5), at(10), at(21)]
fig, axs = plt.subplots(len(sel), 1, figsize=(7.2, 7.6), sharex=True)
for ax, s in zip(axs, sel):
    v = read_vec(f"{run}/viscosity_{s}.txt"); eta = np.log10(np.where(v > 0, v, np.nan))
    im = ax.pcolormesh(x, z, eta, cmap="cividis", vmin=19, vmax=23, shading="auto", rasterized=True)
    sf = np.loadtxt(f"{run}/surface_{s}.txt")
    ax.plot(sf[:, 0] / 1e3, sf[:, 1] / 1e3, color="#c8102e", lw=0.8)
    ax.set_aspect("equal"); ax.set_ylim(-Lz / 1e3, 0)
    ax.text(0.01, 0.06, f"{tm[s]:.1f} Ma", transform=ax.transAxes, color="white", fontsize=9)
    ax.set_ylabel("z (km)")
axs[-1].set_xlabel("x (km)")
cb = fig.colorbar(im, ax=axs, shrink=0.6, pad=0.02); cb.set_label(r"$\log_{10}$ viscosidade (Pa s)")
fig.savefig(f"{out}/viscosidade.pdf", bbox_inches="tight", dpi=200)

# 2. surface profiles
z0 = np.median(np.loadtxt(f"{run}/surface_0.txt")[:, 1])
fig, ax = plt.subplots(figsize=(7.2, 3.4))
cmap = plt.get_cmap("viridis")
ts = [1, 3, 6, 10, 15, 21]
for i, t in enumerate(ts):
    s = at(t); sf = np.loadtxt(f"{run}/surface_{s}.txt")
    ax.plot(sf[:, 0] / 1e3, sf[:, 1] - z0, color=cmap(i / (len(ts) - 1)), lw=1.3, label=f"{tm[s]:.0f} Ma")
ax.axhline(0, color="0.6", lw=0.6)
ax.set_xlabel("x (km)"); ax.set_ylabel("topografia (m)"); ax.set_xlim(0, Lx / 1e3)
ax.grid(color="0.92"); ax.legend(frameon=False, ncol=3, fontsize=9, loc="upper left")
fig.tight_layout(); fig.savefig(f"{out}/perfis.pdf")
print("steps", [(s, round(tm[s], 2)) for s in sel])
