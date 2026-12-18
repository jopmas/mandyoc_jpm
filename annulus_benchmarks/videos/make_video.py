"""Video of a run of mandyocjll in the annulus (zarr outputs), in physical coordinates.

python make_video.py RUN_DIR OUT.mp4 --kind ring|box [--fields temperature viscosity Phi speed] [--center 0.5]
                     [--halfwidth KM] [--fps 8] [--title TEXT] [--frames DIR]

  --kind ring   the whole annulus in one panel (temperature, with velocity arrows)
  --kind box    stacked panels of the fields in --fields, in a window of +-halfwidth km (arc at the outer radius)
                around the position --center (fraction of Lx; the full ring is rolled so that the window can
                cross the seam, x = 0)

The tracked surface (surface.zarr), when the run has one, is drawn in red. The color limits are the same in all the
frames (the range of each field over the whole run); the time is in the corner. The frames are PNGs of an even size,
joined by ffmpeg (libx264, yuv420p): run it with the tapioca environment (the base ffmpeg has no libx264).

Fields: temperature (C, with the 1300 C isotherm), viscosity (log10 Pa s, an element field plotted on the nodes),
Phi (melt fraction), speed (|v| in cm/year, with arrows).
"""
import argparse
import shutil
import subprocess
import tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import zarr

YEAR = 365.25 * 24 * 3600
LABEL = {"temperature": "temperatura (°C)", "viscosity": "log$_{10}$ viscosidade (Pa s)", "Phi": "fração de fusão $\\Phi$",
         "speed": "|v| (cm/ano)"}
CMAP = {"temperature": "inferno", "viscosity": "viridis", "Phi": "magma", "speed": "cividis"}

ap = argparse.ArgumentParser()
ap.add_argument("run"); ap.add_argument("out")
ap.add_argument("--kind", choices=["ring", "box"], default="box")
ap.add_argument("--fields", nargs="+", default=["temperature", "viscosity"])
ap.add_argument("--center", type=float, default=0.5)
ap.add_argument("--halfwidth", type=float, default=700.0)
ap.add_argument("--fps", type=float, default=8)
ap.add_argument("--title", default="")
ap.add_argument("--frames", default="")
a = ap.parse_args()


class Run:
    def __init__(self, d):
        self.d = Path(d)
        g = zarr.open(self.d / "temperature.zarr", mode="r")
        self.attrs = dict(zarr.open(self.d / "temperature.zarr", mode="r").attrs)
        self.steps = [int(s) for s in g["step"][:]]
        self.time = np.asarray(g["time"][:], dtype=float)
        self.x, self.z = np.asarray(g["x"][:], dtype=float), np.asarray(g["z"][:], dtype=float)
        self.R = float(self.attrs.get("outer_radius", 0.0)) or float(self.attrs["outer_radius"])
        self.lx = self.x[-1]
        self.ring = float(self.attrs.get("angular_span_degrees", 0)) >= 359.9
        self.zarrs = {}

    def have(self, name):
        return (self.d / f"{name}.zarr").exists()

    def arr(self, name, comp=None, k=0):
        key = (name, comp)
        if key not in self.zarrs:
            self.zarrs[key] = zarr.open(self.d / f"{name}.zarr", mode="r")[comp or name]
        return np.asarray(self.zarrs[key][k], dtype=float)


run = Run(a.run)
R = run.R
nodes = [i for i in range(len(run.steps))]
surface = run.have("surface")
if surface:
    gs = zarr.open(run.d / "surface.zarr", mode="r")
    sx = np.asarray(gs["x"][:], dtype=float)
    ssteps = [int(s) for s in gs["step"][:]]


def field(name, k):
    if name == "temperature":
        return run.arr("temperature", None, k)
    if name == "viscosity":
        v = run.arr("viscosity", None, k)
        return np.log10(np.where(v > 0, v, np.nan))
    if name == "Phi":
        return run.arr("Phi", None, k)
    vx, vz = run.arr("velocity", "vx", k), run.arr("velocity", "vz", k)
    return np.hypot(vx, vz) * YEAR * 100


def limits():
    lim = {}
    for f in a.fields:
        lo, hi = np.inf, -np.inf
        for k in nodes[:: max(1, len(nodes) // 25)] + [nodes[-1]]:
            v = field(f, k)
            lo, hi = min(lo, np.nanmin(v)), max(hi, np.nanpercentile(v, 99.5) if f == "speed" else np.nanmax(v))
        if f == "Phi":
            lo = 0.0
        if f == "speed":
            lo = 0.0
        lim[f] = (lo, hi if hi > lo else lo + 1)
    return lim


def window(arrs, x, xc):
    """Roll the periodic x of the full ring so that xc is in the middle; returns the new x (relative to xc)."""
    if not run.ring:
        return arrs, x - xc
    n = len(x) - 1                                   # the last column is the copy of the first
    shift = n // 2 - int(round(xc / (run.lx / n)))
    out = []
    for A in arrs:
        B = np.roll(A[..., :n], shift, axis=-1)
        out.append(np.concatenate([B, B[..., :1]], axis=-1))
    xn = (np.arange(n + 1) - n // 2) * (run.lx / n)
    return out, xn


def geometry(xrel, z, theta0):
    th = xrel / R + theta0
    r = R + (z - z.max())
    TH, RR = np.meshgrid(th, r)
    return RR * np.sin(TH), RR * np.cos(TH) - R, th


def surface_line(k, xc, theta0, ax, hw):
    if not surface or run.steps[k] not in ssteps:
        return
    h = np.asarray(gs["surface"][ssteps.index(run.steps[k])], dtype=float)
    (h,), xr = window([h], sx, xc)
    keep = np.abs(xr) <= hw * 1e3
    h, xr = h[keep], xr[keep]
    th = xr / R + theta0
    ax.plot((R + h) * np.sin(th) / 1e3, ((R + h) * np.cos(th) - R) / 1e3, color="red", lw=1.0)


def title_time(k):
    t = max(run.time[k], 0.0)                         # the zarr time is in Myr
    return f"passo {run.steps[k]}, t = " + (f"{t:.1f} Myr" if t >= 1 else f"{t * 1e3:.0f} kyr")


tmp = Path(a.frames) if a.frames else Path(tempfile.mkdtemp(prefix="frames_"))
tmp.mkdir(parents=True, exist_ok=True)
lim = limits()
xc = a.center * run.lx
for f in tmp.glob("f_*.png"):
    f.unlink()
if a.kind == "ring":
    fig, ax = plt.subplots(figsize=(8, 8))
    X, Y, _ = geometry(run.x - run.lx / 2, run.z, 0.0)
    Y = Y + R                                                # centre of the ring at the origin
    for k in nodes:
        ax.clear()
        T = field("temperature", k)
        p = ax.pcolormesh(X / 1e3, Y / 1e3, T, cmap=CMAP["temperature"], vmin=lim["temperature"][0],
                          vmax=lim["temperature"][1], shading="gouraud", rasterized=True)
        if k == 0 and not hasattr(fig, "_cb"):
            fig._cb = fig.colorbar(p, ax=ax, fraction=0.04, pad=0.02, label=LABEL["temperature"])
        vx, vz = run.arr("velocity", "vx", k), run.arr("velocity", "vz", k)
        th = (run.x - run.lx / 2) / R
        sx_, sz_ = slice(None, None, 12), slice(None, None, 4)
        TH = th[None, :][:, sx_]
        c, s_ = np.cos(TH), np.sin(TH)
        vxs, vzs = vx[sz_, sx_], vz[sz_, sx_]
        ax.quiver(X[sz_, sx_] / 1e3, Y[sz_, sx_] / 1e3, vxs * c + vzs * s_, -vxs * s_ + vzs * c, color="white", width=0.002,
                  scale=np.nanmax(np.hypot(vx, vz)) * 25, alpha=0.8)
        ax.set_aspect("equal"); ax.set_xlabel("km"); ax.set_ylabel("km")
        ax.set_title((a.title + "\n" if a.title else "") + title_time(k) + f", |v|máx = {np.nanmax(np.hypot(vx, vz)) * YEAR * 100:.2f} cm/ano")
        fig.savefig(tmp / f"f_{k:04d}.png", dpi=100)
else:
    n = len(a.fields)
    fig, axes = plt.subplots(n, 1, figsize=(7.5, 2.4 * n + 0.8), squeeze=False, constrained_layout=True)
    for k in nodes:
        for ax_, f in zip(axes[:, 0], a.fields):
            ax_.clear()
            arrs = [field(f, k)]
            if f == "speed":
                arrs += [run.arr("velocity", "vx", k), run.arr("velocity", "vz", k)]
            arrs, xr = window(arrs, run.x, xc)
            X, Y, th = geometry(xr, run.z, 0.0)
            sel = np.abs(xr) <= a.halfwidth * 1e3
            p = ax_.pcolormesh(X[:, sel] / 1e3, Y[:, sel] / 1e3, arrs[0][:, sel], cmap=CMAP[f], vmin=lim[f][0], vmax=lim[f][1],
                               shading="gouraud", rasterized=True)
            if f == "temperature":
                ax_.contour(X[:, sel] / 1e3, Y[:, sel] / 1e3, arrs[0][:, sel], levels=[1300], colors="white", linewidths=0.7)
            if f == "speed":
                sx_, sz_ = slice(None, None, 6), slice(None, None, 3)
                cols = np.where(sel)[0][sx_]
                c, s_ = np.cos(th[cols]), np.sin(th[cols])
                vxs, vzs = arrs[1][sz_, :][:, cols], arrs[2][sz_, :][:, cols]
                ax_.quiver(X[sz_, :][:, cols] / 1e3, Y[sz_, :][:, cols] / 1e3, vxs * c + vzs * s_, -vxs * s_ + vzs * c,
                           color="white", width=0.0015, scale=lim["speed"][1] / YEAR / 100 * 30, alpha=0.8)
            surface_line(k, xc, 0.0, ax_, a.halfwidth)
            ax_.set_aspect("equal"); ax_.set_ylabel("km", fontsize=8); ax_.tick_params(labelsize=7)
            ax_.set_xlim(X[:, sel].min() / 1e3, X[:, sel].max() / 1e3)
            cb = fig.colorbar(p, ax=ax_, fraction=0.025, pad=0.01)
            cb.set_label(LABEL[f], fontsize=8); cb.ax.tick_params(labelsize=7)
            ax_.set_title(LABEL[f], fontsize=9, loc="left")
        axes[-1, 0].set_xlabel("km a partir do centro da janela", fontsize=8)
        fig.suptitle((a.title + " — " if a.title else "") + title_time(k), fontsize=10)
        fig.savefig(tmp / f"f_{k:04d}.png", dpi=100)
        # drop the colorbars: they are made again in the next frame
        for extra in [x for x in fig.axes if x not in list(axes[:, 0])]:
            extra.remove()
plt.close("all")

ffmpeg = shutil.which("ffmpeg")
cmd = [ffmpeg, "-y", "-loglevel", "error", "-framerate", str(a.fps), "-i", str(tmp / "f_%04d.png"),
       "-vf", "scale=trunc(iw/2)*2:trunc(ih/2)*2", "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "20", a.out]
subprocess.run(cmd, check=True)
print(f"{a.out}: {len(nodes)} frames at {a.fps} fps; frames in {tmp}")
