"""Converts the ASCII outputs of a Mandyoc run (<variable>_<step>.txt, time_<step>.txt, step_<step>_<rank>.txt and
surface_<step>.txt) to the .zarr stores that the code writes with zarr_output = True (one store per variable, with
the same arrays, dtypes, chunks, compression and attributes), so that the old runs can be read by the same tools:

    python txt2zarr.py FOLDER [--out OUT] [--variables density,viscosity,...] [--jobs N]

FOLDER has param.txt and the .txt outputs, in FOLDER itself or in one folder per variable (density/, time/, steps/,
...: 0_organize_outputs.sh of tapIOca); OUT is FOLDER by default. A store that already exists is not touched; each
store is written as <name>.zarr.partial and renamed at the end, so an interrupted conversion can be run again.
- Grid variables: density, heat, pressure, strain, strain_rate, temperature, velocity (vx, vz [, vy]), viscosity,
  thermal_diffusivity, X_depletion, Phi, dPhi (those found).
- particles: the step_* files, as particles_trajectories.zarr (ids: the itags of the first output; later particles
  with the same id overwrite, removed ones are -999/-1, as particles2netcdf.jl).
- surface: surface_<step>.txt (x, height) -> surface.zarr.
- lithology: from the lithology.nc of the folder (meshes2netcdf.jl, which the code reproduces in lithology.zarr), if
  it exists; the step_* files have only one particle per element.
In the annulus (geometry = annulus), the .zattrs have geometry, outer_radius, inner_radius, lx, angular_span_degrees
and velocity_components. The values of the .txt files have 6 significant digits, so the stores have that precision.
Needs numpy, pandas, xarray, zarr and numcodecs (conda environment tapioca).
"""
import argparse
import math
import re
import shutil
from multiprocessing import Pool
from pathlib import Path

import numcodecs
import numpy as np
import pandas as pd
import xarray as xr

GRID = {  # variable: (dtype, units), as zarr_variable_info of src/zarr_output.cpp
    "density": ("<f4", "kg/m3"), "heat": ("<f8", "W/kg"), "pressure": ("<f4", "Pa"), "strain": ("<f8", "dimensionless"),
    "strain_rate": ("<f8", "1/s"), "temperature": ("<f4", "deg C"), "velocity": ("<f8", "m/s"),
    "viscosity": ("<f8", "Pa.s"), "thermal_diffusivity": ("<f8", "m2/s"), "X_depletion": ("<f8", "-"),
    "Phi": ("<f8", "-"), "dPhi": ("<f8", "-")}
STORE = {"particles": "particles_trajectories"}


def read_param(folder):
    p = {}
    for line in (folder / "param.txt").read_text().splitlines():
        line = line.split("#")[0]
        if "=" in line:
            k, v = line.split("=", 1)
            p[k.strip()] = v.strip()
    return p


def where(folder, prefix, subfolder):
    """Folder of the files <prefix>_*.txt: FOLDER/<subfolder> (0_organize_outputs.sh) or FOLDER."""
    d = folder / subfolder
    return d if d.is_dir() and any(d.glob(f"{prefix}_*.txt")) else folder


def vector(path):
    """Values of a PETSc Vec written in ASCII (natural order); the lines of the time files are '[rank] 0: value'."""
    lines = Path(path).read_text().split("\n")
    if lines[0].startswith("["):
        return np.array([float(s.split()[-1]) for s in lines if s.startswith("[")])
    return np.array([s for s in lines if s[:1] in "+-0123456789." and s[:1] != ""], dtype=float)


def steps_of(d, prefix):
    pat = re.compile(rf"{prefix}_(\d+)\.txt")
    return sorted(int(m.group(1)) for p in d.glob(f"{prefix}_*.txt") if (m := pat.fullmatch(p.name)))


def geometry_attrs(p, lx, lz):
    if p.get("geometry", "cartesian").lower() != "annulus":
        return {}
    R = float(p.get("outer_radius", 6371e3))
    span = float(p.get("angular_span", -1))
    if span > 0:
        lx = R * span * math.pi / 180
    return {"geometry": "annulus", "outer_radius": R, "inner_radius": R - lz, "lx": lx,
            "angular_span_degrees": lx / R * 180 / math.pi,
            "velocity_components": "vx: tangential (increasing x, clockwise), vz: radial (outward)"}


def encode(ds):
    enc = {}
    for v in ds.variables:
        e = {"compressors": (numcodecs.Zlib(level=1),)}
        if "time" in ds[v].dims and ds[v].ndim > 1:
            e["chunks"] = (1,) + ds[v].shape[1:]
        elif ds[v].dims == ("time",):
            e["chunks"] = (1024,)
        enc[v] = e
    return enc


def write(ds, store, first):
    if first:
        ds.to_zarr(store, mode="w-", zarr_format=2, consolidated=True, encoding=encode(ds))
    else:
        ds.drop_vars([v for v in ds.coords if "time" not in ds[v].dims]).to_zarr(   # the axes: written once
            store, append_dim="time", zarr_format=2, consolidated=True)


class Run:
    def __init__(self, folder):
        self.folder = folder
        p = self.p = read_param(folder)
        self.dim = int(p.get("dimensions", 2))
        nx, nz = int(p["nx"]), int(p["nz"])
        lx, lz = float(p["lx"]), float(p["lz"])
        self.attrs = geometry_attrs(p, lx, lz)
        lx = self.attrs.get("lx", lx)
        self.axes = {"x": np.linspace(0, lx, nx)}
        self.shape = (nz, nx)
        if self.dim == 3:
            ny, ly = int(p["ny"]), float(p["ly"])
            self.axes["y"] = np.linspace(0, ly, ny)
            self.shape = (nz, ny, nx)
        self.axes["z"] = np.linspace(-lz, 0, nz)
        if p.get("mesh_from_ascii", "False").lower() == "true":
            for c in self.axes:
                f = folder / f"{c}_nodes.txt"
                if f.exists():
                    self.axes[c] = np.loadtxt(f)
        self.time_dir = where(folder, "time", "time")
        self.time_steps = set(steps_of(self.time_dir, "time"))

    def time_coords(self, s):
        t = vector(self.time_dir / f"time_{s}.txt")[0] / 1e6
        return {"time": ("time", np.array([t], "<f4"), {"axis": "T", "long_name": "time", "units": "Myr"}),
                "step": ("time", np.array([s], "<i4"), {"long_name": "step", "units": ""})}

    def grid(self, name, store):
        d = where(self.folder, name, name)
        steps = sorted(set(steps_of(d, name)) & self.time_steps)
        dtype, units = GRID[name]
        dims = ("time",) + tuple(reversed(list(self.axes)))          # (time, z, [y,] x)
        npoints = int(np.prod(self.shape))
        for k, s in enumerate(steps):
            v = vector(d / f"{name}_{s}.txt")
            dof = len(v) // npoints
            if dof * npoints != len(v):
                raise SystemExit(f"{d / f'{name}_{s}.txt'}: {len(v)} values for {npoints} points")
            v = v.reshape(self.shape + ((dof,) if dof > 1 else ()))
            names = [name] if dof == 1 else (["vx", "vz"] if dof == 2 else ["vx", "vy", "vz"])
            data = {}
            for c, n in enumerate(names):
                a = v if dof == 1 else v[..., c]
                a = np.where(np.abs(a) < 1e-50, 0.0, a)
                data[n] = (dims, a[None].astype(dtype), {"long_name": n, "units": units})
            t = self.time_coords(s)
            ds = xr.Dataset({**data, "step": t["step"]}, coords={"time": t["time"], **{
                a: (a, x.astype("<f4"), {"axis": a.upper(), "long_name": a, "units": "m"}) for a, x in self.axes.items()}},
                attrs=self.attrs)
            write(ds, store, k == 0)
        return len(steps)

    def particles(self, store):
        d = where(self.folder, "step", "steps")
        pat = re.compile(r"step_(\d+)_\d+\.txt")
        steps = sorted({int(m.group(1)) for f in d.glob("step_*_*.txt") if (m := pat.fullmatch(f.name))} & self.time_steps)

        def read(s):
            data = [pd.read_csv(f, sep=r"\s+", header=None).to_numpy(float) for f in sorted(d.glob(f"step_{s}_*.txt"))
                    if f.stat().st_size > 0]
            return np.vstack(data)
        first = read(steps[0])
        c = self.dim                                                 # columns: x [y] z, id, layer, strain
        ids = np.unique(first[:, c].astype("<i4"))
        for k, s in enumerate(steps):
            a = first if k == 0 else read(s)
            pid = a[:, c].astype("<i4")
            i = np.searchsorted(ids, pid)
            ok = (i < len(ids)) & (ids[np.minimum(i, len(ids) - 1)] == pid)
            x, z = np.full(len(ids), -999.0), np.full(len(ids), -999.0)
            lith, strain = np.full(len(ids), -1), np.full(len(ids), -999.0)
            x[i[ok]], z[i[ok]] = a[ok, 0], a[ok, self.dim - 1]
            lith[i[ok]], strain[i[ok]] = a[ok, c + 1], a[ok, c + 2]
            t = self.time_coords(s)
            ds = xr.Dataset({
                "x": (("time", "id"), x[None].astype("<f4"), {"axis": "X", "long_name": "x", "standard_name": "projection_x_coordinate", "units": "m"}),
                "z": (("time", "id"), z[None].astype("<f4"), {"axis": "Z", "long_name": "z", "standard_name": "depth", "units": "m"}),
                "lithology": (("time", "id"), lith[None].astype("i1"), {"coordinates": "time z x", "long_name": "lithology"}),
                "strain": (("time", "id"), strain[None].astype("<f4"), {"long_name": "strain", "units": "dimensionless"}),
                "step": t["step"]},
                coords={"time": t["time"], "id": ("id", ids, {"cf_role": "trajectory_id", "long_name": "particle_id"})},
                attrs={"Conventions": "CF-1.8", "description": "particle trajectories", "featureType": "trajectory",
                       "reference_timestep": str(steps[0]), **self.attrs})
            write(ds, store, k == 0)
        return len(steps)

    def surface(self, store):
        d = where(self.folder, "surface", "surface")
        steps = sorted(set(steps_of(d, "surface")) & self.time_steps)
        for k, s in enumerate(steps):
            a = pd.read_csv(d / f"surface_{s}.txt", sep=r"\s+", header=None).to_numpy(float)
            t = self.time_coords(s)
            ds = xr.Dataset({"surface": (("time", "x"), a[None, :, 1].astype("<f4"), {"long_name": "surface", "units": "m"}),
                             "step": t["step"]},
                            coords={"time": t["time"], "x": ("x", a[:, 0].astype("<f4"), {"axis": "X", "long_name": "x", "units": "m"})},
                            attrs=self.attrs)
            write(ds, store, k == 0)
        return len(steps)

    def lithology(self, store):
        nc = self.folder / "lithology.nc"
        if not nc.exists():
            return 0
        src = xr.open_dataset(nc)
        n = src.sizes["time"]
        for k in range(n):
            o = src.isel(time=[k])
            ds = xr.Dataset({"lithology": (("time", "z", "x"), o.lithology.values.astype("i1"), {"long_name": "lithology", "units": "ID"}),
                             "step": ("time", o.step.values.astype("<i4"), {"long_name": "step", "units": ""})},
                            coords={"time": ("time", o.time.values.astype("<f4"), {"axis": "T", "long_name": "time", "units": "Myr"}),
                                    "x": ("x", src.x.values.astype("<f4"), {"axis": "X", "long_name": "x", "units": "m"}),
                                    "z": ("z", src.z.values.astype("<f4"), {"axis": "Z", "long_name": "z", "units": "m"})},
                            attrs=self.attrs)
            write(ds, store, k == 0)
        return n

    def available(self, name):
        if name == "lithology":
            return (self.folder / "lithology.nc").exists()
        if name == "particles":
            return any(where(self.folder, "step", "steps").glob("step_*_*.txt"))
        d = where(self.folder, name, name)
        return any(d.glob(f"{name}_[0-9]*.txt"))


def convert(job):
    folder, out, name = job
    run = Run(folder)
    final = out / f"{STORE.get(name, name)}.zarr"
    partial = Path(str(final) + ".partial")
    if partial.exists():
        shutil.rmtree(partial)
    n = run.grid(name, partial) if name in GRID else getattr(run, name)(partial)
    if n:
        partial.rename(final)
    return f"{final}: {n} outputs"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("folder", type=Path)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--variables", help="comma separated list (default: all found)")
    ap.add_argument("--jobs", type=int, default=1, help="stores written at the same time")
    a = ap.parse_args()
    folder, out = a.folder.resolve(), (a.out or a.folder).resolve()
    out.mkdir(parents=True, exist_ok=True)
    run = Run(folder)
    wanted = a.variables.split(",") if a.variables else list(GRID) + ["particles", "surface", "lithology"]
    jobs = []
    for name in wanted:
        final = out / f"{STORE.get(name, name)}.zarr"
        if final.exists():
            print(f"{final} exists: skipped")
        elif run.available(name):
            jobs.append((folder, out, name))
    jobs.sort(key=lambda j: j[2] not in ("particles", "velocity"))   # the largest first
    with Pool(max(1, min(a.jobs, len(jobs)))) as pool:
        for msg in pool.imap_unordered(convert, jobs):
            print(msg, flush=True)


if __name__ == "__main__":
    main()
