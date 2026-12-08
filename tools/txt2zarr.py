"""Converts the ASCII outputs of a Mandyoc run (<variable>_<step>.txt, time_<step>.txt, step_<step>_<rank>.txt and
surface_<step>.txt) to the .zarr stores that the code writes with zarr_output = True (one store per variable, with
the same arrays, dtypes and attributes), so that the old runs can be read by the same tools:

    python txt2zarr.py FOLDER [--out OUT] [--variables density,viscosity,...]

FOLDER has param.txt and the .txt outputs (OUT: FOLDER by default); a store that already exists is not touched.
Grid variables: density, heat, pressure, strain, strain_rate, temperature, velocity (vx, vz [, vy]), viscosity,
thermal_diffusivity, X_depletion, Phi, dPhi (those found). Particles: the step_* files, as particles_trajectories.zarr
(ids: the itags of the first output; later particles with the same id overwrite, removed ones are -999/-1, as
particles2netcdf.jl). surface_<step>.txt (x, height) -> surface.zarr. lithology.zarr is not written: the code builds
it from all the particles, and the step_* files have only one per element. In the annulus (geometry = annulus), the
.zattrs have geometry, outer_radius, inner_radius, lx, angular_span_degrees and velocity_components.
The values of the .txt files have 6 significant digits, so the stores have that precision.
Needs numpy, xarray, zarr and numcodecs (conda environment tapioca).
"""
import argparse
import math
import re
from pathlib import Path

import numcodecs
import numpy as np
import xarray as xr

GRID = {  # variable: (dtype, units), as zarr_variable_info of src/zarr_output.cpp
    "density": ("<f4", "kg/m3"), "heat": ("<f8", "W/kg"), "pressure": ("<f4", "Pa"), "strain": ("<f8", "dimensionless"),
    "strain_rate": ("<f8", "1/s"), "temperature": ("<f4", "deg C"), "velocity": ("<f8", "m/s"),
    "viscosity": ("<f8", "Pa.s"), "thermal_diffusivity": ("<f8", "m2/s"), "X_depletion": ("<f8", "-"),
    "Phi": ("<f8", "-"), "dPhi": ("<f8", "-")}
NUMBER = re.compile(r"^[+-]?(\d|\.\d)")


def read_param(folder):
    p = {}
    for line in (folder / "param.txt").read_text().splitlines():
        line = line.split("#")[0]
        if "=" in line:
            k, v = line.split("=", 1)
            p[k.strip()] = v.strip()
    return p


def vector(path):
    """Values of a PETSc Vec written in ASCII (natural order); the lines of the time files are '[rank] 0: value'."""
    values = []
    with open(path) as f:
        for line in f:
            if NUMBER.match(line):
                values.append(float(line))
            elif line.startswith("["):
                values.append(float(line.split()[-1]))
    return np.array(values)


def steps_of(folder, name):
    return sorted(int(m.group(1)) for p in folder.glob(f"{name}_*.txt") if (m := re.fullmatch(rf"{name}_(\d+)\.txt", p.name)))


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


def time_coords(folder, s):
    t = vector(folder / f"time_{s}.txt")[0] / 1e6
    return {"time": ("time", np.array([t], "<f4"), {"axis": "T", "long_name": "time", "units": "Myr"}),
            "step": ("time", np.array([s], "<i4"), {"long_name": "step", "units": ""})}


def convert_grid(folder, out, name, steps, shape, axes, attrs):
    dtype, units = GRID[name]
    dims = ("time",) + tuple(reversed(list(axes)))          # (time, z, [y,] x)
    for k, s in enumerate(steps):
        v = vector(folder / f"{name}_{s}.txt")
        npoints = int(np.prod(shape))
        dof = len(v) // npoints
        if dof * npoints != len(v):
            raise SystemExit(f"{name}_{s}.txt: {len(v)} values for {npoints} points")
        v = v.reshape(shape + ((dof,) if dof > 1 else ()))
        names = [name] if dof == 1 else (["vx", "vz"] if dof == 2 else ["vx", "vy", "vz"])
        data = {}
        for c, n in enumerate(names):
            a = v if dof == 1 else v[..., c]
            a = np.where(np.abs(a) < 1e-50, 0.0, a)
            data[n] = (dims, a[None].astype(dtype), {"long_name": n, "units": units})
        t = time_coords(folder, s)
        ds = xr.Dataset({**data, "step": t["step"]}, coords={"time": t["time"], **{
            a: (a, x.astype("<f4"), {"axis": a.upper(), "long_name": a, "units": "m"}) for a, x in axes.items()}},
            attrs=attrs)
        write(ds, out / f"{name}.zarr", k == 0)


def convert_particles(folder, out, steps, dim, attrs):
    def read(s):
        files = sorted(folder.glob(f"step_{s}_*.txt"))
        data = [np.loadtxt(f, ndmin=2) for f in files]
        return np.vstack([d for d in data if d.size])
    first = read(steps[0])
    c = dim                                                  # columns: x [y] z, id, layer, strain
    ids = np.unique(first[:, c].astype("<i4"))
    for k, s in enumerate(steps):
        d = first if k == 0 else read(s)
        pid = d[:, c].astype("<i4")
        i = np.searchsorted(ids, pid)
        ok = (i < len(ids)) & (ids[np.minimum(i, len(ids) - 1)] == pid)
        x, z = np.full(len(ids), -999.0), np.full(len(ids), -999.0)
        lith, strain = np.full(len(ids), -1), np.full(len(ids), -999.0)
        x[i[ok]], z[i[ok]] = d[ok, 0], d[ok, dim - 1]
        lith[i[ok]], strain[i[ok]] = d[ok, c + 1], d[ok, c + 2]
        t = time_coords(folder, s)
        ds = xr.Dataset({
            "x": (("time", "id"), x[None].astype("<f4"), {"axis": "X", "long_name": "x", "standard_name": "projection_x_coordinate", "units": "m"}),
            "z": (("time", "id"), z[None].astype("<f4"), {"axis": "Z", "long_name": "z", "standard_name": "depth", "units": "m"}),
            "lithology": (("time", "id"), lith[None].astype("i1"), {"coordinates": "time z x", "long_name": "lithology"}),
            "strain": (("time", "id"), strain[None].astype("<f4"), {"long_name": "strain", "units": "dimensionless"}),
            "step": t["step"]},
            coords={"time": t["time"], "id": ("id", ids, {"cf_role": "trajectory_id", "long_name": "particle_id"})},
            attrs={"Conventions": "CF-1.8", "description": "particle trajectories", "featureType": "trajectory",
                   "reference_timestep": str(steps[0]), **attrs})
        write(ds, out / "particles_trajectories.zarr", k == 0)


def convert_surface(folder, out, steps, attrs):
    for k, s in enumerate(steps):
        d = np.loadtxt(folder / f"surface_{s}.txt", ndmin=2)
        t = time_coords(folder, s)
        ds = xr.Dataset({"surface": (("time", "x"), d[None, :, 1].astype("<f4"), {"long_name": "surface", "units": "m"}),
                         "step": t["step"]},
                        coords={"time": t["time"], "x": ("x", d[:, 0].astype("<f4"), {"axis": "X", "long_name": "x", "units": "m"})},
                        attrs=attrs)
        write(ds, out / "surface.zarr", k == 0)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("folder", type=Path)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--variables", help="comma separated list (default: all found)")
    a = ap.parse_args()
    folder, out = a.folder, a.out or a.folder
    out.mkdir(parents=True, exist_ok=True)
    p = read_param(folder)
    dim = int(p.get("dimensions", 2))
    nx, nz = int(p["nx"]), int(p["nz"])
    lx, lz = float(p["lx"]), float(p["lz"])
    axes = {"x": np.linspace(0, lx, nx)}
    shape = (nz, nx)
    if dim == 3:
        ny, ly = int(p["ny"]), float(p["ly"])
        axes["y"] = np.linspace(0, ly, ny)
        shape = (nz, ny, nx)
    axes["z"] = np.linspace(-lz, 0, nz)
    if p.get("mesh_from_ascii", "False").lower() == "true":
        for c in axes:
            f = folder / f"{c}_nodes.txt"
            if f.exists():
                axes[c] = np.loadtxt(f)
    attrs = geometry_attrs(p, lx, lz)
    if "lx" in attrs:
        axes["x"] = np.linspace(0, attrs["lx"], nx)
    wanted = a.variables.split(",") if a.variables else list(GRID) + ["particles", "surface"]
    time_steps = set(steps_of(folder, "time"))
    for name in wanted:
        store = out / ("particles_trajectories.zarr" if name == "particles" else f"{name}.zarr")
        if store.exists():
            print(f"{store} exists: skipped")
            continue
        if name == "particles":
            steps = sorted({int(m.group(1)) for f in folder.glob("step_*_*.txt")
                            if (m := re.fullmatch(r"step_(\d+)_\d+\.txt", f.name))} & time_steps)
            if steps:
                convert_particles(folder, out, steps, dim, attrs)
        elif name == "surface":
            steps = sorted(set(steps_of(folder, "surface")) & time_steps)
            if steps:
                convert_surface(folder, out, steps, attrs)
        else:
            steps = sorted(set(steps_of(folder, name)) & time_steps)
            if steps:
                convert_grid(folder, out, name, steps, shape, axes, attrs)
        if store.exists():
            print(f"{store}: {len(steps)} outputs")


if __name__ == "__main__":
    main()
