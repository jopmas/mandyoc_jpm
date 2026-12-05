"""Time series of the diagnostics of Hernlund and Tackley (2008) from the outputs of one run.

python analyze.py RUNDIR/CASE/CODE OUT.csv

Nondimensional quantities (length D, time D^2/kappa, velocity kappa/D, temperature dT), on the nodes of the
annulus (the last column is the copy of the first one and is left out):
  Nu_top, Nu_bot  mean radial heat flux at the top/bottom over the conductive one, -dT/dr r ln(r_o/r_i)
                  (second-order one-sided differences)
  Nu_vol          the same from the whole shell: mean over r of the radial heat transport (w T - dT/dr) r ln(r_o/r_i)
  v_rms           sqrt(<u^2 + w^2>), area weighted (r dr dtheta); the net rotation was removed by the solver
  T_mean          <T>, area weighted
"""
import glob
import os
import re
import sys

import numpy as np

YEAR = 365.0 * 24 * 3600.0


def read_case(run):
    c = {}
    for line in open(os.path.join(run, "..", "input", "case.txt")):
        k, v = line.split()
        c[k] = v if k in ("name", "heating", "viscosity") else float(v)
    p = {}
    for line in open(os.path.join(run, "param.txt")):
        line = line.split("#")[0]
        if "=" in line:
            k, v = line.split("=")
            p[k.strip()] = v.strip()
    c["Nx"], c["Nz"] = int(p["nx"]), int(p["nz"])
    c.setdefault("t_start", 0.0)                # continuations (continue_case.py) start at t_start
    return c


def read_ascii(f):
    vals = []
    for line in open(f):
        s = line.strip()
        if s and (s[0].isdigit() or s[0] in "-."):
            vals.append(float(s))
    return np.array(vals)


def frames_cpp(run, c):
    steps = sorted(int(re.findall(r"temperature_(\d+)\.txt", f)[0]) for f in glob.glob(f"{run}/temperature_*.txt")
                   if re.search(r"temperature_\d+\.txt$", f))
    for s in steps:
        if not os.path.exists(f"{run}/velocity_{s}.txt"):
            continue
        try:                                    # a run stopped while writing leaves an incomplete last output
            t = float(open(f"{run}/time_{s}.txt").read().split(":")[-1])            # years
            T = read_ascii(f"{run}/temperature_{s}.txt").reshape(c["Nz"], c["Nx"])
            v = read_ascii(f"{run}/velocity_{s}.txt")
            v.reshape(c["Nz"], c["Nx"], 2)
        except (ValueError, OSError):
            continue
        yield s, t, T, v[0::2].reshape(c["Nz"], c["Nx"]), v[1::2].reshape(c["Nz"], c["Nx"])


def frames_jl(run, c):
    import zarr
    gT = zarr.open(f"{run}/temperature.zarr", mode="r")
    gV = zarr.open(f"{run}/velocity.zarr", mode="r")
    vsteps = list(gV["step"][:])
    for k, s in enumerate(gT["step"][:]):
        if s not in vsteps:
            continue
        kv = vsteps.index(s)
        yield int(s), float(gT["time"][k]) * 1e6, np.asarray(gT["temperature"][k]), \
            np.asarray(gV["vx"][kv]), np.asarray(gV["vz"][kv])


def diagnostics(c, T, u, w):
    ri, ro, D, dT, kappa = c["ri"], c["ro"], c["D"], c["dT"], c["kappa"]
    T, u, w = T[:, :-1] / dT, u[:, :-1] * D / kappa, w[:, :-1] * D / kappa
    nz = T.shape[0]
    r = np.linspace(ri, ro, nz)
    dr = r[1] - r[0]
    wr = r * dr
    wr[0] *= 0.5
    wr[-1] *= 0.5
    area = wr.sum()
    avg = lambda f: (f.mean(axis=1) * wr).sum() / area
    L = np.log(ro / ri)
    dTdr_top = (3 * T[-1] - 4 * T[-2] + T[-3]) / (2 * dr)
    dTdr_bot = (-3 * T[0] + 4 * T[1] - T[2]) / (2 * dr)
    dTdr = np.gradient(T, dr, axis=0)
    Q = ((w * T - dTdr).mean(axis=1)) * r * L                # radial heat transport over the conductive one
    Qw = np.full(nz, dr)
    Qw[0] = Qw[-1] = 0.5 * dr
    return dict(Nu_top=-dTdr_top.mean() * ro * L, Nu_bot=-dTdr_bot.mean() * ri * L, Nu_vol=(Q * Qw).sum() / (ro - ri),
                v_rms=np.sqrt(avg(u**2 + w**2)), T_mean=avg(T))


def main(run, out):
    c = read_case(run)
    code = os.path.basename(os.path.normpath(run))
    frames = frames_cpp(run, c) if code == "cpp" else frames_jl(run, c)
    rows = []
    for s, t, T, u, w in frames:
        d = diagnostics(c, T, u, w)
        rows.append((s, c["t_start"] + t * YEAR * c["kappa"] / c["D"] ** 2, d["Nu_top"], d["Nu_bot"], d["Nu_vol"], d["v_rms"], d["T_mean"]))
    rows.sort()
    np.savetxt(out, np.array(rows), delimiter=",", fmt=["%d"] + ["%.6e"] * 6,
               header="step,time,Nu_top,Nu_bot,Nu_vol,v_rms,T_mean", comments="")
    print(f"{out}: {len(rows)} outputs, t = {rows[-1][1]:.4g}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
