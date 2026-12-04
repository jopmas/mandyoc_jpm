"""Largest relative difference between the outputs of the C++ code (ascii) and of mandyocjll (zarr) of one scenario.

python compare_cpp_julia.py CPP_DIR JULIA_DIR OUT.csv [fields]

For each output step that both codes wrote and each field: max|f_cpp - f_jl| / max|f_jl|. The C++ code writes 6
significant digits, so ~1e-6 is the floor of the comparison. Default fields: velocity, temperature, pressure,
viscosity, strain_rate.
"""
import glob
import re
import sys

import numpy as np
import zarr

COMPONENTS = {"velocity": ["vx", "vz"]}


def read_ascii(f):
    vals = []
    for line in open(f):
        s = line.strip()
        if s and (s[0].isdigit() or s[0] in "-."):
            vals.append(float(s))
    return np.array(vals)


def main(cpp, jl, out, fields):
    rows = []
    for field in fields:
        try:
            g = zarr.open(f"{jl}/{field}.zarr", mode="r")
        except Exception:
            continue
        comps = COMPONENTS.get(field, [field])
        jsteps = [int(s) for s in g["step"][:]]
        csteps = sorted(int(re.findall(rf"{field}_(\d+)\.txt$", f)[0]) for f in glob.glob(f"{cpp}/{field}_*.txt")
                        if re.search(rf"{field}_\d+\.txt$", f))
        for s in sorted(set(jsteps) & set(csteps)):
            c = read_ascii(f"{cpp}/{field}_{s}.txt")
            k = jsteps.index(s)
            for j, cn in enumerate(comps):
                a = np.asarray(g[cn][k], dtype=float).ravel()
                cc = c[j::len(comps)]
                if cc.size != a.size:
                    rows.append((s, cn, np.nan, np.abs(a).max()))
                    continue
                rows.append((s, cn, np.abs(cc - a).max() / max(np.abs(a).max(), 1e-300), np.abs(a).max()))
    with open(out, "w") as f:
        f.write("step,field,max_rel_diff,max_abs_julia\n")
        for s, cn, e, m in sorted(rows, key=lambda r: (r[0], r[1])):
            f.write(f"{s},{cn},{e:.3e},{m:.6e}\n")
            print(f"step {s:4d} {cn:12s} rel. diff {e:.3g}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3],
         sys.argv[4:] or ["velocity", "temperature", "pressure", "viscosity", "strain_rate"])
