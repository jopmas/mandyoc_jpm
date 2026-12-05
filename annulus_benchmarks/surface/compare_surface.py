"""Surface and melt extraction of two runs: C++ (surface_<step>.txt) or mandyocjll (surface.zarr), in any pair.

python compare_surface.py RUN_A RUN_B OUT.csv

For each output step written by both: the largest difference of the surface height (m), with B interpolated to the
points of A, the relief of A (max - min), and the melt volume and position of the highest melt of the extraction
("Volume of magmatism created", "x_magma_high", "z_magma_high" in log.txt, one value per extraction).
"""
import glob
import os
import re
import sys

import numpy as np


def surfaces(d):
    """{step: (x, z)} of one run."""
    if os.path.isdir(f"{d}/surface.zarr"):
        import zarr
        g = zarr.open(f"{d}/surface.zarr", mode="r")
        x = np.asarray(g["x"][:], dtype=float)
        return {int(s): (x, np.asarray(g["surface"][k], dtype=float)) for k, s in enumerate(g["step"][:])}
    out = {}
    for f in glob.glob(f"{d}/surface_*.txt"):
        m = re.search(r"surface_(\d+)\.txt$", f)
        if m:
            a = np.loadtxt(f)
            a = a[np.argsort(a[:, 0])]
            out[int(m.group(1))] = (a[:, 0], a[:, 1])
    return out


def extraction(d):
    txt = open(f"{d}/log.txt", errors="replace").read()
    vol = [float(v) for v in re.findall(r"Volume of magmatism created:\s*([-+0-9.eE]+)", txt)]
    xh = [float(v) for v in re.findall(r"x_magma_high:\s*([-+0-9.eE]+)", txt)]
    zh = [float(v) for v in re.findall(r"z_magma_high:\s*([-+0-9.eE]+)", txt)]
    return vol, xh, zh


def main(a, b, out):
    sa, sb = surfaces(a), surfaces(b)
    rows = []
    for s in sorted(set(sa) & set(sb)):
        (xa, za), (xb, zb) = sa[s], sb[s]
        zi = np.interp(xa, xb, zb)
        rows.append((s, np.abs(za - zi).max(), za.max() - za.min(), za.max() - za[0]))
    with open(out, "w") as f:
        f.write("step,max_abs_diff_m,relief_A_m,uplift_A_m\n")
        for r in rows:
            f.write("%d,%.3e,%.6e,%.6e\n" % r)
            print("step %4d  surface: largest difference %.3g m, relief of A %.4g m" % r[:3])
        va, xa_, za_ = extraction(a)
        vb, xb_, zb_ = extraction(b)
        f.write("\nextraction,volume_A,volume_B,rel_diff,x_high_A,x_high_B,z_high_A,z_high_B\n")
        for k in range(min(len(va), len(vb))):
            rel = abs(va[k] - vb[k]) / max(abs(vb[k]), 1e-300)
            g = lambda l: l[k] if k < len(l) else np.nan
            f.write("%d,%.6e,%.6e,%.3e,%.1f,%.1f,%.1f,%.1f\n" % (k, va[k], vb[k], rel, g(xa_), g(xb_), g(za_), g(zb_)))
            print("extraction %d: volume %.5g vs %.5g (rel. %.2g), x_high %.0f vs %.0f" % (k, va[k], vb[k], rel, g(xa_), g(xb_)))


if __name__ == "__main__":
    main(*sys.argv[1:4])
