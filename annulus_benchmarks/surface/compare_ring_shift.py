"""Full ring: the run with the thinning at x = Lx/2 against the run with it at x = 0 (across the seam), rotated by
half a ring. Both are the same model up to the rotation, so the differences measure what the seam does.

python compare_ring_shift.py RUN_CENTER RUN_SEAM OUT.csv

Fields of mandyocjll (zarr): the last column of nodes is the copy of the first; the period is Nx - 1 nodes, and the
half ring is (Nx - 1)/2 nodes (Nx - 1 must be even). The surface is compared the same way (its last point is the
copy of the first). The melt extraction: volume and position of the highest melt (the second shifted by Lx/2).
"""
import re
import sys

import numpy as np
import zarr

FIELDS = {"velocity": ["vx", "vz"], "temperature": ["temperature"], "Phi": ["Phi"], "pressure": ["pressure"],
          "viscosity": ["viscosity"]}


def rotate_half(a):
    """a[..., x] with a[..., -1] = a[..., 0]: rotated by half the period."""
    per = a[..., :-1]
    h = per.shape[-1] // 2
    r = np.roll(per, h, axis=-1)
    return np.concatenate([r, r[..., :1]], axis=-1)


def extraction(d):
    txt = open(f"{d}/log.txt", errors="replace").read()
    g = lambda k: [float(v) for v in re.findall(k + r":\s*([-+0-9.eE]+)", txt)]
    return g("Volume of magmatism created"), g("x_magma_high")


def main(a, b, out):
    rows = []
    for name, comps in FIELDS.items():
        try:
            ga, gb = zarr.open(f"{a}/{name}.zarr", mode="r"), zarr.open(f"{b}/{name}.zarr", mode="r")
        except Exception:
            continue
        steps = [int(s) for s in ga["step"][:]]
        for k, s in enumerate(steps):
            for c in comps:
                fa = np.asarray(ga[c][k], dtype=float)
                fb = rotate_half(np.asarray(gb[c][k], dtype=float))
                if name == "viscosity":  # element field: the last column is not a node copy; log10 difference
                    fa = fa[:, :-1]
                    fb = np.roll(np.asarray(gb[c][k], dtype=float)[:, :-1], fa.shape[1] // 2, axis=-1)
                    ok = (fa > 0) & (fb > 0)
                    rows.append((s, "log10 visc.", np.abs(np.log10(fa[ok]) - np.log10(fb[ok])).max(), np.log10(fa[ok]).max()))
                    continue
                rows.append((s, c, np.abs(fa - fb).max() / max(np.abs(fa).max(), 1e-300), np.abs(fa).max()))
    lx = None
    try:
        ga, gb = zarr.open(f"{a}/surface.zarr", mode="r"), zarr.open(f"{b}/surface.zarr", mode="r")
        lx = float(ga["x"][-1])
        for k, s in enumerate(ga["step"][:]):
            za = np.asarray(ga["surface"][k], dtype=float)
            zb = rotate_half(np.asarray(gb["surface"][k], dtype=float))
            rows.append((int(s), "surface (m)", np.abs(za - zb).max(), za.max() - za.min()))
    except Exception:                    # run without the surface
        pass
    va, xa = extraction(a)
    vb, xb = extraction(b)
    with open(out, "w") as f:
        f.write("step,field,max_diff,max_abs_or_relief\n")
        for s, c, e, m in sorted(rows, key=lambda r: (r[0], r[1])):
            f.write(f"{s},{c},{e:.3e},{m:.6e}\n")
            print(f"step {s:4d} {c:12s} diff {e:.3g} (of {m:.4g})")
        f.write("\nextraction,volume_center,volume_seam,rel_diff,x_high_center,x_high_seam_rotated\n")
        for k in range(min(len(va), len(vb)) if lx else 0):
            xr = (xb[k] + lx / 2) % lx
            f.write(f"{k},{va[k]:.6e},{vb[k]:.6e},{abs(va[k] - vb[k]) / abs(va[k]):.3e},{xa[k]:.1f},{xr:.1f}\n")
            print(f"extraction {k}: volume {va[k]:.5g} vs {vb[k]:.5g}, x_high {xa[k]:.0f} vs {xr:.0f} (rotated)")


if __name__ == "__main__":
    main(*sys.argv[1:4])
