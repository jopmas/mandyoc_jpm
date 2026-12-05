"""Central uplift of Crameri et al. (2012) case 2: maximum surface height over time.

Same metric as examples/Crameri2012_case2/comparing_plot_max_surface.ipynb: the highest point of the free surface
(sticky air / lid interface) relative to its initial height, against the reference codes (I2VES, STAGYY,
UNDERWORLD; time in Myr, topography in m).
Usage: python uplift.py REFERENCE_DIR OUT.json RUN_DIR [RUN_DIR ...]
"""
import glob, json, os, re, sys
import numpy as np

ref_dir, out = sys.argv[1], sys.argv[2]
runs = sys.argv[3:]


def read_time(path):
    m = re.search(r"\]\s*\d+:\s*([-+0-9.eE]+)", open(path).read())
    return float(m.group(1)) / 1e6


def series(run):
    files = glob.glob(os.path.join(run, "surface_*.txt"))
    steps = sorted(int(re.search(r"surface_(\d+)\.txt", f).group(1)) for f in files)
    t, up, xs = [], [], []
    z0 = None
    for s in steps:
        tf = os.path.join(run, f"time_{s}.txt")
        if not os.path.exists(tf):
            continue
        d = np.loadtxt(os.path.join(run, f"surface_{s}.txt"))
        if d.ndim != 2 or len(d) == 0:
            continue
        x, z = d[:, 0], d[:, 1]
        if z0 is None:
            z0 = np.median(z)                  # initial surface (flat)
        k = np.argmax(z)
        t.append(read_time(tf)); up.append(z[k] - z0); xs.append(x[k])
    return np.array(t), np.array(up), np.array(xs)


res = {"reference": {}, "runs": {}}
for name in ("I2VES", "STAGYY", "UNDERWORLD"):
    a = np.loadtxt(os.path.join(ref_dir, f"{name}.txt"), delimiter=",")
    res["reference"][name] = {"t_myr": a[:, 0].tolist(), "uplift_m": a[:, 1].tolist()}
for run in runs:
    t, u, x = series(run)
    res["runs"][os.path.basename(os.path.normpath(run))] = {"t_myr": t.tolist(), "uplift_m": u.tolist(), "x_max_m": x.tolist()}
    if len(t):
        refs = []
        for name, r in res["reference"].items():
            ri = np.interp(t, r["t_myr"], r["uplift_m"], right=np.nan)
            ok = ~np.isnan(ri) & (t > 0)
            if ok.any():
                refs.append(f"{name}: mean |diff| {np.mean(np.abs(u[ok] - ri[ok])):.0f} m")
        k = int(np.argmax(u))
        print(f"{os.path.basename(run):14s} outputs={len(t):4d} t_end={t[-1]:6.2f} Myr  uplift_end={u[-1]:7.1f} m  "
              f"peak={u[k]:7.1f} m at {t[k]:.2f} Myr  x of max at end={x[-1]/1e3:.0f} km  |  " + "; ".join(refs))
json.dump(res, open(out, "w"))
