"""Table and figure of the benchmark: time averages over the last 40% of each run against Hernlund and Tackley (2008).

python summarize.py RUNDIR OUTDIR

Reads RUNDIR/CASE/{cpp,jl}.csv (analyze.py) and writes OUTDIR/summary.csv, OUTDIR/summary.md and
OUTDIR/time_series.png. The paper values are the rows "Scaled cylindrical" (same geometry as here), with the
3D spherical shell for reference. Averages and peak-to-peak ranges are over the last 40% of the run (t >= 0.6 t_final).
"""
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_case import CASES  # noqa: E402

# case: (quantity 1, paper scaled cylinder, its pk-pk, 3D), (v_rms, pk-pk, 3D); quantity 1 is Nu (basal) or <T>
PAPER = {
    "A4": (("Nu", 3.99, 0.0, 3.85), (35.6, 0.0, 42.3)),
    "A5": (("Nu", 6.2, 2.1, 7.27), (165.0, 90.0, 160.0)),
    "A6": (("Nu", 14.4, 5.5, 15.9), (613.0, 460.0, 625.0)),
    "B5": (("Nu", 4.97, 0.1, 6.30), (495.0, 200.0, 405.0)),
    "B6": (("Nu", 10.4, 0.1, 9.7), (1850.0, 1200.0, 1804.0)),
    "C4": (("T", 0.319, 0.0, 0.311), (22.8, 0.0, 23.3)),
    "C5": (("T", 0.384, 0.0, 0.322), (77.0, 75.0, 60.5)),
    "C6": (("T", 0.380, 0.0, 0.337), (268.0, 350.0, 180.0)),
    "D5": (("T", 0.623, 0.0, 0.587), (148.0, 90.0, 93.0)),
    "D6": (("T", 0.690, 0.0, 0.665), (650.0, 430.0, 565.0)),
}
LABEL = {"A": "basal, isoviscous", "B": "basal, eta(T)", "C": "internal, isoviscous", "D": "internal, eta(T)"}


def stats(t, f, t_end):
    sel = t >= 0.6 * t[-1]                       # the last 40% of the time the run reached
    if sel.sum() < 2:
        return np.nan, np.nan
    return f[sel].mean(), f[sel].max() - f[sel].min()


def main(run, out):
    os.makedirs(out, exist_ok=True)
    rows = []
    series = {}
    for name in PAPER:
        heating, visc, Ra, H, nx, nz, t_end, _ = CASES[name]
        (q, pq, pqpp, q3d), (pv, pvpp, v3d) = PAPER[name]
        for code in ("cpp", "jl"):
            f = f"{run}/{name}/{code}.csv"
            if not os.path.exists(f):
                continue
            d = np.genfromtxt(f, delimiter=",", names=True)
            series[name, code] = d
            col = "Nu_top" if q == "Nu" else "T_mean"
            m1, r1 = stats(d["time"], d[col], t_end)
            mv, rv = stats(d["time"], d["v_rms"], t_end)
            mn = stats(d["time"], d["Nu_vol"], t_end)[0] if q == "Nu" else np.nan
            rows.append((name, LABEL[name[0]], Ra, H, f"{nx}x{nz}", code, d["time"][-1], q, m1, r1, mn, pq, pqpp, q3d,
                         mv, rv, pv, pvpp, v3d))
    hdr = ("case,setup,Ra,H,mesh,code,t_final,quantity,mean,pk_pk,Nu_vol,paper_scaled_cyl,paper_pk_pk,paper_3D,"
           "v_rms,v_rms_pk_pk,paper_v_rms,paper_v_rms_pk_pk,paper_v_rms_3D")
    with open(f"{out}/summary.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(hdr.split(","))
        for r in rows:
            w.writerow([x if isinstance(x, str) else f"{x:.4g}" for x in r])
    with open(f"{out}/summary.md", "w") as f:
        f.write("| case | setup | Ra | code | t_final | quantity | mandyoc (pk-pk) | paper scaled cyl. (pk-pk) | paper 3D "
                "| v_rms mandyoc (pk-pk) | v_rms paper (pk-pk) | v_rms 3D |\n|" + "---|" * 12 + "\n")
        for (name, lab, Ra, H, mesh, code, tf, q, m1, r1, mn, pq, pqpp, q3d, mv, rv, pv, pvpp, v3d) in rows:
            f.write(f"| {name} | {lab}, {mesh} | {Ra:g} | {code} | {tf:.3g} | {'Nu' if q == 'Nu' else '<T>'} | "
                    f"{m1:.3g} ({r1:.2g}) | {pq:g} ({pqpp:g}) | {q3d:g} | {mv:.3g} ({rv:.2g}) | {pv:g} ({pvpp:g}) | {v3d:g} |\n")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    names = list(PAPER)
    fig, axes = plt.subplots(len(names), 2, figsize=(11, 2.0 * len(names)), sharex="row")
    for i, name in enumerate(names):
        q = PAPER[name][0][0]
        col = "Nu_top" if q == "Nu" else "T_mean"
        for code, ls in (("cpp", "-"), ("jl", "--")):
            if (name, code) in series:
                d = series[name, code]
                axes[i, 0].plot(d["time"], d[col], ls, label="C++" if code == "cpp" else "Julia")
                axes[i, 1].plot(d["time"], d["v_rms"], ls)
        axes[i, 0].axhline(PAPER[name][0][1], color="k", lw=0.8, ls=":")
        axes[i, 1].axhline(PAPER[name][1][0], color="k", lw=0.8, ls=":")
        axes[i, 0].set_ylabel(f"{name}\n{'Nu' if q == 'Nu' else '<T>'}")
        axes[i, 1].set_ylabel("v_rms")
        for code in ("cpp", "jl"):
            if (name, code) in series:
                axes[i, 0].axvline(0.6 * series[name, code]["time"][-1], color="0.7", lw=0.8)
                axes[i, 1].axvline(0.6 * series[name, code]["time"][-1], color="0.7", lw=0.8)
    axes[0, 0].legend(fontsize=8)
    axes[-1, 0].set_xlabel("t (D²/κ)")
    axes[-1, 1].set_xlabel("t (D²/κ)")
    fig.tight_layout()
    fig.savefig(f"{out}/time_series.png", dpi=110)
    print(open(f"{out}/summary.md").read())


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
