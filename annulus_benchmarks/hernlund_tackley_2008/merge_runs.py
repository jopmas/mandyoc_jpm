"""Joins the time series of a run and its continuations (continue_case.py) into one.

python merge_runs.py OUTDIR RUNDIR [RUNDIR ...]

Reads RUNDIR/CASE/{cpp,jl}.csv (analyze.py) of every RUNDIR, in order, and writes OUTDIR/CASE/{cpp,jl}.csv with the
rows sorted by time (the first output of a continuation repeats the last one of the run before it and is dropped),
plus OUTDIR/CASE/input/case.txt from the first RUNDIR, which is what summarize.py reads. Also writes the series to
OUTDIR/series/CASE_CODE.csv, the form kept in git.
"""
import glob
import os
import shutil
import sys

import numpy as np


def main(out, runs):
    os.makedirs(f"{out}/series", exist_ok=True)
    cases = sorted({os.path.basename(os.path.dirname(f)) for r in runs for f in glob.glob(f"{r}/*/*.csv")})
    for case in cases:
        for code in ("cpp", "jl"):
            parts = [f"{r}/{case}/{code}.csv" for r in runs if os.path.exists(f"{r}/{case}/{code}.csv")]
            if not parts:
                continue
            hdr = open(parts[0]).readline().strip()
            rows = []
            for k, p in enumerate(parts):
                d = np.atleast_2d(np.loadtxt(p, delimiter=",", skiprows=1))
                if k > 0 and rows and d[0, 1] <= rows[-1][-1, 1] + 1e-12:
                    d = d[1:]
                rows.append(d)
            d = np.vstack(rows)
            os.makedirs(f"{out}/{case}/input", exist_ok=True)
            fmt = ["%d"] + ["%.6e"] * (d.shape[1] - 1)
            for f in (f"{out}/{case}/{code}.csv", f"{out}/series/{case}_{code}.csv"):
                np.savetxt(f, d, delimiter=",", fmt=fmt, header=hdr, comments="")
            first = next(r for r in runs if os.path.exists(f"{r}/{case}/input/case.txt"))
            shutil.copy(f"{first}/{case}/input/case.txt", f"{out}/{case}/input/case.txt")
            print(f"{case} {code}: {len(parts)} part(s), {len(d)} outputs, t = {d[-1, 1]:.4g}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
