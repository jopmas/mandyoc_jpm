"""Inputs to continue a run from its last temperature field.

python continue_case.py CASE PREV_OUTPUT NEW_INPUT T_EXTRA

PREV_OUTPUT is the output folder of the previous run (RUNDIR/CASE/cpp or RUNDIR/CASE/jl), NEW_INPUT the input folder
of the continuation (NEWRUNDIR/CASE/input, then bash run_case.sh CASE CODE NEWRUNDIR). The temperature is the only
state that evolves in these cases (one material, viscosity from T), so a continuation starts from the last
temperature output with the same inputs otherwise; the velocity is recomputed at the first step. The new run lasts
T_EXTRA (in D^2/kappa) and case.txt gets t_start = time of that output, which analyze.py adds to its times.
Each code continues from its own last field.
"""
import glob
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from analyze import read_ascii  # noqa: E402
from make_case import CASES, N_OUTPUTS, RI, TIME_UNIT, write_case  # noqa: E402


def last_temperature(prev):
    """(time in D^2/kappa from the start of the first run, T in C on the nodes, Nz x Nx) of the last output."""
    t_start = 0.0
    case = os.path.join(prev, "..", "input", "case.txt")
    for line in open(case):
        if line.startswith("t_start"):
            t_start = float(line.split()[1])
    if os.path.basename(os.path.normpath(prev)) == "cpp":
        steps = sorted(int(re.findall(r"temperature_(\d+)\.txt$", f)[0]) for f in glob.glob(f"{prev}/temperature_*.txt")
                       if re.search(r"temperature_\d+\.txt$", f))
        for s in reversed(steps):              # the last output may be incomplete if the run was stopped
            try:
                t = float(open(f"{prev}/time_{s}.txt").read().split(":")[-1])
                T = read_ascii(f"{prev}/temperature_{s}.txt")
                return t_start + t / TIME_UNIT, T
            except (ValueError, OSError):
                continue
    import zarr
    g = zarr.open(f"{prev}/temperature.zarr", mode="r")
    return t_start + float(g["time"][-1]) * 1e6 / TIME_UNIT, np.asarray(g["temperature"][-1]).ravel()


def main(name, prev, out, t_extra):
    t0, T = last_temperature(prev)
    write_case(name, out)
    with open(f"{out}/input_temperature_0.txt", "w") as f:
        f.write("T1\nT2\nT3\nT4\n")
        np.savetxt(f, T, fmt="%.8f")
    nel_x, vrms = CASES[name][4], CASES[name][7]
    steps = t_extra / (0.5 * 2 * np.pi * RI / nel_x / (3 * vrms))
    t_max = t_extra * TIME_UNIT
    sub = {"time_max": f"{t_max:.6e}", "dt_max": f"{t_max / 200:.6e}", "step_print": str(max(1, int(steps / N_OUTPUTS)))}
    lines = []
    for line in open(f"{out}/param.txt"):
        k = line.split("=")[0].strip()
        lines.append(f"{k:<36}= {sub[k]}\n" if k in sub else line)
    lines.insert(2, f"# continuation from t = {t0:.6g} D^2/kappa ({prev}), for {t_extra} D^2/kappa\n")
    open(f"{out}/param.txt", "w").writelines(lines)
    case = [line for line in open(f"{out}/case.txt") if not line.startswith("t_end")]
    case += [f"t_end {t_extra}\n", f"t_start {t0:.8g}\n"]
    open(f"{out}/case.txt", "w").writelines(case)
    print(f"{name}: continuing from t = {t0:.4g} for {t_extra} D^2/kappa -> {out}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]))
