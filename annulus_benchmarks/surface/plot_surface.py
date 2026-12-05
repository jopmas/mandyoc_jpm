"""Surfaces of the runs at some steps: python plot_surface.py OUT.png STEP[,STEP...] LABEL=RUN [LABEL=RUN ...]

Each panel is one step; x around the center of the model (+-300 km), height relative to the initial surface.
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from compare_surface import surfaces

out, steps = sys.argv[1], [int(s) for s in sys.argv[2].split(",")]
runs = [a.split("=", 1) for a in sys.argv[3:]]
data = {label: surfaces(d) for label, d in runs}
fig, axes = plt.subplots(1, len(steps), figsize=(4.2 * len(steps), 3.2), squeeze=False)
styles = ["-", "--", ":", "-."]
for ax, s in zip(axes[0], steps):
    for j, (label, _) in enumerate(runs):
        if s not in data[label]:
            continue
        x, z = data[label][s]
        x0, z0 = data[label][0]
        c = 0.5 * x0[-1]
        sel = np.abs(x - c) < 300e3
        ax.plot((x[sel] - c) / 1e3, (z[sel] - z0.mean()) / 1e3, styles[j % 4], lw=1.2, label=label)
    ax.set_title(f"passo {s}")
    ax.set_xlabel("x - Lx/2 (km)")
axes[0][0].set_ylabel("altura (km)")
axes[0][0].legend(fontsize=7)
fig.tight_layout()
fig.savefig(out, dpi=150)
