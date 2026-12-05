"""Plot of the central uplift of Crameri et al. (2012) case 2: mandyoc (new FSSA) against the reference codes.
Usage: python plot_uplift.py uplift.json uplift.png  (uplift.json from uplift.py)
"""
import json, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

d = json.load(open(sys.argv[1]))
plt.rcParams.update({"font.family": "serif", "font.size": 11})
fig, ax = plt.subplots(figsize=(8, 4.6))
colors = {"I2VES": "#4c72b0", "STAGYY": "#55a868", "UNDERWORLD": "#8172b2"}
for name, r in d["reference"].items():
    ax.plot(r["t_myr"], r["uplift_m"], color=colors.get(name, "gray"), lw=1.3, label=name)
for name, r in d["runs"].items():
    ax.plot(r["t_myr"], r["uplift_m"], color="#c8102e", lw=2.2, label="mandyoc, FSSA corrigido (θ = 0,5)")
ax.set_xlabel("tempo (milhões de anos)")
ax.set_ylabel("soerguimento central máximo (m)")
ax.set_xlim(0, 21); ax.set_ylim(0, None)
ax.grid(color="0.9"); ax.legend(frameon=False, loc="lower right")
ax.set_title("Crameri et al. (2012), caso 2: soerguimento sobre a pluma")
fig.tight_layout(); fig.savefig(sys.argv[2], dpi=160)
