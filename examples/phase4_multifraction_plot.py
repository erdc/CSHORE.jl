#!/usr/bin/env python3
"""
phase4_multifraction_plot.py

Reads CSVs from phase4_multifraction.jl and produces a multi-panel PNG
showing multifraction grain sorting over time.

Outputs:
  - phase4_sorting.png    6-panel: surface d50, fraction profiles, bed
                          evolution, per-fraction transport rates, mass
                          conservation
"""
from pathlib import Path
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
OUT  = HERE / "phase4_output"

def load_csv(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    keys = rows[0].keys() if rows else []
    return {k: np.array([float(r[k]) for r in rows]) for k in keys}

snaps = [("1d", "1 day"), ("7d", "7 days"), ("14d", "14 days"), ("30d", "30 days")]
data = {label: load_csv(OUT / f"multifrac_{key}.csv") for key, label in snaps}

fig, axes = plt.subplots(3, 2, figsize=(11, 9))
fig.suptitle("CSHORE.jl Phase 4 multifraction sorting  "
             "(3 grain sizes: 0.15 / 0.25 / 0.50 mm)",
             fontsize=12, fontweight="bold")

colors = plt.cm.viridis(np.linspace(0.15, 0.85, len(snaps)))

# (1) Surface d50 evolution
ax = axes[0, 0]
for (_, label), c in zip(snaps, colors):
    d = data[label]
    # Only plot where surface mass is nonzero (d50_surface > 0)
    valid = d["d50_surface"] > 1e-6
    ax.plot(d["x"][valid], d["d50_surface"][valid], color=c, lw=1.8, label=label)
ax.axhline(0.27, color="k", lw=0.5, ls=":", label="initial (0.27 mm)")
ax.set_ylabel("Surface $d_{50}$ (mm)")
ax.set_title("Grain sorting — surface median size")
ax.set_xlim(0, 420)
ax.set_ylim(0.14, 0.52)
ax.legend(fontsize=8, loc="upper left", ncol=2)
ax.grid(alpha=0.3)

# (2) Surface fractions at the final time (30d)
ax = axes[0, 1]
d30 = data["30 days"]
valid = d30["frac_015"] + d30["frac_025"] + d30["frac_050"] > 0.01
ax.fill_between(d30["x"][valid], 0,
                d30["frac_015"][valid],
                color="#6baed6", label="0.15 mm (fine)")
ax.fill_between(d30["x"][valid],
                d30["frac_015"][valid],
                d30["frac_015"][valid] + d30["frac_025"][valid],
                color="#fdae6b", label="0.25 mm (medium)")
ax.fill_between(d30["x"][valid],
                d30["frac_015"][valid] + d30["frac_025"][valid],
                d30["frac_015"][valid] + d30["frac_025"][valid] + d30["frac_050"][valid],
                color="#e6550d", label="0.50 mm (coarse)")
ax.axhline(0.3, color="k", lw=0.5, ls=":")
ax.axhline(0.8, color="k", lw=0.5, ls=":")
ax.set_ylabel("Cumulative fraction")
ax.set_xlabel("Cross-shore x (m)")
ax.set_title("Surface composition at 30 days (stacked)")
ax.set_xlim(0, 420)
ax.set_ylim(0, 1.02)
ax.legend(fontsize=8, loc="lower center", ncol=3)
ax.grid(alpha=0.3)

# (3) Bed profile evolution (zoomed surf zone)
ax = axes[1, 0]
ax.plot(d30["x"], d30["zb0"], color="k", lw=1.5, ls="--", label="initial")
for (_, label), c in zip(snaps, colors):
    d = data[label]
    ax.plot(d["x"], d["zb"], color=c, lw=1.6, label=label)
ax.set_xlim(250, 420)
ax.set_ylim(-2.0, 1.0)
ax.set_ylabel("Elevation $z_b$ (m)")
ax.set_title("Bed profiles (surf-zone zoom)")
ax.legend(fontsize=8, loc="upper left")
ax.grid(alpha=0.3)

# (4) Cumulative bed change
ax = axes[1, 1]
for (_, label), c in zip(snaps, colors):
    d = data[label]
    ax.plot(d["x"], d["dzb"] * 100, color=c, lw=1.6, label=label)
ax.axhline(0, color="k", lw=0.5)
ax.set_ylabel("$\\Delta z_b$ (cm)")
ax.set_xlabel("Cross-shore x (m)")
ax.set_title("Cumulative bed change")
ax.set_xlim(0, 420)
ax.legend(fontsize=8, loc="upper left")
ax.grid(alpha=0.3)

# (5) Per-fraction transport rates at 30d (log scale)
ax = axes[2, 0]
d = data["30 days"]
for k, (name, color) in enumerate([
    ("0.15 mm", "#6baed6"),
    ("0.25 mm", "#fdae6b"),
    ("0.50 mm", "#e6550d"),
]):
    qb = d[f"qbx_{['015','025','050'][k]}"]
    qs = d[f"qsx_{['015','025','050'][k]}"]
    total = np.abs(qb) + np.abs(qs)
    total = np.maximum(total, 1e-14)
    valid = (d["x"] <= 400) & (total > 1e-12)
    ax.semilogy(d["x"][valid], total[valid], color=color, lw=1.6, label=name)
ax.set_ylabel("$|Q_b + Q_s|$ (m²/s)")
ax.set_xlabel("Cross-shore x (m)")
ax.set_title("Per-fraction transport (30-day final)")
ax.set_xlim(0, 400)
ax.legend(fontsize=9, loc="upper left")
ax.grid(alpha=0.3, which="both")

# (6) Mass conservation
ax = axes[2, 1]
days_arr = np.array([1, 7, 14, 30], dtype=float)
drifts = []
for key, _ in snaps:
    d = load_csv(OUT / f"multifrac_{key}.csv")
    vol0 = d["zb0"].sum()
    vol1 = d["zb"].sum()
    drifts.append(100 * (vol1 - vol0) / abs(vol0))
drifts = np.array(drifts)
ax.plot(days_arr, drifts, "o-", color="gray", lw=1.5, markersize=7, label="multifraction")
ax.set_xlabel("Simulation time (days)")
ax.set_ylabel("Volume drift (%)")
ax.set_title("Mass conservation (Phase 4)")
ax.axhline(0, color="k", lw=0.4)
ax.grid(alpha=0.3)
for xi, yi in zip(days_arr, drifts):
    ax.annotate(f"{yi:+.2f}%", (xi, yi), textcoords="offset points",
                xytext=(6, 2), fontsize=8)
ax.legend(fontsize=9)

fig.tight_layout(rect=[0, 0, 1, 0.96])
fig.savefig(OUT / "phase4_sorting.png", dpi=140)
print(f"wrote {OUT / 'phase4_sorting.png'}")
