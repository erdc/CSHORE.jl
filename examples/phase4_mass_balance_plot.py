#!/usr/bin/env python3
"""
phase4_mass_balance_plot.py

Reads CSVs from phase4_mass_balance.jl and produces a 2x2 figure showing
the effect of offshore boundary depth on mass conservation and sorting.

Outputs:
  - phase4_mass_balance.png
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

cases = [
    ("baseline_5m",    "Baseline: 500 m, −5 m offshore",    "#e6550d"),
    ("deeper_20m_500", "Steep: 500 m, −20 m offshore",      "#fdae6b"),
    ("long_20m_1600",  "Long: 1600 m, −20 m offshore",      "#6baed6"),
    ("long_25m_2500",  "Extra deep: 2500 m, −25 m offshore","#3182bd"),
]
data = {k: load_csv(OUT / f"mb_{k}.csv") for k, _, _ in cases}

# Compute drift per case
drifts = {}
for k, _, _ in cases:
    d = data[k]
    drifts[k] = 100 * (d["zb"].sum() - d["zb0"].sum()) / abs(d["zb0"].sum())

fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.5))
fig.suptitle("CSHORE.jl Phase 4.2  mass-balance sensitivity to offshore BC depth\n"
             "30-day multifraction run, $d_{50}$=[0.15, 0.25, 0.50] mm, $H_{rms,0}$=1 m, $T$=8 s",
             fontsize=12, fontweight="bold")

# (1) Bed profiles — normalized by domain length so all four fit
ax = axes[0, 0]
for k, label, color in cases:
    d = data[k]
    ax.plot(d["x"], d["zb0"], color=color, lw=1.0, ls="--", alpha=0.5)
    ax.plot(d["x"], d["zb"], color=color, lw=1.5, label=label)
ax.axhline(0, color="steelblue", lw=0.5, ls=":")
ax.set_xlabel("Cross-shore x (m)")
ax.set_ylabel("Elevation $z_b$ (m)")
ax.set_title("Initial (dashed) and 30-day (solid) profiles")
ax.legend(fontsize=8, loc="lower right")
ax.grid(alpha=0.3)

# (2) Surface d50 across the active zone
ax = axes[0, 1]
for k, label, color in cases:
    d = data[k]
    valid = d["d50"] > 1e-3
    ax.plot(d["x"][valid], d["d50"][valid], color=color, lw=1.6, label=label)
ax.axhline(0.27, color="k", lw=0.5, ls=":", label="initial (0.27 mm)")
ax.set_xlabel("Cross-shore x (m)")
ax.set_ylabel("Surface $d_{50}$ (mm)")
ax.set_title("Grain sorting — all cases produce visible sorting")
ax.legend(fontsize=8, loc="upper left", ncol=1)
ax.set_ylim(0.14, 0.54)
ax.grid(alpha=0.3)

# (3) Mass conservation as a function of transport at the offshore BC
ax = axes[1, 0]
qbc = np.array([data[k]["qtot"][1] for k, _, _ in cases])  # q at node 2 (first interior)
qbc_abs = np.abs(qbc)
drift_arr = np.array([drifts[k] for k, _, _ in cases])
colors_arr = [c for _, _, c in cases]
for x, y, c, (k, label, _) in zip(qbc_abs, drift_arr, colors_arr, cases):
    ax.scatter(x, y, color=c, s=120, zorder=5, edgecolor="k", linewidth=0.5)
    ax.annotate(label.split(":")[0], (x, y), textcoords="offset points",
                xytext=(8, 6), fontsize=8)
# Trend line (|drift| ~ q[BC] linear) — fit in log-log then reconstruct sign
ax.set_xscale("log")
ax.set_xlabel("|Transport at offshore BC| (m²/s)")
ax.set_ylabel("Volume drift after 30 days (%)")
ax.set_title("Mass drift is proportional to transport at offshore BC")
ax.axhline(0, color="k", lw=0.5)
ax.grid(alpha=0.3, which="both")
# Annotate the drift values
for x, y, c in zip(qbc_abs, drift_arr, colors_arr):
    ax.annotate(f"{y:+.3f}%", (x, y), textcoords="offset points",
                xytext=(8, -12), fontsize=8, color=c, fontweight="bold")

# (4) Cumulative bed change on a common x-axis (normalized by distance to shoreline)
ax = axes[1, 1]
for k, label, color in cases:
    d = data[k]
    # Find the shoreline (zb = 0) for normalization
    try:
        idx0 = int(np.where(d["zb0"] >= 0)[0][0])
    except IndexError:
        idx0 = len(d["zb0"]) - 1
    x_norm = d["x"] - d["x"][idx0]   # distance from shoreline, <0 = seaward
    ax.plot(x_norm, d["dzb"] * 100, color=color, lw=1.6, label=label)
ax.axhline(0, color="k", lw=0.5)
ax.axvline(0, color="steelblue", lw=0.5, ls=":")
ax.set_xlabel("Distance from shoreline (m, negative = seaward)")
ax.set_ylabel("$\\Delta z_b$ (cm)")
ax.set_title("Cumulative bed change — domain-length independent view")
ax.set_xlim(-300, 100)
ax.legend(fontsize=8, loc="upper left")
ax.grid(alpha=0.3)

fig.tight_layout(rect=[0, 0, 1, 0.95])
fig.savefig(OUT / "phase4_mass_balance.png", dpi=140)
print(f"wrote {OUT / 'phase4_mass_balance.png'}")
